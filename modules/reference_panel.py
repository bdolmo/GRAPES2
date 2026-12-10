"""
Reference panel builder.

A reference panel is a single Parquet file per BED/panel holding, for a set of
curated normal samples:

* the target table (chr, start, end, exon, gc, map),
* per-sample raw counts and GC-normalized depth,
* per-target variability statistics (mean, SD, CV, robust CV) and a FILTER
  column flagging targets that should be excluded from CNV calling,
* panel and per-sample metadata embedded as JSON in the Parquet schema.
"""

import json
import logging
import os
import warnings
from datetime import datetime
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform

from modules.offtarget import (
    OFFTARGET_MIN_MAPQ,
    OFFTARGET_PADDING,
    count_bins,
    create_offtarget_bed,
    pieces_md5,
)
from modules.params import initialize
from modules.ploidy import diploid_depth_matrix, regions, PLOIDY_METHOD
from modules.ratio import sample_reference_sex
from modules.readcount import launch_read_depth
from modules.sex_inference import reference_sex
from modules.utils import calculate_bed_md5, remove_tmp_files, autosome_mask, chromosome_is

REFERENCE_FORMAT_VERSION = 1
NORMALIZATION_METHOD = "gc_smooth_v3"  # keep in sync with modules.normalize
LIBRARY_NORMALIZATION_METHOD = "library_median_v1"
METADATA_KEY = b"grapes2_reference"

META_COLUMNS = ["chr", "start", "end", "exon", "gc", "map"]
NORM_PREFIX = "norm:"
RAW_PREFIX = "raw:"

# Filter labels written to the FILTER column
FILTER_PASS = "PASS"
FILTER_HIGH_CV = "HIGH_CV"
FILTER_LOW_COVERAGE = "LOW_COVERAGE"
FILTER_NO_COVERAGE = "NO_COVERAGE"
# Off-target bin rows stored in the same table (raw counts only)
FILTER_OFFTARGET_BIN = "OFFTARGET_BIN"
FILTER_EXTREME_GC = "EXTREME_GC"
FILTER_LOW_MAPPABILITY = "LOW_MAPPABILITY"
FILTER_FEW_SAMPLES = "FEW_SAMPLES"

MAD_SCALE = 1.4826


def grapes_version():
    """
    GRAPES2 version from modules/_version.py, or "unknown" without that file.

    :returns: GRAPES2 version from modules/_version.py, or "unknown" without that file.
    :rtype: str
    """
    version_file = Path(__file__).resolve().parent / "_version.py"
    if not version_file.is_file():
        return "unknown"
    return version_file.read_text(encoding="utf-8").strip().strip("\"'")


def sex_adjusted_matrix(df, samples, sexes):
    """
    Return regional depth on a two-copy scale for reference-panel QC.

    Only haploid non-PAR targets are doubled; X PAR remains diploid. Zero
    baseline, Y PAR, unknown-sex non-PAR and boundary rows are uninformative.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param samples: Reference sample identifiers in matrix-column order.
    :type samples: sequence[str]
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]

    :returns: Regional depth on a two-copy scale for reference-panel QC.
    :rtype: numpy.ndarray
    """

    sample_sexes = []
    columns = []
    for s in samples:
        sample_sexes.append(sexes.get(s, "Undefined"))
        columns.append(f"{NORM_PREFIX}{s}")
    return diploid_depth_matrix(df, columns, sample_sexes)


def compute_target_stats(matrix):
    """
    Per-target (row-wise) location and dispersion statistics, NaN-aware.

    :param matrix: Two-dimensional numeric matrix, with targets in rows and samples in
        columns.
    :type matrix: numpy.ndarray

    :returns: Per-target (row-wise) location and dispersion statistics, NaN-aware.
    :rtype: pandas.DataFrame
    """
    n = np.sum(np.isfinite(matrix), axis=1)
    # All-NaN rows (e.g. chrY in an all-female panel) legitimately yield NaN.
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        mean = np.nanmean(matrix, axis=1)
        sd = np.nanstd(matrix, axis=1, ddof=1)
        median = np.nanmedian(matrix, axis=1)
        mad = MAD_SCALE * np.nanmedian(np.abs(matrix - median[:, None]), axis=1)
        cv = np.where(mean > 0, sd / mean, np.nan)
        robust_cv = np.where(median > 0, mad / median, np.nan)

    return pd.DataFrame(
        {
            "n_samples": n.astype(int),
            "mean": mean,
            "median": median,
            "sd": sd,
            "mad": mad,
            "cv": cv,
            "robust_cv": robust_cv,
        }
    )


def flag_targets(
    targets,
    stats,
    cv_metric="robust_cv",
    max_cv=0.25,
    min_median_reads=20,
    min_median_depth=None,
    min_gc=None,
    max_gc=None,
    min_mappability=None,
    min_samples=3,
):
    """
    Return the FILTER column (semicolon-separated labels, or PASS).

    Filtering is driven by measured noise (HIGH_CV). Coverage only flags
    targets with too few reads for the CV to be meaningful, from the median
    raw read count (``median_reads``): NO_COVERAGE when it is 0, LOW_COVERAGE
    when below ``min_median_reads`` (Poisson noise alone is ~1/sqrt(reads),
    e.g. 0.22 at 20 reads). Consistently low but stable targets above that
    are judged by their CV. ``min_median_depth`` (normalized depth) is an
    optional extra rule, off by default. GC and mappability bounds are optional
    (None = disabled): they are proxies for noise, which is measured directly.

    :param targets: Target intervals and annotations used by this operation.
    :type targets: sequence or pandas.DataFrame
    :param stats: Per-target location, dispersion and reference-count statistics.
    :type stats: pandas.DataFrame
    :param cv_metric: Per-target variability statistic used to select noisy targets.
        Defaults to ``'robust_cv'``.
    :type cv_metric: str
    :param max_cv: Largest accepted robust coefficient of variation. Defaults to ``0.25``.
    :type max_cv: float
    :param min_median_reads: Minimum median reference read count required for coverage QC.
        Defaults to ``20``.
    :type min_median_reads: float
    :param min_median_depth: Minimum reference median depth or read count for a usable
        target. Defaults to ``None``.
    :type min_median_depth: float or None
    :param min_gc: Lower or upper accepted GC percentage. Defaults to ``None``.
    :type min_gc: float or None
    :param max_gc: Lower or upper accepted GC percentage. Defaults to ``None``.
    :type max_gc: float or None
    :param min_mappability: Minimum accepted mappability percentage. Defaults to ``None``.
    :type min_mappability: float or None
    :param min_samples: Minimum number of usable reference samples required by the
        operation. Defaults to ``3``.
    :type min_samples: int

    :returns: The FILTER column (semicolon-separated labels, or PASS).
    :rtype: pandas.Series
    """
    cv = stats[cv_metric].to_numpy()
    median = stats["median"].to_numpy()
    gc = targets["gc"].to_numpy(dtype=float)
    mappability = targets["map"].to_numpy(dtype=float)
    few = stats["n_samples"].to_numpy() < min_samples

    rules = [
        (FILTER_FEW_SAMPLES, few),
        (FILTER_HIGH_CV, ~few & ~(cv <= max_cv)),  # NaN CV counts as high
    ]
    disabled = np.zeros(len(targets), dtype=bool)
    if "median_reads" in stats:
        reads = stats["median_reads"].to_numpy(dtype=float)
        rules.append((FILTER_NO_COVERAGE, ~few & ~(reads > 0)))
        if min_median_reads:
            low = ~few & (reads > 0) & (reads < min_median_reads)
        else:
            low = disabled
    else:
        low = disabled.copy()
    if min_median_depth is not None:
        low = low | (~few & ~(median >= min_median_depth))
    rules.append((FILTER_LOW_COVERAGE, low))
    # A filter whose limit is None is disabled
    low_gc = disabled
    if min_gc is not None:
        low_gc = gc < min_gc
    high_gc = disabled
    if max_gc is not None:
        high_gc = gc > max_gc
    rules.append((FILTER_EXTREME_GC, low_gc | high_gc))
    low_mappability = disabled
    if min_mappability is not None:
        low_mappability = mappability < min_mappability
    rules.append((FILTER_LOW_MAPPABILITY, low_mappability))
    labels = []
    for i in range(len(targets)):
        hit = []
        for name, mask in rules:
            if mask[i]:
                hit.append(name)
        if hit:
            labels.append(";".join(hit))
        else:
            labels.append(FILTER_PASS)
    return pd.Series(labels, index=targets.index, name="filter")


def sample_qc(df, samples, min_correlation=0.85, max_noise_deviations=3.0):
    """
    Per-sample QC on autosomal targets.

    * mean_correlation: mean Spearman correlation against the other samples.
    * noise: MAD of log2(sample / median of the other samples).

    A sample fails when its mean correlation is below ``min_correlation`` or
    its noise is an outlier (median + k * MAD across samples).

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param samples: Reference sample identifiers in matrix-column order.
    :type samples: sequence[str]
    :param min_correlation: Minimum accepted raw sample-to-reference correlation. Defaults
        to ``0.85``.
    :type min_correlation: float
    :param max_noise_deviations: Largest accepted robust deviation from typical sample
        noise. Defaults to ``3.0``.
    :type max_noise_deviations: float

    :returns: Per-sample QC on autosomal targets.
    :rtype: pandas.DataFrame
    """
    autosomal = ~(chromosome_is(df["chr"], "X") | chromosome_is(df["chr"], "Y"))
    columns = []
    for s in samples:
        columns.append(f"{NORM_PREFIX}{s}")
    data = df.loc[autosomal, columns].astype(float)
    data.columns = samples

    corr = data.corr(method="spearman")
    rows = []
    for sample in samples:
        others = []
        for s in samples:
            if s != sample:
                others.append(s)
        if others:
            mean_corr = float(corr.loc[sample, others].mean())
        else:
            mean_corr = np.nan
        if others:
            loo_median = data[others].median(axis=1)
            valid = (loo_median > 0.2) & (data[sample] > 0)
            log2 = np.log2(data.loc[valid, sample] / loo_median[valid])
            if len(log2):
                noise = float(MAD_SCALE * np.median(np.abs(log2 - np.median(log2))))
            else:
                noise = np.nan
        else:
            noise = np.nan
        rows.append({"sample": sample, "mean_correlation": mean_corr, "noise": noise})

    qc = pd.DataFrame(rows)
    noise = qc["noise"].to_numpy()
    finite = noise[np.isfinite(noise)]
    if len(finite) >= 3:
        center = np.median(finite)
        spread = MAD_SCALE * np.median(np.abs(finite - center))
        noise_limit = center + max_noise_deviations * max(spread, 0.01)
    else:
        noise_limit = np.inf

    reasons = []
    for _, row in qc.iterrows():
        why = []
        if not row["mean_correlation"] >= min_correlation:
            why.append("LOW_CORRELATION")
        if np.isfinite(row["noise"]) and row["noise"] > noise_limit:
            why.append("HIGH_NOISE")
        if why:
            reasons.append(";".join(why))
        else:
            reasons.append(FILTER_PASS)
    qc["qc"] = reasons
    qc.attrs["noise_limit"] = float(noise_limit)
    qc.attrs["correlation"] = corr
    return qc


def median_raw_reads(table, samples, adjusted_matrix):
    """
    Per-target median raw read count over ``samples``, skipping the values
    excluded from the sex-adjusted matrix (female chrY, undefined sex on X/Y).
    Raw counts are not rescaled: male chrX/chrY really have half the reads.

    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param samples: Reference sample identifiers in matrix-column order.
    :type samples: sequence[str]
    :param adjusted_matrix: Depth matrix after regional ploidy scaling, with excluded
        entries set to NaN.
    :type adjusted_matrix: numpy.ndarray

    :returns: Per-target median raw read count over ``samples``, skipping the values
        excluded from the sex-adjusted matrix (female chrY, undefined sex on X/Y). Raw
        counts are not rescaled: male chrX/chrY really have half the reads.
    :rtype: numpy.ndarray
    """
    raw_items = []
    for s in samples:
        raw_items.append(f"{RAW_PREFIX}{s}")
    raw = table[raw_items].to_numpy(dtype=float).copy()
    raw[np.isnan(adjusted_matrix)] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmedian(raw, axis=1)


def chrX_dispersion_by_sex(stats, table, matrix, samples, sexes, min_samples=3):
    """
    Replace X non-PAR and PAR dispersion by within-sex values.

    Pooling scaled X non-PAR depths assumes an exact 2:1 ratio. PAR depths
    also depend on alignment allocation between X and Y. Each sex
    with at least ``min_samples`` samples is measured on its own and the
    larger (more conservative) dispersion is kept, since calling uses
    same-sex references on chrX whenever possible. Pooled values remain when
    neither sex has enough samples. Modifies ``stats`` in place.

    :param stats: Per-target location, dispersion and reference-count statistics.
    :type stats: pandas.DataFrame
    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param matrix: Two-dimensional numeric matrix, with targets in rows and samples in
        columns.
    :type matrix: numpy.ndarray
    :param samples: Reference sample identifiers in matrix-column order.
    :type samples: sequence[str]
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param min_samples: Minimum number of usable reference samples required by the
        operation. Defaults to ``3``.
    :type min_samples: int

    :returns: Replace X non-PAR and PAR dispersion by within-sex values.
    :rtype: pandas.DataFrame
    """

    is_x = np.isin(regions(table), ["X_NONPAR", "X_PAR1", "X_PAR2"])
    if not is_x.any():
        return stats
    groups = []
    for sex in ("Male", "Female"):
        sex_group = []
        for i, s in enumerate(samples):
            if sexes.get(s) == sex:
                sex_group.append(i)
        groups.append(sex_group)
    large_groups = []
    for sex_group in groups:
        if len(sex_group) >= min_samples:
            large_groups.append(sex_group)
    groups = large_groups
    if not groups:
        return stats
    per_sex = []
    for g in groups:
        per_sex.append(compute_target_stats(matrix[np.ix_(is_x, g)]))
    for column in ("sd", "mad", "cv", "robust_cv"):
        values_rows = []
        for group in per_sex:
            values_rows.append(group[column].to_numpy())
        values = np.vstack(values_rows)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            worst = np.nanmax(values, axis=0)
        stats.loc[is_x, column] = worst
    return stats


def build_panel_table(normalized_df, samples, sexes, include, params):
    """
    Assemble the panel table from a normalized depth dataframe as produced by
    ``normalize_exon_level`` (raw counts in ``{sample}``, normalized depth in
    ``{sample}_normalized_final``). ``include`` lists the samples used for
    statistics.

    :param normalized_df: Raw or normalized per-target depth table with coordinate and
        sample columns.
    :type normalized_df: pandas.DataFrame
    :param samples: Reference sample identifiers in matrix-column order.
    :type samples: sequence[str]
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param include: Reference samples retained for panel statistics.
    :type include: sequence[str]
    :param params: Settings controlling filtering, normalization or the current operation.
    :type params: dict

    :returns: Assemble the panel table from a normalized depth dataframe as produced by
        ``normalize_exon_level`` (raw counts in ``{sample}``, normalized depth in
        ``{sample}_normalized_final``). ``include`` lists the samples used for statistics.
    :rtype: pandas.DataFrame
    """
    table = normalized_df[META_COLUMNS].copy().reset_index(drop=True)
    for sample in samples:
        table[f"{RAW_PREFIX}{sample}"] = normalized_df[sample].to_numpy()
        table[f"{NORM_PREFIX}{sample}"] = normalized_df[
            f"{sample}_normalized_final"
        ].to_numpy()

    table.attrs["genome_version"] = params.get("genome_version", normalized_df.attrs.get("genome_version", "hg19"))
    matrix = sex_adjusted_matrix(table, include, sexes)
    stats = compute_target_stats(matrix)
    chrX_dispersion_by_sex(stats, table, matrix, include, sexes, params.get("min_target_samples", 3))
    stats["median_reads"] = median_raw_reads(table, include, matrix)
    stats["filter"] = flag_targets(
        table,
        stats,
        cv_metric=params["cv_metric"],
        max_cv=params["max_cv"],
        min_median_reads=params.get("min_median_reads", 20),
        min_median_depth=params.get("min_median_depth"),
        min_gc=params["min_gc"],
        max_gc=params["max_gc"],
        min_mappability=params["min_mappability"],
        min_samples=params["min_target_samples"],
    ).to_numpy()

    sample_cols = []
    for c in table.columns:
        if c.startswith((RAW_PREFIX, NORM_PREFIX)):
            sample_cols.append(c)
    return pd.concat([table[META_COLUMNS], stats, table[sample_cols]], axis=1)


def write_reference_panel(table, metadata, path):

    """
    Write the panel table to Parquet with ``metadata`` stored in the schema; the file
    is written under a temporary name and then moved into place.

    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param metadata: Additional settings and identities recorded in the stage manifest.
    :type metadata: dict
    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    arrow_table = pa.Table.from_pandas(table, preserve_index=False)
    schema_metadata = dict(arrow_table.schema.metadata or {})
    schema_metadata[METADATA_KEY] = json.dumps(metadata).encode("utf-8")
    arrow_table = arrow_table.replace_schema_metadata(schema_metadata)

    tmp_path = f"{path}.tmp"
    pq.write_table(arrow_table, tmp_path, compression="zstd")
    os.replace(tmp_path, path)


def read_panel_metadata(path):
    """
    Metadata only (no table) from a reference panel Parquet file.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Metadata only (no table) from a reference panel Parquet file.
    :rtype: dict
    :raises ValueError: ``path`` is not a GRAPES2 reference panel (missing metadata).
    """

    raw = (pq.read_schema(path).metadata or {}).get(METADATA_KEY)
    if raw is None:
        raise ValueError(f"{path} is not a GRAPES2 reference panel (missing metadata)")
    return json.loads(raw.decode("utf-8"))


def read_reference_panel(path):
    """
    Return (table, metadata) from a reference panel Parquet file.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Panel target table and the metadata decoded from its Parquet schema.
    :rtype: tuple[pandas.DataFrame, dict]
    :raises ValueError: ``path`` is not a GRAPES2 reference panel (missing metadata).
    """

    arrow_table = pq.read_table(path)
    raw = (arrow_table.schema.metadata or {}).get(METADATA_KEY)
    if raw is None:
        raise ValueError(f"{path} is not a GRAPES2 reference panel (missing metadata)")
    return arrow_table.to_pandas(), json.loads(raw.decode("utf-8"))


def plot_target_variability(table, cv_metric, max_cv, output_png):

    """
    Plot the distribution of target variability (``cv_metric``) and the filtered targets.

    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param cv_metric: Per-target variability statistic used to select noisy targets.
    :type cv_metric: str
    :param max_cv: Largest accepted robust coefficient of variation.
    :type max_cv: float
    :param output_png: Destination path for the generated output.
    :type output_png: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    matplotlib.use("Agg")

    cv = table[cv_metric]
    passing = table["filter"] == FILTER_PASS
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))

    finite = cv[np.isfinite(cv)]
    if len(finite):
        upper = float(np.nanpercentile(finite, 99.5))
    else:
        upper = 1.0
    axes[0].hist(finite.clip(upper=upper), bins=80, color="#4C72B0")
    axes[0].axvline(max_cv, color="#C44E52", linestyle="--", label=f"max_cv={max_cv}")
    axes[0].set_xlabel(cv_metric)
    axes[0].set_ylabel("targets")
    axes[0].legend()

    for ax, col, label in [(axes[1], "gc", "GC content (%)"), (axes[2], "map", "Mappability (%)")]:
        ax.scatter(table.loc[passing, col], cv[passing], s=4, alpha=0.4, color="#4C72B0", label="PASS")
        ax.scatter(table.loc[~passing, col], cv[~passing], s=6, alpha=0.6, color="#C44E52", label="filtered")
        ax.axhline(max_cv, color="#C44E52", linestyle="--", linewidth=0.8)
        ax.set_xlabel(label)
        ax.set_ylabel(cv_metric)
        ax.set_ylim(0, max(upper, max_cv * 1.5))
        ax.legend(markerscale=3)

    n_fail = int((~passing).sum())
    fig.suptitle(f"Per-target variability: {n_fail}/{len(table)} targets filtered")
    fig.tight_layout()
    fig.savefig(output_png, dpi=120)
    plt.close(fig)


# Diverging purple-white-red (ColorBrewer PuOr purple arm + RdBu red arm)
DIVERGING_PURPLE_RED = ["#542788", "#998ec3", "#d8daeb", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"]
# Categorical slots for clusters, assigned in fixed order
OUTLIER_COLOR = "#bdbdbd"
CLUSTER_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]


def correlation_clusters(corr, max_clusters=8):
    """
    Average-linkage clustering of samples on 1 - Spearman correlation.

    The tree is breakpoint at the largest gap between successive merge heights,
    considering only breakpoints that give at least two clusters of >= 2 samples;
    single samples split off by the breakpoint are outliers (cluster 0), not
    clusters. Returns (linkage, {sample: cluster number}), clusters numbered
    in dendrogram leaf order. Without such a breakpoint, every sample is cluster 1.

    :param corr: Raw sample/reference correlation used in quality scoring.
    :type corr: float
    :param max_clusters: Largest number of reference-sample clusters to retain. Defaults to
        ``8``.
    :type max_clusters: int

    :returns: Average-linkage clustering of samples on 1 - Spearman correlation.
    :rtype: tuple[numpy.ndarray, dict]
    """

    distance = np.clip(1.0 - corr.to_numpy(dtype=float), 0.0, None)
    distance = (distance + distance.T) / 2.0
    np.fill_diagonal(distance, 0.0)
    tree = linkage(squareform(distance, checks=False), method="average")

    n = len(corr)
    heights = tree[:, 2]  # ascending
    best, best_gap = np.ones(n, dtype=int), 0.0
    # Allow extra cuts for outliers peeled off before real clusters appear
    for k in range(2, n):
        labels = fcluster(tree, k, criterion="maxclust")
        sizes = np.bincount(labels)
        real = int((sizes >= 2).sum())
        if real > max_clusters:
            break
        gap = heights[-k + 1] - heights[-k]  # cutting between these gives k groups
        if real >= 2 and gap > best_gap:
            best, best_gap = labels, gap

    sizes = np.bincount(best)
    renumber = {}
    for leaf in leaves_list(tree):
        if sizes[best[leaf]] >= 2 or len(set(best)) == 1:
            renumber.setdefault(best[leaf], len(renumber) + 1)
    sample_clusters = {}
    for i in range(n):
        sample_clusters[corr.index[i]] = renumber.get(best[i], 0)
    return tree, sample_clusters


def plot_sample_correlation(qc, sexes, min_correlation, output_png):
    """
    Clustered heatmap of the autosomal Spearman correlation between reference
    samples. Samples are ordered by average-linkage clustering (1 - rho), and
    the tree is breakpoint at its largest gap into natural clusters, shown as a
    colour bar and separator lines.

    :param qc: Sample-level quality-control statistics and inclusion labels.
    :type qc: pandas.DataFrame
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param min_correlation: Minimum accepted raw sample-to-reference correlation.
    :type min_correlation: float
    :param output_png: Destination path for the generated output.
    :type output_png: str or pathlib.Path

    :returns: Clustered heatmap of the autosomal Spearman correlation between reference
        samples. Samples are ordered by average-linkage clustering (1 - rho), and the tree
        is breakpoint at its largest gap into natural clusters, shown as a colour bar and
        separator lines.
    :rtype: str or pathlib.Path or None
    """

    matplotlib.use("Agg")

    corr = qc.attrs.get("correlation")
    if corr is None or len(corr) < 3:
        return None
    corr = corr.copy()
    status = dict(zip(qc["sample"], qc["qc"]))
    n_pass_terms = []
    for s in corr.index:
        if status.get(s) == FILTER_PASS:
            n_pass_terms.append(1)
    n_pass = sum(n_pass_terms)
    tree, clusters = correlation_clusters(corr)
    n_clusters_items = set()
    for c in clusters.values():
        if c > 0:
            n_clusters_items.add(c)
    n_clusters = len(n_clusters_items)
    # Cluster 0 holds the outliers
    n_outliers = 0
    for cluster in clusters.values():
        if cluster == 0:
            n_outliers += 1

    colors = {}
    for cluster in set(clusters.values()):
        if cluster > 0:
            colors[cluster] = CLUSTER_COLORS[(cluster - 1) % len(CLUSTER_COLORS)]
        else:
            colors[cluster] = OUTLIER_COLOR
    bar_values = {}
    for s in corr.index:
        bar_values[s] = colors[clusters[s]]
    bar = pd.Series(bar_values, name="Cluster")

    off_diagonal = corr.to_numpy()[~np.eye(len(corr), dtype=bool)]
    vmin, vmax = float(np.nanmin(off_diagonal)), float(np.nanmax(off_diagonal))
    # White = the cohort's typical (median) correlation; red above, purple below
    center = float(np.nanmedian(off_diagonal))
    vmin, vmax = min(vmin, center - 1e-3), max(vmax, center + 1e-3)

    n = len(corr)
    size = min(max(7.0, 0.42 * n + 4.0), 30.0)
    cmap = LinearSegmentedColormap.from_list("grapes_purple_red", DIVERGING_PURPLE_RED)
    sns.set_theme(style="white", font_scale=0.9)
    # Cluster colour bars only when there is more than one cluster
    cluster_bar = None
    if n_clusters > 1:
        cluster_bar = bar
    grid = sns.clustermap(
        corr,
        row_linkage=tree,
        col_linkage=tree,
        cmap=cmap,
        norm=TwoSlopeNorm(vmin=vmin, vcenter=center, vmax=vmax),
        mask=np.eye(n, dtype=bool),
        row_colors=cluster_bar,
        col_colors=cluster_bar,
        annot=n <= 25,
        fmt=".2f",
        annot_kws={"size": max(5, 11 - n // 4)},
        linewidths=0.6,
        linecolor="#ffffff",
        dendrogram_ratio=(0.12, 0.12),
        colors_ratio=0.02,
        figsize=(size, size),
        cbar_pos=(0.04, 0.84, 0.022, 0.10),
        cbar_kws={"label": "Spearman ρ"},
        tree_kws={"linewidths": 1.0, "colors": "#666666"},
    )
    ax = grid.ax_heatmap
    order = []
    for i in grid.dendrogram_row.reordered_ind:
        order.append(corr.index[i])
    cluster_borders = []
    for i in range(1, n):
        if clusters[order[i]] != clusters[order[i - 1]]:
            cluster_borders.append(i)
    for b in cluster_borders:
        ax.axhline(b, color="#191919", linewidth=1.6)
        ax.axvline(b, color="#191919", linewidth=1.6)
    grid.ax_cbar.yaxis.set_ticks_position("left")
    grid.ax_cbar.yaxis.set_label_position("left")
    if n_clusters > 1:
        grid.ax_row_colors.set_xticks([])
        grid.ax_col_colors.set_yticks([])
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="both", length=0, colors="#191919")
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right")

    if n_clusters > 1:
        counts = pd.Series(clusters).value_counts()
        handles = []
        for c in sorted(colors):
            if c > 0:
                handles.append(Patch(color=colors[c], label=f"Cluster {c} ({counts[c]})"))
        if n_outliers:
            handles.append(Patch(color=colors[0], label=f"Outlier ({n_outliers})"))
        grid.figure.legend(
            handles=handles, loc="upper right", bbox_to_anchor=(0.99, 0.995),
            ncol=min(len(handles), 8), frameon=False, fontsize=9, handlelength=1.0,
        )
    grid.figure.suptitle(
        "Reference samples: autosomal Spearman correlation",
        x=0.55, y=0.955, fontsize=12, color="#191919",
    )
    clusters_text = f"{n_clusters} cluster"
    if n_clusters != 1:
        clusters_text = f"{clusters_text}s"
    if n_outliers == 1:
        clusters_text = f"{clusters_text} + 1 outlier"
    elif n_outliers > 1:
        clusters_text = f"{clusters_text} + {n_outliers} outliers"
    lowest = np.nanmin(off_diagonal)
    highest = np.nanmax(off_diagonal)
    subtitle = (
        f"Average linkage on 1 − ρ, cut at the largest gap: {clusters_text}  ·  "
        f"{n_pass}/{n} samples pass QC (min mean ρ {min_correlation})  ·  "
        f"ρ {lowest:.3f}–{highest:.3f}"
    )
    grid.figure.text(0.55, 0.928, subtitle, ha="center", fontsize=8.5, color="#666666")
    grid.figure.subplots_adjust(top=0.9)
    grid.savefig(output_png, dpi=150)
    plt.close(grid.figure)
    return output_png


# Read-depth outputs kept after ``reference create`` so a rerun on the same
# BAMs/BED (e.g. with different filter thresholds) skips TargetDepth.
REUSABLE_INTERMEDIATES = ("*.read.counts.bed", "*.splitted.gc.bed", "*.splitted.map.bed")
OFFTARGET_PANEL_COUNTS = "panel.offtarget.bins.counts.tsv"
# Off-target bin definition and counts, kept so reruns skip counting
OFFTARGET_REUSABLE = (
    "offTarget.pseudowindowed.bed",
    "offTarget.pseudowindowed.gc.map.bed",
)


def log_sample_qc(qc, sexes):
    """
    Log the QC of every panel sample: INFO when it passes, WARNING when not.

    :param qc: Sample-level quality-control statistics and inclusion labels.
    :type qc: pandas.DataFrame
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]

    :returns: None.
    :rtype: None
    """
    for row_index in range(len(qc)):
        row = qc.iloc[row_index]
        if row["qc"] == FILTER_PASS:
            level = logging.INFO
            level_name = "INFO"
        else:
            level = logging.WARNING
            level_name = "WARNING"
        sample_name = row["sample"]
        mean_correlation = row["mean_correlation"]
        noise = row["noise"]
        sample_sex = sexes[sample_name]
        qc_status = row["qc"]
        msg = (
            f" {level_name}: reference sample {sample_name}"
            f"\tcorrelation={mean_correlation:.3f}\tnoise={noise:.3f}"
            f"\tsex={sample_sex}\tqc={qc_status}"
        )
        logging.log(level, msg)


def qc_fields(qc, name, include):
    """
    QC fields of one sample for its panel record.

    :param qc: Sample-level quality-control statistics and inclusion labels.
    :type qc: pandas.DataFrame
    :param name: Identifier used for the sample, field or output.
    :type name: str
    :param include: Reference samples retained for panel statistics.
    :type include: sequence[str]

    :returns: QC fields of one sample for its panel record.
    :rtype: dict
    """
    qc_row = qc.loc[qc["sample"] == name].iloc[0]
    fields = {
        "mean_correlation": round(float(qc_row["mean_correlation"]), 6),
        "noise": round(float(qc_row["noise"]), 6),
        "qc": qc_row["qc"],
        "included": name in include,
    }
    return fields


def new_sample_record(sample, sexes, qc, include):
    """
    Panel metadata record of a sample read from its BAM in this run.

    :param sample: Sample whose analysis attributes are read or updated.
    :type sample: Sample
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param qc: Sample-level quality-control statistics and inclusion labels.
    :type qc: pandas.DataFrame
    :param include: Reference samples retained for panel statistics.
    :type include: sequence[str]

    :returns: Panel metadata record of a sample read from its BAM in this run.
    :rtype: dict
    """
    sex_inference = getattr(sample, "sex_inference", {})
    record = {
        "name": sample.name,
        "bam": os.path.abspath(sample.bam),
        "sex": sexes[sample.name],
        "karyotype": getattr(sample, "karyotype", "unknown"),
        "sex_basis": sex_inference.get("sex_basis"),
        "chrX_ratio_observed": sex_inference.get("chrX_ratio_observed"),
        "chrX_to_autosome_ratio": sex_inference.get("chrX_to_autosome_ratio"),
        "chrY_to_autosome_ratio": sex_inference.get("chrY_to_autosome_ratio"),
        "mean_coverage": getattr(sample, "mean_coverage", None),
        "ontarget_reads": getattr(sample, "ontarget_reads", None),
        "enrichment": getattr(sample, "enrichment", None),
    }
    record.update(qc_fields(qc, sample.name, include))
    return record


def write_panel_reports(table, qc, sexes, sample_records, output_dir, args):
    """
    Target and sample tables, target CV plot and sample correlation table and plot.

    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param qc: Sample-level quality-control statistics and inclusion labels.
    :type qc: pandas.DataFrame
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param sample_records: Sample metadata records to embed in the panel.
    :type sample_records: sequence[dict]
    :param output_dir: Directory containing the operation's inputs or outputs.
    :type output_dir: str or pathlib.Path
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: None.
    :rtype: None
    """
    report_cols = META_COLUMNS + ["n_samples", "median_reads", "mean", "median", "sd", "mad", "cv", "robust_cv", "filter"]
    table[report_cols].to_csv(output_dir / f"{args.name}.targets.tsv", sep="\t", index=False)
    pd.DataFrame(sample_records).to_csv(output_dir / f"{args.name}.samples.tsv", sep="\t", index=False)
    plot_target_variability(table, args.cv_metric, args.max_cv, str(output_dir / f"{args.name}.target_cv.png"))
    # Tables first, so they exist even if the plot cannot be drawn
    qc.attrs["correlation"].round(6).to_csv(output_dir / f"{args.name}.sample_correlation.tsv", sep="\t")
    correlation_png = str(output_dir / f"{args.name}.sample_correlation.png")
    plot_sample_correlation(qc, sexes, args.min_sample_correlation, correlation_png)


def log_panel_summary(panel_path, table, include, samples):
    """
    Log where the panel was written, how many samples it uses and the target filters.

    :param panel_path: Reference-panel Parquet file.
    :type panel_path: str or pathlib.Path
    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param include: Reference samples retained for panel statistics.
    :type include: sequence[str]
    :param samples: Reference sample identifiers in matrix-column order.
    :type samples: sequence[str]

    :returns: None.
    :rtype: None
    """
    msg = f" INFO: Reference panel written to {panel_path}"
    logging.info(msg)
    n_pass = int((table["filter"] == FILTER_PASS).sum())
    n_included = len(include)
    n_samples = len(samples)
    n_table_targets = len(table)
    msg = (
        f" INFO: {n_included}/{n_samples} samples used; "
        f"{n_pass}/{n_table_targets} targets PASS"
    )
    logging.info(msg)
    for label, count in filter_counts(table["filter"]).items():
        msg = f" INFO: \t{label}: {count} targets"
        logging.info(msg)


def create_reference(args):
    """
    Entry point for ``grapes2.py reference create``.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Entry point for ``grapes2.py reference create``.
    :rtype: str
    :raises SystemExit: ``panel_path`` already exists (use --force to overwrite).
    """
    # Imported here, not at the top: modules.normalize imports this module (circular import)
    from modules.normalize import normalize_exon_level

    output_dir = Path(args.output_dir)
    panel_path = output_dir / f"{args.name}.grapes2.ref.parquet"
    if panel_path.exists() and not args.force:
        raise SystemExit(f" ERROR: {panel_path} already exists (use --force to overwrite)")

    # Defaults expected by the shared initialization/coverage stages.
    for key, value in {
        "plot_gene": None,
        "upper_del_cutoff": -0.6,
        "lower_dup_cutoff": 0.4,
        "offtarget": False,
    }.items():
        if not hasattr(args, key):
            setattr(args, key, value)

    sample_list, analysis_dict, ngs_utils_dict, ann_dict = initialize(args)
    # Panel statistics are exon-level only; per-base coverage is not needed.
    analysis_dict["single_exon_cnv"] = False

    if len(sample_list) < 3:
        raise SystemExit(" ERROR: at least 3 BAM files are required to build a reference panel")

    sample_list, analysis_dict = launch_read_depth(sample_list, analysis_dict, ngs_utils_dict, ann_dict)
    offtarget_bins, offtarget_meta = (None, None)
    if getattr(args, "offtarget", False):
        offtarget_bins, offtarget_meta = build_panel_offtarget_bins(sample_list, analysis_dict, ann_dict, args)
    msg = " INFO: Normalizing reference samples by GC content"
    logging.info(msg)
    normalized_df = normalize_exon_level(analysis_dict["unified_raw_depth"], sample_list, ["gc"])

    samples = []
    for s in sample_list:
        samples.append(s.name)

    sexes = {}
    for panel_sample in sample_list:
        sexes[panel_sample.name] = getattr(panel_sample, "gender", "Undefined")
    # Statistics on chrX/chrY only use samples with a typical XX/XY complement
    stats_sexes = {}
    for panel_sample in sample_list:
        stats_sexes[panel_sample.name] = sample_reference_sex(panel_sample)

    table_for_qc = normalized_df[META_COLUMNS].copy()
    for name in samples:
        table_for_qc[f"{NORM_PREFIX}{name}"] = normalized_df[f"{name}_normalized_final"]
    qc = sample_qc(table_for_qc, samples, min_correlation=args.min_sample_correlation)

    if args.keep_outliers:
        include = samples
    else:
        include = qc.loc[qc["qc"] == FILTER_PASS, "sample"].tolist()
    log_sample_qc(qc, sexes)
    if len(include) < 3:
        raise SystemExit(
            f" ERROR: only {len(include)} samples passed QC; at least 3 are required "
            "(use --keep_outliers to override)"
        )

    params = {
        "cv_metric": args.cv_metric,
        "max_cv": args.max_cv,
        "min_median_reads": args.min_median_reads,
        "min_median_depth": args.min_median_depth,
        "min_gc": args.min_gc,
        "max_gc": args.max_gc,
        "min_mappability": args.min_mappability,
        "min_target_samples": 3,
        "genome_version": args.genome_version,
        "min_sample_correlation": args.min_sample_correlation,
        "noise_limit": qc.attrs.get("noise_limit"),
    }
    table = build_panel_table(normalized_df, samples, stats_sexes, include, params)

    sample_records = []
    for s in sample_list:
        sample_records.append(new_sample_record(s, sexes, qc, include))

    n_pass = int((table["filter"] == FILTER_PASS).sum())
    metadata = {
        "ploidy_method": PLOIDY_METHOD,
        "format_version": REFERENCE_FORMAT_VERSION,
        "grapes_version": grapes_version(),
        "normalization": NORMALIZATION_METHOD,
        "created": datetime.now().isoformat(timespec="seconds"),
        "name": args.name,
        "genome_version": args.genome_version,
        "reference_fasta": os.path.abspath(args.reference),
        "bed": os.path.abspath(args.bed),
        "bed_md5": calculate_bed_md5(args.bed),
        "processed_bed_md5": calculate_bed_md5(analysis_dict["bed"]),
        "n_targets": int(len(table)),
        "n_targets_pass": n_pass,
        "params": params,
        "sex_calibration": analysis_dict.get("sex_calibration_used") or {},
        "samples": sample_records,
        "offtarget": offtarget_meta,
    }

    if offtarget_bins is None:
        full_table = table
    else:
        full_table = pd.concat([table, offtarget_bins], ignore_index=True)
    write_reference_panel(full_table, metadata, str(panel_path))

    write_panel_reports(table, qc, sexes, sample_records, output_dir, args)
    log_panel_summary(panel_path, table, include, samples)

    if not getattr(args, "keep_intermediate_files", False):
        remove_tmp_files(str(output_dir), keep=REUSABLE_INTERMEDIATES + OFFTARGET_REUSABLE)
    return str(panel_path)


def stored_sample_reference_sex(record):
    """
    Sex of a stored panel sample when used on chrX/chrY (see panel_reference_sexes).

    :param record: Candidate or analysis record being inspected or updated.
    :type record: dict

    :returns: Sex of a stored panel sample when used on chrX/chrY (see
        panel_reference_sexes).
    :rtype: str
    """
    sex = record.get("sex", "Undefined")
    karyotype = record.get("karyotype")
    if karyotype is None:
        return sex
    return reference_sex(sex, karyotype, record.get("sex_basis"))


def stored_sample_columns(targets, names):
    """
    Raw counts ({name}) and normalized depth ({name}_normalized_final) of stored
    panel samples, as columns in the form build_panel_table expects.

    :param targets: Target intervals and annotations used by this operation.
    :type targets: sequence or pandas.DataFrame
    :param names: Sample identifiers in the order of the associated matrix columns.
    :type names: sequence[str]

    :returns: Raw counts ({name}) and normalized depth ({name}_normalized_final) of stored
        panel samples, as columns in the form build_panel_table expects.
    :rtype: dict
    """
    columns = {}
    for name in names:
        columns[name] = targets[f"{RAW_PREFIX}{name}"].to_numpy()
        columns[f"{name}_normalized_final"] = targets[f"{NORM_PREFIX}{name}"].to_numpy()
    return columns


def same_target_rows(targets, normalized_df):
    """
    True when two tables have the same targets (chr, start, end) in the same order.

    :param targets: Target intervals and annotations used by this operation.
    :type targets: sequence or pandas.DataFrame
    :param normalized_df: Raw or normalized per-target depth table with coordinate and
        sample columns.
    :type normalized_df: pandas.DataFrame

    :returns: True when two tables have the same targets (chr, start, end) in the same
        order.
    :rtype: bool
    """
    if len(targets) != len(normalized_df):
        return False
    for column in ("chr", "start", "end"):
        stored = targets[column].astype(str).to_numpy()
        current = normalized_df[column].astype(str).to_numpy()
        if not np.array_equal(stored, current):
            return False
    return True


def added_offtarget_bins(bins, sample_list, analysis_dict, ann_dict, args, offtarget_meta):
    """
    Off-target bin rows of the panel with the new samples' counts added, and
    the updated off-target metadata. The bins must be the panel's (same pieces).

    :param bins: Off-target bins or windows with coordinates and associated depth metadata.
    :type bins: pandas.DataFrame
    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param ann_dict: Genome annotation paths, including relevant exclusion or mappability
        resources.
    :type ann_dict: dict[str, str]
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace or sequence[str]
    :param offtarget_meta: Metadata describing the off-target bin definition and counts.
    :type offtarget_meta: dict

    :returns: Off-target bin rows of the panel with the new samples' counts added, and the
        updated off-target metadata. The bins must be the panel's (same pieces).
    :rtype: tuple[tuple[int, str], dict]
    :raises SystemExit: the off-target bins of the new samples differ from the panel's.
    """
    new_bins, new_meta = build_panel_offtarget_bins(sample_list, analysis_dict, ann_dict, args)
    if new_meta["pieces_md5"] != offtarget_meta["pieces_md5"]:
        raise SystemExit(" ERROR: the off-target bins of the new samples differ from the panel's")

    keys = ["chr", "start", "end"]
    new_columns = list(keys)
    for column in new_bins.columns:
        if column.startswith(RAW_PREFIX):
            new_columns.append(column)
    merged = bins.merge(new_bins[new_columns], on=keys, how="left", validate="one_to_one")

    raw_columns = []
    for column in merged.columns:
        if column.startswith(RAW_PREFIX):
            raw_columns.append(column)
    autosomal = ~(chromosome_is(merged["chr"], "X") | chromosome_is(merged["chr"], "Y"))
    medians = merged.loc[autosomal, raw_columns].median()
    updated_meta = dict(offtarget_meta)
    if len(medians):
        updated_meta["median_reads_per_bin"] = round(float(medians.median()), 1)
    return merged, updated_meta


def add_to_reference(args):
    """
    Entry point for ``grapes2.py reference add``: a new panel with the samples of
    an existing panel plus new BAMs.

    Only the new BAMs are read. Normalization is per sample (library size and
    its own GC curve), so the stored samples keep their values; what depends on
    all samples is computed again: sample QC (correlations, noise), target
    statistics and filters. The new samples' sex uses the panel's chrX
    calibration, as when calling with the panel.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Entry point for ``grapes2.py reference add``: a new panel with the samples of
        an existing panel plus new BAMs.
    :rtype: str
    :raises SystemExit: ``panel_path`` already exists (use --force to overwrite).
    """
    # Imported here, not at the top: modules.normalize imports this module (circular import)
    from modules.normalize import normalize_exon_level

    panel_table, metadata = read_reference_panel(args.panel)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    panel_path = output_dir / f"{args.name}.grapes2.ref.parquet"
    if panel_path.exists() and not args.force:
        raise SystemExit(f" ERROR: {panel_path} already exists (use --force to overwrite)")

    bed = metadata["bed"]
    if not os.path.isfile(bed):
        raise SystemExit(f" ERROR: the panel BED {bed} is not available")
    if calculate_bed_md5(bed) != metadata["bed_md5"]:
        raise SystemExit(f" ERROR: {bed} changed since the panel was built")

    # The new samples are processed with the panel's own settings
    args.bed = bed
    if not getattr(args, "reference", None):
        args.reference = metadata["reference_fasta"]
    args.genome_version = metadata["genome_version"]
    params = dict(metadata["params"])
    args.cv_metric = params["cv_metric"]
    args.max_cv = params["max_cv"]
    args.min_sample_correlation = params["min_sample_correlation"]
    offtarget_meta = metadata.get("offtarget")
    if offtarget_meta:
        args.offtarget_bin_size = offtarget_meta["bin_size"]
    for key, value in {
        "plot_gene": None,
        "upper_del_cutoff": -0.6,
        "lower_dup_cutoff": 0.4,
        "offtarget": False,
    }.items():
        if not hasattr(args, key):
            setattr(args, key, value)

    sample_list, analysis_dict, ngs_utils_dict, ann_dict = initialize(args)
    analysis_dict["single_exon_cnv"] = False
    # Sex of the new samples with the panel's chrX calibration
    analysis_dict["reference_panel"] = args.panel
    if calculate_bed_md5(analysis_dict["bed"]) != metadata["processed_bed_md5"]:
        raise SystemExit(" ERROR: the targets of this GRAPES2 version differ from the panel's")

    stored_names = []
    for record in metadata["samples"]:
        stored_names.append(record["name"])
    repeated = []
    for new_sample in sample_list:
        if new_sample.name in stored_names:
            repeated.append(new_sample.name)
    if repeated:
        repeated_text = ", ".join(repeated)
        raise SystemExit(f" ERROR: samples already in the panel: {repeated_text}")

    sample_list, analysis_dict = launch_read_depth(sample_list, analysis_dict, ngs_utils_dict, ann_dict)
    msg = " INFO: Normalizing the new samples by GC content"
    logging.info(msg)
    new_df = normalize_exon_level(analysis_dict["unified_raw_depth"], sample_list, ["gc"])

    targets, bins = split_panel_table(panel_table)
    if not same_target_rows(targets, new_df):
        raise SystemExit(" ERROR: the targets of the new samples do not match the panel's")

    new_names = []
    for new_sample in sample_list:
        new_names.append(new_sample.name)
    samples = stored_names + new_names

    # Stored samples first, then the new ones
    combined_columns = stored_sample_columns(targets, stored_names)
    for name in new_names:
        combined_columns[name] = new_df[name].to_numpy()
        combined_columns[f"{name}_normalized_final"] = new_df[f"{name}_normalized_final"].to_numpy()
    combined = pd.concat(
        [targets[META_COLUMNS].reset_index(drop=True), pd.DataFrame(combined_columns)],
        axis=1,
    )
    combined.attrs["genome_version"] = metadata["genome_version"]

    sexes = {}
    stats_sexes = {}
    for record in metadata["samples"]:
        sexes[record["name"]] = record.get("sex", "Undefined")
        stats_sexes[record["name"]] = stored_sample_reference_sex(record)
    for new_sample in sample_list:
        sexes[new_sample.name] = getattr(new_sample, "gender", "Undefined")
        stats_sexes[new_sample.name] = sample_reference_sex(new_sample)

    table_for_qc = combined[META_COLUMNS].copy()
    for name in samples:
        table_for_qc[f"{NORM_PREFIX}{name}"] = combined[f"{name}_normalized_final"]
    qc = sample_qc(table_for_qc, samples, min_correlation=args.min_sample_correlation)
    if args.keep_outliers:
        include = samples
    else:
        include = qc.loc[qc["qc"] == FILTER_PASS, "sample"].tolist()
    log_sample_qc(qc, sexes)
    if len(include) < 3:
        raise SystemExit(
            f" ERROR: only {len(include)} samples passed QC; at least 3 are required "
            "(use --keep_outliers to override)"
        )

    params["noise_limit"] = qc.attrs.get("noise_limit")
    table = build_panel_table(combined, samples, stats_sexes, include, params)

    sample_records = []
    for record in metadata["samples"]:
        updated_record = dict(record)
        updated_record.update(qc_fields(qc, record["name"], include))
        sample_records.append(updated_record)
    for new_sample in sample_list:
        sample_records.append(new_sample_record(new_sample, sexes, qc, include))

    if offtarget_meta:
        bins, offtarget_meta = added_offtarget_bins(bins, sample_list, analysis_dict, ann_dict, args, offtarget_meta)

    history = list(metadata.get("added", []))
    history.append({
        "date": datetime.now().isoformat(timespec="seconds"),
        "from_panel": os.path.abspath(args.panel),
        "samples": new_names,
    })
    updated_metadata = dict(metadata)
    updated_metadata.update({
        "grapes_version": grapes_version(),
        "name": args.name,
        "n_targets": int(len(table)),
        "n_targets_pass": int((table["filter"] == FILTER_PASS).sum()),
        "params": params,
        "samples": sample_records,
        "offtarget": offtarget_meta,
        "added": history,
    })

    if offtarget_meta:
        full_table = pd.concat([table, bins], ignore_index=True)
    else:
        full_table = table
    write_reference_panel(full_table, updated_metadata, str(panel_path))

    write_panel_reports(table, qc, sexes, sample_records, output_dir, args)
    log_panel_summary(panel_path, table, include, samples)

    if not getattr(args, "keep_intermediate_files", False):
        remove_tmp_files(str(output_dir), keep=REUSABLE_INTERMEDIATES + OFFTARGET_REUSABLE)
    return str(panel_path)


def filter_counts(filter_series):
    """
    Number of targets per filter label, most frequent first.

    :param filter_series: Filter labels aligned with the corresponding target rows.
    :type filter_series: pandas.Series

    :returns: Number of targets per filter label, most frequent first.
    :rtype: dict
    """
    counts = {}
    for value in filter_series:
        for label in str(value).split(";"):
            counts[label] = counts.get(label, 0) + 1
    return dict(sorted(counts.items(), key=lambda kv: -kv[1]))


def reference_info(args):
    """
    Entry point for ``grapes2.py reference info``.

    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: None.
    :rtype: None
    """
    table, meta = read_reference_panel(args.panel)
    table, bins = split_panel_table(table)
    print(f"Reference panel : {meta['name']}  ({args.panel})")
    print(f"Created         : {meta['created']}  GRAPES2 {meta['grapes_version']}")
    print(f"Genome / BED    : {meta['genome_version']}  {meta['bed']}  (md5 {meta['bed_md5']})")
    print(f"Normalization   : {meta['normalization']}")
    p = meta["params"]
    print(
        f"Target filters  : {p['cv_metric']} <= {p['max_cv']}, median reads >= {p.get('min_median_reads', 'n/a')}, "
        f"median depth >= {p.get('min_median_depth') or 'off'}, "
        f"GC {p.get('min_gc') or 'off'}-{p.get('max_gc') or 'off'}, mappability >= {p.get('min_mappability') or 'off'}"
    )
    print(f"\nTargets: {meta['n_targets_pass']}/{meta['n_targets']} PASS")
    for label, count in filter_counts(table["filter"]).items():
        print(f"  {label:<16}{count}")

    cv = table.loc[table["filter"] == FILTER_PASS, p["cv_metric"]]
    if len(cv):
        print(
            f"  {p['cv_metric']} (PASS targets): median {cv.median():.3f}, "
            f"p95 {cv.quantile(0.95):.3f}"
        )

    off = meta.get("offtarget")
    if off:
        print(
            f"\nOff-target      : {off['n_bins']} bins of {off['bin_size']} bp off-target sequence "
            f"(MAPQ >= {off['min_mapq']}, padding {off['padding']} bp); median reads/bin "
            f"{off.get('median_reads_per_bin', 'n/a')}"
        )
    else:
        print("\nOff-target      : not included (build with 'reference create --offtarget')")

    samples = pd.DataFrame(meta["samples"])
    print(f"\nSamples: {int(samples['included'].sum())}/{len(samples)} included")
    with pd.option_context("display.width", 200, "display.max_rows", None):
        wanted = ["name", "sex", "karyotype", "mean_coverage", "mean_correlation", "noise", "qc", "included"]
        shown = []
        for c in wanted:
            if c in samples.columns:
                shown.append(c)
        print(samples[shown].to_string(index=False))


def add_reference_subparsers(parser):
    """
    Register ``reference create`` / ``reference add`` / ``reference info`` sub-commands.

    :param parser: Command-line parser whose defaults are updated from the configuration
        file.
    :type parser: argparse.ArgumentParser

    :returns: Register ``reference create`` / ``reference add`` / ``reference info``
        sub-commands.
    :rtype: argparse.ArgumentParser
    """
    sub = parser.add_subparsers(dest="reference_command", required=True)

    create = sub.add_parser("create", help="Build a reference panel from normal BAMs")
    create.add_argument("--bam_dir", required=True, help="Directory with BAMs or a file listing BAM paths")
    create.add_argument("--bed", required=True, help="BED target regions of the panel")
    create.add_argument("-f", "--fasta", required=True, dest="reference", help="Genome FASTA")
    create.add_argument("-g", "--genome_version", required=True, choices=["hg19", "hg38"])
    create.add_argument("-o", "--output_dir", required=True, help="Output/work directory")
    create.add_argument("-n", "--name", default="panel", help="Panel name used for output files (default: panel)")
    create.add_argument("-t", "--threads", type=int, default=4)
    create.add_argument(
        "--cv_metric",
        choices=["robust_cv", "cv"],
        default="robust_cv",
        help="Variability metric used to flag targets: robust_cv = MAD/median (resists "
        "occasional CNV carriers), cv = SD/mean (default: robust_cv)",
    )
    create.add_argument("--max_cv", type=float, default=0.25, help="Flag targets above this CV (default: 0.25)")
    create.add_argument(
        "--min_median_reads",
        type=float,
        default=20,
        help="LOW_COVERAGE when the median raw read count across reference samples is "
        "below this (0 reads = NO_COVERAGE). Above it, targets are judged by CV (default: 20)",
    )
    create.add_argument(
        "--min_median_depth",
        type=float,
        default=None,
        help="Optionally also flag targets whose median normalized depth is below this (default: off)",
    )
    create.add_argument("--min_gc", type=float, default=None, help="Optionally flag targets below this GC%% (default: off; noise is filtered by --max_cv)")
    create.add_argument("--max_gc", type=float, default=None, help="Optionally flag targets above this GC%% (default: off)")
    create.add_argument("--min_mappability", type=float, default=None, help="Optionally flag targets below this mappability %% (default: off)")
    create.add_argument(
        "--offtarget",
        action="store_true",
        help="Also store off-target read counts in fixed bins, so calling with "
        "--offtarget can use panel samples (also for single-sample runs)",
    )
    create.add_argument(
        "--offtarget_bin_size",
        type=int,
        default=100_000,
        help="Off-target bin size in bp of off-target sequence (default: 100000). "
        "Calling merges bins into windows sized for each run's depth",
    )
    create.add_argument(
        "--min_sample_correlation",
        type=float,
        default=0.85,
        help="Exclude reference samples whose mean Spearman correlation is below this (default: 0.85)",
    )
    create.add_argument("--keep_outliers", action="store_true", help="Keep samples that fail QC in the statistics")
    create.add_argument("--keep_intermediate_files", action="store_true")
    create.add_argument("--force", action="store_true", help="Recompute outputs and overwrite an existing panel")
    create.set_defaults(reference_func=create_reference)

    add = sub.add_parser(
        "add",
        help="Build a new reference panel from an existing one plus new normal BAMs",
    )
    add.add_argument("--panel", required=True, help="Existing reference panel (.parquet)")
    add.add_argument("--bam_dir", required=True, help="Directory with the new BAMs or a file listing their paths")
    add.add_argument("-f", "--fasta", dest="reference", default=None,
                     help="Genome FASTA (default: the one the panel was built with)")
    add.add_argument("-o", "--output_dir", required=True, help="Output/work directory")
    add.add_argument("-n", "--name", required=True, help="Name of the new panel (output files)")
    add.add_argument("-t", "--threads", type=int, default=4)
    add.add_argument("--keep_outliers", action="store_true", help="Keep samples that fail QC in the statistics")
    add.add_argument("--keep_intermediate_files", action="store_true")
    add.add_argument("--force", action="store_true", help="Overwrite an existing panel with the same name")
    add.set_defaults(reference_func=add_to_reference)

    info = sub.add_parser("info", help="Summarize a reference panel file")
    info.add_argument("panel", help="Reference panel .parquet file")
    info.set_defaults(reference_func=reference_info)
    return parser


# ---------------------------------------------------------------------------
# Using a panel during CNV calling
# ---------------------------------------------------------------------------

PANEL_SAMPLE_PREFIX = "panel:"


def load_panel_for_calling(path, processed_bed, genome_version, library_only=False, run_samples=None):
    """
    Read a panel and check it is compatible with the current analysis.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param processed_bed: Path to the BED intervals used by this operation.
    :type processed_bed: str or pathlib.Path
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
    :type genome_version: str
    :param library_only: Rebuild depths with library scaling for experimental PCA input.
        Defaults to ``False``.
    :type library_only: bool
    :param run_samples: Identifiers of samples in the current run, excluded where
        self-reference would be invalid. Defaults to ``None``.
    :type run_samples: sequence[str] or None

    :returns: Validated panel targets and metadata, with regional QC refreshed when
        required.
    :rtype: tuple[pandas.DataFrame, dict]
    :raises FileNotFoundError: Reference panel not found: ``path``.
    :raises ValueError: Reference panel ``path`` is incompatible: ``problems_text``.
    """

    if not os.path.isfile(path):
        raise FileNotFoundError(f"Reference panel not found: {path}")
    table, meta = read_reference_panel(path)

    problems = []
    if meta.get("format_version") != REFERENCE_FORMAT_VERSION:
        problems.append(
            f"format version {meta.get('format_version')} (expected {REFERENCE_FORMAT_VERSION})"
        )
    if not library_only and meta.get("normalization") != NORMALIZATION_METHOD:
        problems.append(
            f"normalization '{meta.get('normalization')}' (expected '{NORMALIZATION_METHOD}')"
        )
    if meta.get("genome_version") != genome_version:
        problems.append(f"genome {meta.get('genome_version')} (analysis uses {genome_version})")
    bed_md5 = calculate_bed_md5(processed_bed)
    if meta.get("processed_bed_md5") != bed_md5:
        problems.append(
            f"BED targets differ (panel built from {meta.get('bed')}); rebuild the panel for this BED"
        )
    if problems:
        problems_text = "; ".join(problems)
        raise ValueError(f"Reference panel {path} is incompatible: {problems_text}")
    targets, _ = split_panel_table(table)
    if not library_only and meta.get("ploidy_method") != PLOIDY_METHOD:
        targets, meta = regional_panel_stats(targets, meta)
    if library_only:
        targets, meta = library_scaled_panel(targets, meta, run_samples or [])
    return targets, meta


def library_scaled_panel(table, meta, run_samples):
    """
    Rebuild reference depths and QC from raw counts for PCA input.

    Cached GC-corrected panel depths and their variability statistics cannot
    be mixed with library-only case depths. The panel on disk is unchanged.

    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param meta: Metadata describing the panel, stage or output bundle.
    :type meta: dict
    :param run_samples: Identifiers of samples in the current run, excluded where
        self-reference would be invalid.
    :type run_samples: sequence[str]

    :returns: Rebuild reference depths and QC from raw counts for PCA input.
    :rtype: tuple[pandas.DataFrame, dict]
    :raises ValueError: PCA mode requires raw reference-panel counts; missing:
        ``missing_text``.
    """
    # Imported here, not at the top: modules.normalize imports this module (circular import)
    from modules.normalize import gc_normalize_matrix

    used = panel_used_samples(meta, run_samples, warn=False)
    missing = []
    for name in used:
        if f"{RAW_PREFIX}{name}" not in table:
            missing.append(name)
    if missing:
        missing_text = ", ".join(missing)
        raise ValueError(f"PCA mode requires raw reference-panel counts; missing: {missing_text}")
    if not used:
        raise ValueError("PCA mode requires panel references other than the analysed samples")
    raw_columns = []
    for used_name in used:
        raw_columns.append(f"{RAW_PREFIX}{used_name}")
    raw = table[raw_columns].to_numpy(dtype=float)
    if not np.isfinite(raw).all() or (raw < 0).any():
        raise ValueError("PCA mode requires finite nonnegative raw reference-panel counts")
    _, library = gc_normalize_matrix(
        raw, table["gc"].to_numpy(), (table["end"]-table["start"]).to_numpy(),
        autosome_mask(table["chr"]), correct_gc=False,
    )
    normalized = table[META_COLUMNS].copy()
    for index, name in enumerate(used):
        normalized[name] = raw[:, index]
        normalized[f"{name}_normalized_final"] = np.round(library[:, index], 6)
    panel_sexes = panel_reference_sexes(meta)
    sexes = {}
    for name in used:
        sexes[name] = panel_sexes.get(f"{PANEL_SAMPLE_PREFIX}{name}", "Undefined")
    params = {"cv_metric":"robust_cv", "max_cv":.25, "min_median_reads":20,
              "min_median_depth":.2, "min_gc":None, "max_gc":None,
              "min_mappability":None, "min_target_samples":3}
    params.update(meta.get("params") or {})
    params["genome_version"] = meta.get("genome_version", "hg19")
    rebuilt = build_panel_table(normalized, used, sexes, used, params)
    updated = dict(meta, source_normalization=meta.get("normalization"),
                   normalization=LIBRARY_NORMALIZATION_METHOD)
    return rebuilt, updated


def panel_reference_sexes(meta):

    """
    Sex used for reference matching of every included panel sample, keyed by its
    panel column name.

    :param meta: Metadata describing the panel, stage or output bundle.
    :type meta: dict

    :returns: Sex used for reference matching of every included panel sample, keyed by its
        panel column name.
    :rtype: dict
    """
    sexes = {}
    for record in meta["samples"]:
        if not record.get("included", True):
            continue
        sexes[f"{PANEL_SAMPLE_PREFIX}{record['name']}"] = stored_sample_reference_sex(record)
    return sexes


def panel_used_samples(meta, run_samples, warn=True):
    """
    Included panel samples, minus any that are also being analysed.

    :param meta: Metadata describing the panel, stage or output bundle.
    :type meta: dict
    :param run_samples: Identifiers of samples in the current run, excluded where
        self-reference would be invalid.
    :type run_samples: sequence[str]
    :param warn: Emit diagnostics for reference-panel sample exclusions. Defaults to
        ``True``.
    :type warn: bool

    :returns: Included panel samples, minus any that are also being analysed.
    :rtype: list
    """
    included = []
    for r in meta["samples"]:
        if r.get("included", True):
            included.append(r["name"])
    overlapping = sorted(set(included) & set(run_samples))
    if overlapping and warn:
        overlapping_text = ", ".join(overlapping)
        msg = f" WARNING: Not using panel samples that are also being analysed: {overlapping_text}"
        logging.warning(msg)
    result = []
    for name in included:
        if name not in overlapping:
            result.append(name)
    return result


def split_panel_table(table):
    """
    (target rows, off-target bin rows) of a panel table.

    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame

    :returns: (target rows, off-target bin rows) of a panel table.
    :rtype: tuple[pandas.DataFrame, pandas.DataFrame]
    """
    is_bin = (table["filter"] == FILTER_OFFTARGET_BIN).to_numpy()
    return table.loc[~is_bin].reset_index(drop=True), table.loc[is_bin].reset_index(drop=True)


def load_panel_offtarget_bins(path, run_samples, pieces_md5_value, bin_size):
    """
    Panel off-target bin counts for calling: chr/start/end/exon plus one
    ``panel:NAME`` raw-count column per used panel sample. Returns None when
    the panel has no off-target data; raises when its bins differ from the
    analysis (BED, annotations, bin size, MAPQ or padding).

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param run_samples: Identifiers of samples in the current run, excluded where
        self-reference would be invalid.
    :type run_samples: sequence[str]
    :param pieces_md5_value: Off-target piece BED path or its identity digest, as named.
    :type pieces_md5_value: str
    :param bin_size: Width of off-target bins in bases.
    :type bin_size: int

    :returns: Panel off-target bin counts for calling: chr/start/end/exon plus one
        ``panel:NAME`` raw-count column per used panel sample. Returns None when the panel
        has no off-target data; raises when its bins differ from the analysis (BED,
        annotations, bin size, MAPQ or padding).
    :rtype: pandas.DataFrame or None
    :raises ValueError: Reference panel ``path`` off-target data is incompatible:
        ``problems_text``.
    """

    table, meta = read_reference_panel(path)
    off = meta.get("offtarget")
    if not off:
        return None
    problems = []
    if int(off.get("bin_size", -1)) != int(bin_size):
        problems.append(f"bin size {off.get('bin_size')} (analysis {bin_size})")
    if int(off.get("min_mapq", -1)) != OFFTARGET_MIN_MAPQ:
        problems.append(f"MAPQ {off.get('min_mapq')} (analysis {OFFTARGET_MIN_MAPQ})")
    if int(off.get("padding", -1)) != OFFTARGET_PADDING:
        problems.append(f"padding {off.get('padding')} (analysis {OFFTARGET_PADDING})")
    if off.get("pieces_md5") != pieces_md5_value:
        problems.append("off-target bin definition differs (BED, blacklist or genome annotations)")
    if problems:
        problems_text = "; ".join(problems)
        raise ValueError(f"Reference panel {path} off-target data is incompatible: {problems_text}")
    _, bins = split_panel_table(table)
    used = panel_used_samples(meta, run_samples, warn=False)
    columns = {}
    for n in used:
        columns[f"{RAW_PREFIX}{n}"] = f"{PANEL_SAMPLE_PREFIX}{n}"
    out = bins[["chr", "start", "end", "exon"] + list(columns)].rename(columns=columns)
    out["chr"] = out["chr"].astype(str)
    out[["start", "end"]] = out[["start", "end"]].astype(int)
    return out


def build_panel_offtarget_bins(sample_list, analysis_dict, ann_dict, args):
    """
    Count every reference sample's off-target reads in fixed bins. Returns
    (bin rows for the panel table, off-target metadata).

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param ann_dict: Genome annotation paths, including relevant exclusion or mappability
        resources.
    :type ann_dict: dict[str, str]
    :param args: Parsed command-line settings for this operation.
    :type args: argparse.Namespace

    :returns: Count every reference sample's off-target reads in fixed bins. Returns (bin
        rows for the panel table, off-target metadata).
    :rtype: tuple[pandas.DataFrame, dict]
    """

    bin_size = int(getattr(args, "offtarget_bin_size", None) or 100_000)
    msg = f" INFO: Counting off-target reads in {int(bin_size)} bp bins for the reference panel"
    logging.info(msg)
    create_offtarget_bed(
        analysis_dict["bed"], str(args.output_dir), args.reference, analysis_dict,
        ann_dict["mappability"], ann_dict["chromosomes"], ann_dict["blacklist"], bin_size=bin_size,
    )
    pieces = analysis_dict["offtarget_gc_map"]
    pairs = []
    for s in sample_list:
        pairs.append((s.name, s.bam))
    counts_path = Path(args.output_dir) / OFFTARGET_PANEL_COUNTS
    md5 = pieces_md5(pieces)
    marker = Path(f"{counts_path}.{md5}.q{OFFTARGET_MIN_MAPQ}")
    sample_names = []
    for pair_name, _ in pairs:
        sample_names.append(pair_name)
    counts_are_current = False
    if counts_path.is_file() and marker.is_file():
        counted_samples = list(pd.read_csv(counts_path, sep="\t", nrows=1).columns[7:])
        counts_are_current = counted_samples == sample_names
    if counts_are_current:
        msg = f" INFO: Reusing panel off-target bin counts {counts_path}"
        logging.info(msg)
        bins = pd.read_csv(counts_path, sep="\t")
    else:
        bins = count_bins(pairs, pieces, threads=getattr(args, "threads", 1))
        bins.to_csv(counts_path, sep="\t", index=False)
        for old in Path(args.output_dir).glob(f"{OFFTARGET_PANEL_COUNTS}.*.q*"):
            old.unlink()
        marker.write_text("panel off-target bin counts\n")

    rows = bins[META_COLUMNS].copy()
    rows["filter"] = FILTER_OFFTARGET_BIN
    for name, _ in pairs:
        rows[f"{RAW_PREFIX}{name}"] = bins[name].to_numpy(dtype=float)
    autosomal = ~(chromosome_is(bins["chr"], "X") | chromosome_is(bins["chr"], "Y"))
    medians_items = []
    for n, _ in pairs:
        medians_items.append(n)
    medians = bins.loc[autosomal, medians_items].median()
    median_reads_per_bin = None
    if len(medians):
        median_reads_per_bin = round(float(medians.median()), 1)
    meta = {
        "bin_size": bin_size,
        "min_mapq": OFFTARGET_MIN_MAPQ,
        "padding": OFFTARGET_PADDING,
        "pieces_md5": md5,
        "n_bins": int(len(bins)),
        "median_reads_per_bin": median_reads_per_bin,
    }
    n_bins = int(meta["n_bins"])
    median_reads = meta["median_reads_per_bin"]
    if not median_reads:
        median_reads = 0
    msg = f" INFO: Panel off-target: {n_bins} bins, median {median_reads:.0f} reads per bin per sample"
    logging.info(msg)
    return rows, meta


def apply_panel_to_normalized_depth(df, table, meta, run_samples, filter_targets=True):
    """
    Add panel samples as ``panel:{name}_normalized_final`` columns, matched on
    coordinates, and (optionally) drop targets whose panel FILTER is not PASS.

    Returns (df, excluded_targets_df).

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param meta: Metadata describing the panel, stage or output bundle.
    :type meta: dict
    :param run_samples: Identifiers of samples in the current run, excluded where
        self-reference would be invalid.
    :type run_samples: sequence[str]
    :param filter_targets: Exclude reference-panel rows whose filter does not pass. Defaults
        to ``True``.
    :type filter_targets: bool

    :returns: Add panel samples as ``panel:{name}_normalized_final`` columns, matched on
        coordinates, and (optionally) drop targets whose panel FILTER is not PASS.
    :rtype: tuple[pandas.DataFrame, pandas.DataFrame]
    :raises ValueError: ``int(missing.sum())`` analysis targets are absent from the
        reference panel.
    """
    keys = ["chr", "start", "end"]
    used = panel_used_samples(meta, run_samples)

    panel_cols = {}
    for n in used:
        panel_cols[f"{NORM_PREFIX}{n}"] = f"{PANEL_SAMPLE_PREFIX}{n}_normalized_final"
    panel = table[keys + ["filter"] + list(panel_cols)].rename(columns=panel_cols)
    panel = panel.rename(columns={"filter": "panel_filter"})
    panel["chr"] = panel["chr"].astype(str)
    panel["start"] = panel["start"].astype(int)
    panel["end"] = panel["end"].astype(int)

    df = df.copy()
    df["chr"] = df["chr"].astype(str)
    merged = df.merge(panel, on=keys, how="left", validate="one_to_one")

    missing = merged["panel_filter"].isna()
    if missing.any():
        raise ValueError(
            f"{int(missing.sum())} analysis targets are absent from the reference panel"
        )

    excluded = merged.loc[merged["panel_filter"] != FILTER_PASS, ["chr", "start", "end", "exon", "panel_filter"]]
    if filter_targets:
        merged = merged.loc[merged["panel_filter"] == FILTER_PASS]
        n_excluded = len(excluded)
        n_targets = len(df)
        msg = f" INFO: Reference panel excluded {n_excluded}/{n_targets} targets (non-PASS)"
        logging.info(msg)
    n_used = len(used)
    msg = f" INFO: Added {n_used} reference panel samples"
    logging.info(msg)
    merged = merged.drop(columns=["panel_filter"]).reset_index(drop=True)
    merged.attrs["genome_version"] = meta.get("genome_version", df.attrs.get("genome_version", "hg19"))
    return merged, excluded


def regional_panel_stats(table, meta):
    """
    Recalculate legacy panel QC from stored depths using its actual build.

    No coverage is renormalized and the panel on disk is unchanged. This
    removes outdated PAR scaling from panel filters and variability estimates.

    :param table: Input table; row and column requirements are described above.
    :type table: pandas.DataFrame
    :param meta: Metadata describing the panel, stage or output bundle.
    :type meta: dict

    :returns: Recalculate legacy panel QC from stored depths using its actual build.
    :rtype: tuple[pandas.DataFrame, dict]
    """
    samples = []
    for r in meta["samples"]:
        samples.append(r["name"])
    include = []
    for r in meta["samples"]:
        if r.get("included", True):
            include.append(r["name"])
    panel_sexes = panel_reference_sexes(meta)
    sexes = {}
    for s in samples:
        sexes[s] = panel_sexes.get(f"{PANEL_SAMPLE_PREFIX}{s}", "Undefined")
    normalized = table[META_COLUMNS].copy()
    for name in samples:
        normalized[name] = table[f"{RAW_PREFIX}{name}"].to_numpy()
        normalized[f"{name}_normalized_final"] = table[f"{NORM_PREFIX}{name}"].to_numpy()
    if "params" in meta:
        params = dict(meta["params"], genome_version=meta["genome_version"])
        rebuilt = build_panel_table(normalized, samples, sexes, include, params)
    else:
        # Early panels did not retain filter thresholds. Keep their explicit
        # filter decisions while refreshing the numeric regional statistics.
        rebuilt = table.copy()
        rebuilt.attrs["genome_version"] = meta["genome_version"]
        matrix = sex_adjusted_matrix(rebuilt, include, sexes)
        stats = compute_target_stats(matrix)
        chrX_dispersion_by_sex(stats, rebuilt, matrix, include, sexes)
        for column in stats:
            rebuilt[column] = stats[column].to_numpy()
    return rebuilt, dict(meta, ploidy_method=PLOIDY_METHOD)
