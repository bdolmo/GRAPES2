#!/usr/bin/env python3

import logging
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

from modules.utils import atomic_write_dataframe, update_stage_manifest

pd.options.mode.chained_assignment = None  # default='warn'


def launch_sample_clustering(sample_list, analysis_dict):
    """
    Choose the references of every sample: depth correlation between samples, then
    excluded pairs (sample groups and technical replicates), then the clustering.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Choose the references of every sample: depth correlation between samples, then
        excluded pairs (sample groups and technical replicates), then the clustering.
    :rtype: tuple[list[Sample], dict]
    """

    sample_list, analysis_dict = calculate_depth_correlation(sample_list, analysis_dict)

    excluded_pairs = load_sample_groups(analysis_dict.get("sample_groups"))
    excluded_pairs |= detect_replicate_pairs(
        pd.read_csv(analysis_dict["residual_correlation_tsv"], sep="\t", index_col=0)
    )
    analysis_dict["excluded_reference_pairs"] = excluded_pairs

    sample_list = cluster_samples(
        analysis_dict["correlation_tsv"],
        sample_list,
        analysis_dict,
        min_correlation=float(analysis_dict.get("min_reference_correlation", 0.85)),
        min_refs=int(analysis_dict.get("min_reference_samples", 3)),
        max_refs=int(analysis_dict.get("max_reference_samples", 10)),
    )

    analysis_dict = create_heatmap(sample_list, analysis_dict)

    return sample_list, analysis_dict


def cluster_samples(corr_tsv, sample_list, analysis_dict, min_correlation=0.85, min_refs=3, max_refs=10):
    """
    Select the best references using a raw Spearman correlation threshold.

    :param corr_tsv: Residual-correlation matrix or path to the raw correlation table, as
        named.
    :type corr_tsv: pandas.DataFrame or str
    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict
    :param min_correlation: Minimum accepted raw Spearman correlation for a selected
        reference. Defaults to ``0.85``.
    :type min_correlation: float
    :param min_refs: Minimum number of usable reference samples required by the operation.
        Defaults to ``3``.
    :type min_refs: int
    :param max_refs: Maximum number of reference samples to retain. Defaults to ``10``.
    :type max_refs: int

    :returns: Select the best references using a raw Spearman correlation threshold.
    :rtype: list[Sample]
    :raises ValueError: min_reference_correlation must be between -1 and 1.
    """
    if not -1.0 <= min_correlation <= 1.0:
        raise ValueError("min_reference_correlation must be between -1 and 1")
    if min_refs < 1:
        raise ValueError("min_reference_samples must be at least 1")
    if max_refs < min_refs:
        raise ValueError("max_reference_samples must be >= min_reference_samples")

    similarity_df = pd.read_csv(corr_tsv, sep="\t", index_col=0)
    excluded_pairs = analysis_dict.get("excluded_reference_pairs") or set()

    corr_dict = defaultdict(dict)
    for current_sample in similarity_df.index:
        candidates = []
        for reference_name, similarity in similarity_df.loc[current_sample].items():
            if reference_name == current_sample or not np.isfinite(similarity):
                continue
            if frozenset((current_sample, reference_name)) in excluded_pairs:
                continue
            raw_correlation = (2.0 * float(similarity)) - 1.0
            if raw_correlation < min_correlation:
                continue
            candidates.append(
                (reference_name, float(similarity), raw_correlation)
            )

        candidates.sort(key=lambda item: item[2], reverse=True)
        selected = candidates[:max_refs]
        # Off-target windows exist only for in-run samples (reference panels
        # store on-target depth only), so they get their own in-run list.
        # Off-target references come from the run only (panel samples have no off-target reads)
        offtarget_references = []
        for reference_name, reference_similarity, _ in candidates:
            if not str(reference_name).startswith("panel:"):
                offtarget_references.append((reference_name, round(reference_similarity, 6)))
        corr_dict[current_sample]["offtarget_references"] = offtarget_references[:max_refs]
        corr_dict[current_sample]["n_references"] = len(selected)
        correlations = {}
        for reference_name, reference_similarity, _ in selected:
            correlations[reference_name] = round(reference_similarity, 6)
        corr_dict[current_sample]["correlations"] = correlations
        if selected:
            correlations = []
            for item in selected:
                correlations.append(item[1])
            corr_dict[current_sample]["mean_correlation"] = round(float(np.mean(correlations)), 6)
        else:
            corr_dict[current_sample]["mean_correlation"] = 0.0
        if selected:
            raw_correlations = []
            for item in selected:
                raw_correlations.append(item[2])
            corr_dict[current_sample]["mean_raw_correlation"] = round(float(np.mean(raw_correlations)), 6)
        else:
            corr_dict[current_sample]["mean_raw_correlation"] = 0.0

    # Gather data for reporting later
    for sample in sample_list:
        sample_name = str(sample.name)

        # print(sample_name, corr_dict[sample_name])
        nrefs = corr_dict[sample_name]["n_references"]
        if nrefs >= min_refs:
            sample.add("analyzable", "True")
            sample.analysis_json["analyzable"] = "True"
        else:
            sample.add("analyzable", "False")
            sample.analysis_json["analyzable"] = "False"
            msg = (
                f" WARNING: Sample {sample_name} has only {nrefs} references with raw Spearman "
                f">= {min_correlation:.3f}; at least {min_refs} are required"
            )
            logging.warning(msg)
        sample.add("mean_correlation", corr_dict[sample_name]["mean_correlation"])
        sample.analysis_json["mean_correlation"] = corr_dict[sample_name]["mean_correlation"]
        sample.analysis_json["mean_raw_reference_correlation"] = corr_dict[
            sample_name
        ]["mean_raw_correlation"]
        sample.add(
            "mean_raw_reference_correlation",
            corr_dict[sample_name]["mean_raw_correlation"],
        )
        sample.analysis_json["reference_count"] = nrefs
        ref_dict = list(corr_dict[sample_name]["correlations"].items())
        sample.add("references", ref_dict)
        if analysis_dict.get("offtarget") and not analysis_dict.get("offtarget_panel_samples"):
            # Without panel off-target data, windows use in-run references only
            offtarget_refs = corr_dict[sample_name].get("offtarget_references", [])
            if len(offtarget_refs) < min_refs:
                n_offtarget_refs = len(offtarget_refs)
                msg = (
                    f" WARNING: {sample_name} has {n_offtarget_refs} in-run references for off-target windows "
                    f"(at least {min_refs} required); its off-target windows are not used"
                )
                logging.warning(msg)
                offtarget_refs = []
            sample.add("offtarget_references", offtarget_refs)
            sample.analysis_json["offtarget_reference_count"] = len(offtarget_refs)

        if nrefs >= min_refs:
            mean_raw_correlation = corr_dict[sample_name]["mean_raw_correlation"]
            msg = f" INFO: Selected {nrefs} references for {sample_name} (mean raw Spearman {mean_raw_correlation:.3f})"
            logging.info(msg)

    return sample_list


AUTOSOME_NAMES = set()
for i in range(1, 23):
    AUTOSOME_NAMES.add(str(i))
RESIDUAL_MIN_MEDIAN_DEPTH = 0.2
REPLICATE_MIN_RESIDUAL_CORRELATION = 0.8
REPLICATE_GAP_FRACTION = 0.5
REPLICATE_BATCH_SIZE = 4  # linked samples: a batch rather than replicates


def depth_matrix_for_correlation(df):
    """
    Autosomal ``{sample}_normalized_final`` columns, renamed to sample names.

    Sex chromosomes are excluded so that reference choice is not driven by
    sex (chrX/chrY are handled by sex matching in the ratio step).

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame

    :returns: Autosomal ``{sample}_normalized_final`` columns, renamed to sample names.
    :rtype: pandas.DataFrame
    """
    normalized_final_cols = []
    for col in df.columns:
        if col.endswith("_normalized_final"):
            normalized_final_cols.append(col)
    autosomal = (
        df["chr"].astype(str).str.replace("chr", "", regex=False).isin(AUTOSOME_NAMES)
    )
    data = df.loc[autosomal, normalized_final_cols].astype(float)
    sample_names = []
    for column_name in normalized_final_cols:
        sample_names.append(column_name[: -len("_normalized_final")])
    data.columns = sample_names
    return data


def residual_correlation(data, min_median_depth=RESIDUAL_MIN_MEDIAN_DEPTH):
    """
    Pearson correlation of each sample's log2 deviation from the per-target
    median. The shared capture profile is removed, leaving sample-specific
    (batch/library) structure.

    :param data: Values used by the calculation, in their original order.
    :type data: array-like
    :param min_median_depth: Minimum reference median depth or read count for a usable
        target. Defaults to ``RESIDUAL_MIN_MEDIAN_DEPTH``.
    :type min_median_depth: float

    :returns: Pearson correlation of each sample's log2 deviation from the per-target
        median. The shared capture profile is removed, leaving sample-specific
        (batch/library) structure.
    :rtype: pandas.DataFrame
    """
    median = data.median(axis=1)
    usable = data.loc[median > min_median_depth]
    log2 = np.log2(usable.clip(lower=0.01))
    centered = log2.sub(log2.median(axis=1), axis=0)
    return centered.corr(method="pearson")


def outlier_pairs(residual_df):
    """
    Pairs whose residual correlation is an outlier for both samples: at least
    REPLICATE_MIN_RESIDUAL_CORRELATION and more than REPLICATE_GAP_FRACTION of
    the way from the sample's 75th-percentile residual correlation to 1. The
    75th percentile is robust to bimodal batches and to a few replicates.

    :param residual_df: Residual-correlation matrix or path to the raw correlation table, as
        named.
    :type residual_df: pandas.DataFrame or str

    :returns: Pairs whose residual correlation is an outlier for both samples: at least
        REPLICATE_MIN_RESIDUAL_CORRELATION and more than REPLICATE_GAP_FRACTION of the way
        from the sample's 75th-percentile residual correlation to 1. The 75th percentile is
        robust to bimodal batches and to a few replicates.
    :rtype: dict
    """
    pairs = {}
    names = list(residual_df.index)
    limits = {}
    for name in names:
        others = residual_df.loc[name].drop(labels=[name]).to_numpy(dtype=float)
        others = others[np.isfinite(others)]
        if len(others) < 3:
            limits[name] = np.inf
            continue
        q75 = float(np.percentile(others, 75))
        limits[name] = max(
            REPLICATE_MIN_RESIDUAL_CORRELATION,
            q75 + REPLICATE_GAP_FRACTION * (1.0 - q75),
        )
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            value = residual_df.loc[a, b]
            if np.isfinite(value) and value > limits[a] and value > limits[b]:
                pairs[frozenset((a, b))] = float(value)
    return pairs


def linked_groups(pairs):
    """
    Groups of samples connected through ``pairs``.

    :param pairs: Sample pairs or value pairs used by the calculation.
    :type pairs: sequence[tuple]

    :returns: Groups of samples connected through ``pairs``.
    :rtype: list
    """
    groups = []
    for pair in pairs:
        merged = set(pair)
        rest = []
        for group in groups:
            if group & merged:
                merged |= group
            else:
                rest.append(group)
        groups = rest + [merged]
    return groups


def replicate_pairs(residual_df):
    """
    {pair: residual correlation}; batches of similar samples are not replicates.

    :param residual_df: Residual-correlation matrix or path to the raw correlation table, as
        named.
    :type residual_df: pandas.DataFrame or str

    :returns: {pair: residual correlation}; batches of similar samples are not replicates.
    :rtype: dict
    """
    pairs = outlier_pairs(residual_df)
    for group in linked_groups(pairs):
        if len(group) < REPLICATE_BATCH_SIZE:
            continue
        members = []
        for name in residual_df.index:
            if name in group:
                members.append(name)
        n_members = len(members)
        members_text = ", ".join(members)
        msg = f" INFO: {n_members} samples look like a separate batch and can be references for each other: {members_text}"
        logging.info(msg)
        within = {}
        if len(members) < len(residual_df):
            within = replicate_pairs(residual_df.loc[members, members])
        kept_pairs = {}
        for pair, value in pairs.items():
            if not pair <= group or pair in within:
                kept_pairs[pair] = value
        pairs = kept_pairs
    return pairs


def detect_replicate_pairs(residual_df):
    """
    Pairs that look like technical replicates (same library), which would
    cancel each other's CNVs: see outlier_pairs.

    A minority batch is similar in the same way (its members stand out from the
    rest of the run), but its samples are each other's best references. So
    REPLICATE_BATCH_SIZE or more linked samples are a batch, not replicates, and
    only pairs that also stand out within the batch are kept. Several replicates
    of one individual can look like a batch too: use --sample_groups for those.

    :param residual_df: Residual-correlation matrix or path to the raw correlation table, as
        named.
    :type residual_df: pandas.DataFrame or str

    :returns: Pairs that look like technical replicates (same library), which would cancel
        each other's CNVs: see outlier_pairs.
    :rtype: set
    """
    pairs = replicate_pairs(residual_df)
    for pair, value in pairs.items():
        a, b = sorted(pair)
        msg = (
            f" WARNING: {a} and {b} look like technical replicates "
            f"(residual correlation {value:.3f}); they will not be used as "
            "references for each other"
        )
        logging.warning(msg)
    return set(pairs)


def load_sample_groups(path):
    """
    Read a TSV of ``sample<TAB>group`` (e.g. individual ID). Samples sharing a
    group are never used as references for each other. Panel samples may be
    listed by their plain name.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: Read a TSV of ``sample<TAB>group`` (e.g. individual ID). Samples sharing a
        group are never used as references for each other. Panel samples may be listed by
        their plain name.
    :rtype: set
    :raises ValueError: Invalid --sample_groups line (expected sample<TAB>group): ``line``.
    """
    pairs = set()
    if not path:
        return pairs
    groups = defaultdict(list)
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"Invalid --sample_groups line (expected sample<TAB>group): {line!r}")
            groups[fields[1].strip()].append(fields[0].strip())
    for group, members in groups.items():
        names_items = set()
        for m in members:
            names_items.add(f"panel:{m}")
        names = set(members) | names_items
        for a in names:
            for b in names:
                if a != b:
                    pairs.add(frozenset((a, b)))
        if len(members) > 1:
            members_text = ", ".join(members)
            msg = f" INFO: Sample group {group}: {members_text} will not reference each other"
            logging.info(msg)
    return pairs


def calculate_depth_correlation(sample_list, analysis_dict):
    """
    Spearman and residual correlation matrices over autosomal targets.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Spearman and residual correlation matrices over autosomal targets.
    :rtype: tuple[list[Sample], dict]
    """
    df = pd.read_csv(analysis_dict["normalized_depth"], sep="\t")
    data = depth_matrix_for_correlation(df)
    names_list = list(data.columns)

    raw_correlation = data.corr(method="spearman")
    similarity_correlation = (raw_correlation + 1) / 2
    residual = residual_correlation(data)

    for sample in sample_list:
        sample.analysis_json["correlation_matrix"] = similarity_correlation.to_json()

    output_dir = Path(analysis_dict["output_dir"])
    correlation_tsv = str(output_dir / "correlation.tsv")
    raw_correlation_tsv = str(output_dir / "correlation.raw.tsv")
    residual_correlation_tsv = str(output_dir / "correlation.residual.tsv")
    for matrix, path in [
        (similarity_correlation, correlation_tsv),
        (raw_correlation, raw_correlation_tsv),
        (residual, residual_correlation_tsv),
    ]:
        atomic_write_dataframe(matrix, path, sep="\t", index=True)

    analysis_dict["correlation_tsv"] = correlation_tsv
    analysis_dict["raw_correlation_tsv"] = raw_correlation_tsv
    analysis_dict["residual_correlation_tsv"] = residual_correlation_tsv
    update_stage_manifest(
        analysis_dict["output_dir"],
        "sample_correlation",
        [correlation_tsv, raw_correlation_tsv, residual_correlation_tsv],
        metadata={
            "sample_and_baseline_count": len(names_list),
            "autosomal_targets": int(len(data)),
        },
    )

    return sample_list, analysis_dict


def create_heatmap(sample_list, analysis_dict):
    """
    Draw correlation.heatmap.png, the clustered raw correlation between samples.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Draw correlation.heatmap.png, the clustered raw correlation between samples.
    :rtype: dict
    """
    # Reuse the matrix computed in calculate_depth_correlation
    dat_corr = pd.read_csv(analysis_dict["raw_correlation_tsv"], sep="\t", index_col=0)

    # Clustering needs at least two samples and finite correlations
    if len(dat_corr) < 2 or not np.isfinite(dat_corr.to_numpy()).all():
        msg = " INFO: Skipping the correlation heatmap (fewer than 2 samples or missing correlations)"
        logging.info(msg)
        return analysis_dict

    sns.set_context("talk")
    sns.set(font_scale=1.4)
    heatmap = sns.clustermap(dat_corr, metric="correlation", cmap="coolwarm")
    correlation_plot_name = "correlation.heatmap.png"
    correlation_plot = str(Path(analysis_dict["output_dir"]) / correlation_plot_name)
    heatmap.figure.savefig(correlation_plot, dpi=400)

    return analysis_dict
