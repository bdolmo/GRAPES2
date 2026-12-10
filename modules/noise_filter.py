"""
Row (target / off-target window) noise filter applied at calling time.

The same rule as reference-panel target filtering: per-row robust CV
(1.4826 * MAD / median) of normalized depth across the reference pool (run
samples plus reference-panel samples), with chrX/chrY on a diploid scale and
chrX dispersion measured within each sex. Rows above ``max_cv`` are removed,
so noise, not GC or mappability, decides which regions are callable.
"""
import logging

import numpy as np

from modules.reference_panel import (
    NORM_PREFIX,
    chrX_dispersion_by_sex,
    compute_target_stats,
    sex_adjusted_matrix,
)

DEFAULT_MAX_CV = 0.25
MIN_POOL_SAMPLES = 5
SUFFIX = "_normalized_final"


def pool_columns(df):
    """
    Columns of the normalized-depth table that belong to reference pool samples.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame

    :returns: Columns of the normalized-depth table that belong to reference pool samples.
    :rtype: list
    """
    result = []
    for c in df.columns:
        if c.endswith(SUFFIX):
            result.append(c)
    return result


def row_robust_cv(df, sexes, min_samples=MIN_POOL_SAMPLES):
    """
    (robust_cv, n_samples) per row over all ``*_normalized_final`` columns.
    ``sexes`` maps sample names (column prefix) to Male/Female/Undefined.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param min_samples: Minimum number of usable reference samples required by the
        operation. Defaults to ``MIN_POOL_SAMPLES``.
    :type min_samples: int

    :returns: (robust_cv, n_samples) per row over all ``*_normalized_final`` columns.
        ``sexes`` maps sample names (column prefix) to Male/Female/Undefined.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    """

    columns = pool_columns(df)
    names = []
    for c in columns:
        names.append(c[: -len(SUFFIX)])
    table_items = []
    for c in ("chr", "start", "end"):
        if c in df:
            table_items.append(c)
    table = df[table_items].copy()
    table.attrs.update(df.attrs)
    for name, column in zip(names, columns):
        table[f"{NORM_PREFIX}{name}"] = df[column].to_numpy(dtype=float)
    matrix = sex_adjusted_matrix(table, names, sexes)
    stats = compute_target_stats(matrix)
    chrX_dispersion_by_sex(stats, table, matrix, names, sexes, min_samples=3)
    return stats["robust_cv"].to_numpy(), stats["n_samples"].to_numpy()


def drop_noisy_rows(df, sexes, max_cv=DEFAULT_MAX_CV, min_samples=MIN_POOL_SAMPLES, label="targets"):
    """
    Remove rows whose robust CV across the reference pool exceeds ``max_cv``
    (rows whose CV cannot be computed, e.g. zero median, count as noisy).
    Rows with fewer than ``min_samples`` usable values are kept: there is not
    enough data to judge them. Returns (kept_df, removed_df).

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param sexes: Sample identifiers mapped to Male, Female or Undefined reference-sex
        labels.
    :type sexes: dict[str, str]
    :param max_cv: Largest accepted robust coefficient of variation. Defaults to
        ``DEFAULT_MAX_CV``.
    :type max_cv: float
    :param min_samples: Minimum number of usable reference samples required by the
        operation. Defaults to ``MIN_POOL_SAMPLES``.
    :type min_samples: int
    :param label: Text included in the returned label or report. Defaults to ``'targets'``.
    :type label: str

    :returns: Remove rows whose robust CV across the reference pool exceeds ``max_cv`` (rows
        whose CV cannot be computed, e.g. zero median, count as noisy). Rows with fewer than
        ``min_samples`` usable values are kept: there is not enough data to judge them.
        Returns (kept_df, removed_df).
    :rtype: tuple[pandas.DataFrame, pandas.DataFrame]
    """
    if max_cv is None or df.empty:
        return df, df.iloc[0:0]
    cv, n = row_robust_cv(df, sexes)
    judged = n >= min_samples
    if not judged.any():
        msg = f" INFO: Noise filter skipped for {label}: fewer than {min_samples} samples in the reference pool"
        logging.info(msg)
        return df, df.iloc[0:0]
    noisy = judged & ~(cv <= max_cv)
    removed = df.loc[noisy, ["chr", "start", "end", "exon"]].copy()
    removed["robust_cv"] = np.round(cv[noisy], 4)
    n_noisy = int(noisy.sum())
    n_rows = len(df)
    n_pool = len(pool_columns(df))
    msg = f" INFO: Noise filter: removed {n_noisy} of {n_rows} {label} with robust CV > {max_cv:.2f} across {n_pool} pool samples"
    logging.info(msg)
    return df.loc[~noisy].reset_index(drop=True), removed.reset_index(drop=True)
