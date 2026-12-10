"""Build-aware copy-number baselines for BED intervals.

PARs are represented on X. Their homologous Y intervals are deliberately
uninformative: treating both representations as diploid would count the same
locus twice. Intervals crossing a boundary are also uninformative; their
coverage cannot be assigned a single integer baseline without recounting.
"""

import numpy as np

from modules.sex_inference import PAR_REGIONS

PLOIDY_METHOD = "regional_par_v1"


def region(chrom, start=None, end=None, genome_version="hg19"):
    """
    Classify a 0-based, half-open interval, accepting chr-prefixed contigs.

    Coordinate-free legacy tables retain non-PAR sex-chromosome semantics.
    Production callers supply coordinates and the selected reference build.

    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Zero-based interval start, included in the interval. Defaults to ``None``.
    :type start: int or None
    :param end: Zero-based interval end, excluded from the interval. Defaults to ``None``.
    :type end: int or None
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
        Defaults to ``'hg19'``.
    :type genome_version: str

    :returns: Region label: AUTOSOME, X/Y_NONPAR, X/Y_PAR1, X/Y_PAR2 or BOUNDARY.
    :rtype: str
    :raises ValueError: Unsupported PAR reference build: ``genome_version``.
    """
    if genome_version not in PAR_REGIONS:
        raise ValueError(f"Unsupported PAR reference build: {genome_version}")
    chrom = str(chrom).removeprefix("chr").upper()
    if chrom not in ("X", "Y"):
        return "AUTOSOME"
    if start is None or end is None:
        return f"{chrom}_NONPAR"
    start, end = int(start), int(end)
    if start < 0 or end <= start:
        return "BOUNDARY"
    for i, (left, right) in enumerate(PAR_REGIONS[genome_version][chrom], 1):
        left -= 1  # shared PAR table uses 1-based inclusive coordinates
        if start < right and end > left:
            if start >= left and end <= right:
                return f"{chrom}_PAR{i}"
            else:
                return "BOUNDARY"
    return f"{chrom}_NONPAR"


def regions(df, genome_version=None):
    """
    Return region labels aligned with dataframe row order, not its index.

    Only chrX and chrY rows need region(); every other row is AUTOSOME, so
    the per-row work is limited to the sex chromosomes.

    :param df: BED-like rows containing chr and optionally start/end; genome_version may be
        set in dataframe attributes.
    :type df: pandas.DataFrame
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
        Defaults to ``None``.
    :type genome_version: str or None

    :returns: One region label per input row, preserving row order.
    :rtype: numpy.ndarray
    :raises ValueError: Unsupported PAR reference build: ``build``.
    """
    build = genome_version or df.attrs.get("genome_version", "hg19")
    n_rows = len(df)
    # region() rejects an unknown build for any row, autosomes included
    if n_rows and build not in PAR_REGIONS:
        raise ValueError(f"Unsupported PAR reference build: {build}")

    chromosomes = df["chr"].astype(str).str.removeprefix("chr").str.upper().to_numpy()
    is_sex_chromosome = (chromosomes == "X") | (chromosomes == "Y")
    labels = np.full(n_rows, "AUTOSOME", dtype=object)
    has_coordinates = "start" in df and "end" in df
    if has_coordinates:
        starts = df["start"].to_numpy()
        ends = df["end"].to_numpy()
    chromosome_names = df["chr"].to_numpy()
    for i in np.flatnonzero(is_sex_chromosome):
        if has_coordinates:
            labels[i] = region(chromosome_names[i], starts[i], ends[i], build)
        else:
            labels[i] = region(chromosome_names[i], genome_version=build)
    return np.array(labels.tolist())


def region_copy_number(label, sex):
    """
    Expected biological CN; NaN means no supported comparison baseline.

    :param label: One label returned by region(), including PAR, non-PAR and unsupported
        boundary labels.
    :type label: str
    :param sex: Sample sex or chromosome-complement label used to select the regional
        baseline.
    :type sex: str

    :returns: Expected copy number, or NaN when the region has no supported baseline.
    :rtype: float
    """
    if label in ("AUTOSOME", "X_PAR1", "X_PAR2"):
        return 2.0
    sex = {"XX": "Female", "XY": "Male"}.get(sex, sex)
    if label == "X_NONPAR":
        return {"Female": 2.0, "Male": 1.0}.get(sex, np.nan)
    if label == "Y_NONPAR":
        return {"Female": 0.0, "Male": 1.0}.get(sex, np.nan)
    return np.nan


def expected_copy_number(chrom, start, end, sex, genome_version="hg19"):
    """
    Expected CN for a genomic interval using the requested XX/XY model.

    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Zero-based interval start, included in the interval.
    :type start: int
    :param end: Zero-based interval end, excluded from the interval.
    :type end: int
    :param sex: Sample sex or chromosome-complement label used to select the regional
        baseline.
    :type sex: str
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
        Defaults to ``'hg19'``.
    :type genome_version: str

    :returns: Expected biological copy number for the requested interval and complement.
    :rtype: float
    """
    return region_copy_number(region(chrom, start, end, genome_version), sex)


def copies_of_labels(labels, sex):
    """
    Expected copies of each region label for one sex (see region_copy_number).

    :param labels: Region, sample or category labels aligned with the associated values.
    :type labels: sequence[str]
    :param sex: Sample sex or chromosome-complement label used to select the regional
        baseline.
    :type sex: str

    :returns: Expected copy numbers aligned with the supplied region labels.
    :rtype: numpy.ndarray
    """
    copy_numbers = np.empty(len(labels), dtype=float)
    for label in np.unique(labels):
        copy_numbers[labels == label] = region_copy_number(label, sex)
    return copy_numbers


def expected_copies(df, sex, genome_version=None):
    """
    Vector of biological baselines; zero-CN rows cannot yield depth ratios.

    :param df: BED-like rows containing chr and optionally start/end; genome_version may be
        set in dataframe attributes.
    :type df: pandas.DataFrame
    :param sex: Sample sex or chromosome-complement label used to select the regional
        baseline.
    :type sex: str
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
        Defaults to ``None``.
    :type genome_version: str or None

    :returns: Expected copy numbers aligned with dataframe rows; zero baselines cannot form
        depth ratios.
    :rtype: numpy.ndarray
    """
    return copies_of_labels(regions(df, genome_version), sex)


def diploid_depth_matrix(df, columns, sexes):
    """
    Put each sample on a common two-copy depth scale for panel statistics.

    :param df: BED-like rows containing chr and optionally start/end; genome_version may be
        set in dataframe attributes.
    :type df: pandas.DataFrame
    :param columns: Depth columns to scale, ordered to match the supplied sex labels.
    :type columns: sequence[str]
    :param sexes: Sex labels in the same order as the selected depth columns.
    :type sexes: sequence[str]

    :returns: Copy of the selected depths on a two-copy scale, with unsupported comparisons
        set to NaN.
    :rtype: numpy.ndarray
    """
    matrix = df[columns].to_numpy(dtype=float).copy()
    # The labels depend on the rows only, so they are computed once
    labels = regions(df)
    for j, sex in enumerate(sexes):
        copies = copies_of_labels(labels, sex)
        usable = np.isfinite(copies) & (copies > 0)
        matrix[usable, j] *= 2.0 / copies[usable]
        matrix[~usable, j] = np.nan
    return matrix


def state_copy_number(state, baseline):
    """
    Translate internal HMM state to integer CN, retaining neutral state 2.

    Haploid states represent CN0, CN4, CN1, CN2, CN3. This permutation
    retains all five integer copy numbers and keeps neutral state index 2;
    no fractional-copy germline state is introduced. Diploid states retain
    their existing CN0..CN4 meanings.

    :param state: Internal HMM state index; neutral state is index 2.
    :type state: int
    :param baseline: Expected biological copy number: one for haploid non-PAR or two for
        diploid regions.
    :type baseline: float

    :returns: Biological integer CN represented by the internal state and regional baseline.
    :rtype: float
    """
    if baseline == 1:
        return (0, 4, 1, 2, 3)[int(state)]
    else:
        return float(state)


def region_block(chrom, start, end, genome_version="hg19"):
    """
    Contiguous ploidy block, separating non-PAR intervals across PAR gaps.

    This is stricter than a baseline label: a segment cannot jump over an
    untargeted PAR and merge two different non-PAR blocks into one interval.

    :param chrom: Chromosome name, with or without the chr prefix where supported.
    :type chrom: str
    :param start: Zero-based interval start, included in the interval.
    :type start: int
    :param end: Zero-based interval end, excluded from the interval.
    :type end: int
    :param genome_version: Reference build used to select PAR coordinates: hg19 or hg38.
        Defaults to ``'hg19'``.
    :type genome_version: str

    :returns: Contiguous ploidy-block identifier, distinguishing non-PAR regions separated
        by a PAR.
    :rtype: str
    """
    label = region(chrom, start, end, genome_version)
    if label.endswith("_NONPAR"):
        plain = str(chrom).removeprefix("chr").upper()
        block_terms = []
        for _, right in PAR_REGIONS[genome_version][plain]:
            block_terms.append(int(start) >= right)
        block = sum(block_terms)
        return f"{label}_{block}"
    return label
