from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp, gammaln

from modules.pca_denoise import load_pca_depth
from modules.ploidy import expected_copies, state_copy_number
from modules.ratio import WINDOW_PREFIX, sample_reference_matrix, sample_reference_sex

# Default transition weights between the five HMM states (rows: from,
# columns: to). In diploid regions the states are CN0..CN4; in haploid
# regions they are CN0, CN4, CN1, CN2, CN3 (ploidy.state_copy_number).
# The neutral state 2 is sticky and every other state returns to it. States
# 3 and 4 can also step into each other: CN3 <-> CN4 in diploid regions and
# CN2 <-> CN3 in haploid ones, so a graded gain does not have to pass
# through the neutral state. States 0 and 1 cannot, because in haploid
# regions they are CN0 and CN4. Each row is scaled to sum to 1
# (normalized_rows), which keeps the odds between transitions of a row.
# Gain and loss states stay with 0.95 (an expected event length of 20
# targets). Up to 1.2.1 they stayed with 0.5 (2 targets), and a single target
# leaning towards the neutral state split long CNVs into pieces; on 20
# exomes 0.95 kept them whole and lost almost no call confirmed in a second
# GIAB replicate (0.99 lost more).
TRANSITION_WEIGHTS = np.array([
    [0.95, 0.0, 0.05, 0.0, 0.0],
    [0.0, 0.95, 0.05, 0.0, 0.0],
    [0.025, 0.025, 0.99, 0.025, 0.025],
    [0.0, 0.0, 0.045, 0.95, 0.005],
    [0.0, 0.0, 0.045, 0.005, 0.95],
])
# State probabilities at the first target, scaled to sum to 1
START_WEIGHTS = np.array([0.025, 0.025, 0.99, 0.025, 0.025])

# Experimental multiscale HMM (--segmentation multiscale): every copy-number
# state except the neutral one is split into sub-states with the same
# emissions but different persistence (probability of staying in the state at
# the next target). The expected length of a state with persistence p is
# 1 / (1 - p) targets: 2 (focal), 20 (regional) and 500 (broad). These values
# are illustrative and have not been benchmarked.
NEUTRAL_STATE = 2
MULTISCALE_PERSISTENCE = (0.5, 0.95, 0.998)

# Transition presets compared by --hmm_transitions (experimental). Both are
# proper probability matrices (every row sums to 1); the matrix used before
# 2026-12-08, whose neutral row summed to 1.09, was removed.
#   standard      the default: TRANSITION_WEIGHTS with each row scaled to sum
#                 to 1 (the neutral state stays with 0.908 and leaves with
#                 0.023 per state)
#   conservative  TRANSITION_WEIGHTS, but the neutral state stays with 0.99
#                 and leaves with 0.0025 per state
TRANSITION_PRESETS = ("standard", "conservative")
DEFAULT_TRANSITION_PRESET = "standard"
CONSERVATIVE_NEUTRAL_ROW = np.array([0.0025, 0.0025, 0.99, 0.0025, 0.0025])

# --hmm_cnv_persistence (experimental): probability that a gain or loss state
# stays at the next target, instead of the 0.95 of TRANSITION_WEIGHTS. The
# expected event length is 1 / (1 - p) targets. None keeps TRANSITION_WEIGHTS.
DEFAULT_CNV_PERSISTENCE = None

# --hmm_outlier_weight (experimental): weight w of an outlier component mixed
# into every state's emission. One discordant target then costs a state at
# most log(1 / w) nats against the best state (4.6 for w = 0.01). 0 is off.
DEFAULT_OUTLIER_WEIGHT = 0.0


def normalized_rows(weights):
    """
    Weights scaled so that each row (or a single vector) sums to 1.

    :param weights: Non-negative weights aligned with the values.
    :type weights: array-like

    :returns: Weights scaled so that each row (or a single vector) sums to 1.
    :rtype: float
    """
    weights = np.asarray(weights, dtype=float)
    if weights.ndim == 1:
        return weights / weights.sum()
    return weights / weights.sum(axis=1, keepdims=True)


########################################################################
# Utility functions
########################################################################

def reference_median_std(reference_matrix):
    """
    Median and standard deviation of the finite reference depths of every
    target (one row per target, one column per reference sample), rounded
    to 6 decimals. Rows without finite values get nan.

    Same values as np.median / np.std on each row's finite values, computed
    for all rows at once.

    :param reference_matrix: Reference depth or log2 background matrix aligned with the
        targets.
    :type reference_matrix: numpy.ndarray

    :returns: Median and standard deviation of the finite reference depths of every target
        (one row per target, one column per reference sample), rounded to 6 decimals. Rows
        without finite values get nan.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    """
    depths = np.array(reference_matrix, dtype=float, ndmin=2)
    n_rows = depths.shape[0]
    median = np.full(n_rows, np.nan)
    std = np.full(n_rows, np.nan)
    if depths.shape[1] == 0:
        return median, std

    depths[~np.isfinite(depths)] = np.nan
    n_finite = np.sum(np.isfinite(depths), axis=1)
    has_values = n_finite > 0

    # Sorting puts nan last, so the finite values of a row come first
    sorted_depths = np.sort(depths, axis=1)
    rows = np.arange(n_rows)
    low = np.maximum((n_finite - 1) // 2, 0)
    high = np.maximum(n_finite // 2, 0)
    middle_sum = sorted_depths[rows, low] + sorted_depths[rows, high]
    median[has_values] = middle_sum[has_values] / 2.0

    with np.errstate(invalid="ignore", divide="ignore"):
        row_std = np.nanstd(depths[has_values], axis=1)
    std[has_values] = row_std

    median = np.round(median, 6)
    std = np.round(std, 6)
    return median, std


def calculate_positional_mean_variance(sample_list, analysis_dict):
    """
    Calculate positional means and variances using normalized depth data.
    This function reads a BED‐like file (tab–separated) that contains
    normalized depth information per target/region.

    :param sample_list: Samples participating in the analysis, in input order.
    :type sample_list: list[Sample]
    :param analysis_dict: Run configuration, stage paths and cached analysis metadata;
        updated in place by pipeline stages.
    :type analysis_dict: dict

    :returns: Calculate positional means and variances using normalized depth data. This
        function reads a BED‐like file (tab–separated) that contains normalized depth
        information per target/region.
    :rtype: dict[str, list[dict]]
    """
    normalized_bed = analysis_dict["normalized_depth"]
    if analysis_dict.get("offtarget", False):
        normalized_bed = analysis_dict["normalized_all"]

    normalized_df = pd.read_csv(normalized_bed, sep="\t")
    normalized_df.attrs["genome_version"] = analysis_dict.get("genome_version", "hg19")
    baselines = {}
    for sample in sample_list:
        baselines[sample.name] = expected_copies(normalized_df, getattr(sample, "gender", "Undefined"))
    rows = normalized_df.to_dict(orient="records")

    reference_sexes = dict(analysis_dict.get("reference_sexes") or {})
    for sample in sample_list:
        reference_sexes[sample.name] = sample_reference_sex(sample)

    sample_baselines = {}
    sample_background_mean = {}
    sample_background_std = {}
    pca_depths = {}
    for name, path in analysis_dict.get("pca_depth_files", {}).items():
        values = load_pca_depth(path, normalized_df)[["normalized_depth", "bg_mean", "bg_std"]].to_numpy(dtype=float)
        values[:, 1:] = np.round(values[:, 1:], 6)
        pca_depths[name] = values
    for sample in sample_list:
        baseline_samples = []
        for control in sample.references:
            baseline_samples.append(f"{control[0]}_normalized_final")
        sample_baselines[sample.name] = baseline_samples
        # Sex-matched reference depth (chrX/chrY rescaled to the sample's sex)
        if sample.name not in pca_depths:
            reference_matrix = sample_reference_matrix(
                normalized_df, sample, reference_sexes
            )
            background_mean, background_std = reference_median_std(reference_matrix)
            sample_background_mean[sample.name] = background_mean
            sample_background_std[sample.name] = background_std

    observations_dict = defaultdict(list)
    for row_idx, row in enumerate(rows):
        chromosome = row["chr"]
        exon = row["exon"]
        coord = f"{row['chr']}:{row['start']}-{row['end']}_{exon}"
        is_offtarget = str(exon).startswith(WINDOW_PREFIX)

        region_dict = {}
        for sample_name, baseline_cols in sample_baselines.items():
            sample_depth_tag = f"{sample_name}_normalized_final"
            sample_depth = row[sample_depth_tag]
            if sample_name in pca_depths:
                sample_depth, background_mean, background_std = pca_depths[sample_name][row_idx]
            else:
                background_mean = sample_background_mean[sample_name][row_idx]
                background_std = sample_background_std[sample_name][row_idx]

            # No comparison baseline (e.g. chrY in a female): no background mean
            bg_mean = np.nan
            if baselines[sample_name][row_idx] > 0:
                bg_mean = background_mean
            region_dict[sample_name] = {
                "expected_cn": baselines[sample_name][row_idx],
                "bg_mean": bg_mean,
                "bg_std": background_std,
                "normalized_depth": sample_depth,
                "coordinate": coord,
                "is_offtarget": is_offtarget,
            }

        observations_dict[chromosome].append(region_dict)
    return observations_dict

def convert_params(mu, alpha):
    """
    Convert negative-binomial mean and dispersion to count-distribution parameters.

    For variance ``mu + alpha * mu**2``, the parameters are
    ``r = 1 / alpha`` and ``p = 1 / (1 + alpha * mu)``.

    :param mu: Expected mean of the distribution.
    :type mu: float or numpy.ndarray
    :param alpha: Negative-binomial overdispersion in variance = mean + alpha * mean
        squared.
    :type alpha: float or numpy.ndarray

    :returns: Convert negative-binomial mean and dispersion to count-distribution
        parameters.
    :rtype: tuple[float, float]
    """
    r = 1.0 / alpha
    p = 1.0 / (1.0 + alpha * mu)
    return r, p

##########################################
# Helper function: update_state_dispersion
##########################################


def region_arrays(obs_dict, sample, chromosome):
    """
    Values of one sample on one chromosome as NumPy arrays (one entry per
    target, in genomic order): normalized depth, background mean and
    standard deviation, and expected copies.

    :param obs_dict: Chromosome-indexed target observations containing sample depth,
        reference statistics and expected CN.
    :type obs_dict: dict
    :param sample: Sample identifier used to select records or matrix entries.
    :type sample: str
    :param chromosome: Chromosome name, with or without the chr prefix where supported.
    :type chromosome: str

    :returns: Values of one sample on one chromosome as NumPy arrays (one entry per target,
        in genomic order): normalized depth, background mean and standard deviation, and
        expected copies.
    :rtype: dict
    """
    depth = []
    bg_mean = []
    bg_std = []
    expected_cn = []
    for region in obs_dict[chromosome]:
        values = region[sample]
        depth.append(values["normalized_depth"])
        bg_mean.append(values["bg_mean"])
        bg_std.append(values["bg_std"])
        expected_cn.append(values.get("expected_cn", 2.0))

    arrays = {
        "depth": np.asarray(depth, dtype=float),
        "bg_mean": np.asarray(bg_mean, dtype=float),
        "bg_std": np.asarray(bg_std, dtype=float),
        "expected_cn": np.asarray(expected_cn, dtype=float),
    }
    return arrays


def negative_binomial_log_likelihood(x, mu, alpha, epsilon):
    """
    log P(x | mu, alpha) of a negative binomial with variance mu + alpha * mu^2,
    using r = 1/alpha and p = 1 / (1 + alpha * mu). Works on arrays.

    :param x: Observed values used by the numerical calculation.
    :type x: array-like
    :param mu: Expected mean of the distribution.
    :type mu: float or numpy.ndarray
    :param alpha: Negative-binomial overdispersion in variance = mean + alpha * mean
        squared.
    :type alpha: float or numpy.ndarray
    :param epsilon: Small positive value guarding invalid or zero distribution parameters.
    :type epsilon: float

    :returns: Log P(x | mu, alpha) of a negative binomial with variance mu + alpha * mu^2,
        using r = 1/alpha and p = 1 / (1 + alpha * mu). Works on arrays.
    :rtype: numpy.ndarray
    """
    r, p = convert_params(mu, alpha)
    log_likelihood = (gammaln(x + r) - gammaln(r) - gammaln(x + 1) +
                      r * np.log(p + epsilon) + x * np.log(1 - p + epsilon))
    return log_likelihood


def log_sum_exp_axis(matrix, axis):
    """
    log(sum(exp(matrix))) along one axis, without underflow.

    Same steps as scipy.special.logsumexp (SciPy >= 1.15), so results are
    identical to calling it on each row/column: the largest terms are taken
    out of the sum and the rest is added with log1p.

    :param matrix: Two-dimensional numeric matrix, with targets in rows and samples in
        columns.
    :type matrix: numpy.ndarray
    :param axis: Array axis along which to reduce values.
    :type axis: int

    :returns: Log(sum(exp(matrix))) along one axis, without underflow.
    :rtype: numpy.ndarray
    """
    largest = np.max(matrix, axis=axis, keepdims=True)
    is_largest = matrix == largest
    n_largest = np.sum(is_largest, axis=axis, keepdims=True).astype(float)
    others = np.where(is_largest, -np.inf, matrix)

    shift = np.where(np.isfinite(largest), largest, 0.0)
    total = np.sum(np.exp(others - shift), axis=axis, keepdims=True)
    nonzero = total != 0
    total[nonzero] = total[nonzero] / np.broadcast_to(n_largest, total.shape)[nonzero]

    result = np.log1p(total) + np.log(n_largest) + largest
    return np.squeeze(result, axis=axis)


def estimate_global_dispersion_MLE(obs_dict, sample, chr, scale_factor=100, epsilon=1e-8):
    """
    Fit one negative-binomial dispersion to all usable targets of a chromosome.

    Normalized case depth and reference means are multiplied by ``scale_factor``.
    Targets without a usable reference mean are excluded, and invalid case depths
    are floored at ``epsilon``. The fitted dispersion minimizes the total negative
    log-likelihood with variance ``mu + alpha * mu**2``.

    :param obs_dict: Chromosome-indexed target observations containing sample depth,
        reference statistics and expected CN.
    :type obs_dict: dict
    :param sample: Sample identifier used to select records or matrix entries.
    :type sample: str
    :param chr: Chromosome whose ordered target observations are used by the HMM.
    :type chr: str
    :param scale_factor: Factor converting normalized depth to count-like observations.
        Defaults to ``100``.
    :type scale_factor: float
    :param epsilon: Small positive value guarding invalid or zero distribution parameters.
        Defaults to ``1e-08``.
    :type epsilon: float

    :returns: Fit one negative-binomial dispersion to all usable targets of a chromosome.
    :rtype: float
    """
    values = region_arrays(obs_dict, sample, chr)

    x = values["depth"] * scale_factor
    mu = values["bg_mean"] * scale_factor
    with np.errstate(invalid="ignore"):
        bad_depth = ~np.isfinite(x) | (x < 0)
        has_signal = np.isfinite(mu) & (mu >= epsilon)
    x[bad_depth] = epsilon

    # Regions with essentially no signal are skipped
    x = x[has_signal]
    mu = mu[has_signal]

    def total_neg_log_likelihood(alpha):
        """
        Negative log-likelihood of every target for one dispersion value.

        :param alpha: Negative-binomial overdispersion in variance = mean + alpha * mean
            squared.
        :type alpha: float or numpy.ndarray

        :returns: Negative log-likelihood of every target for one dispersion value.
        :rtype: float
        """
        if len(x) == 0:
            return 0
        if alpha < epsilon:
            return np.inf
        nll = -negative_binomial_log_likelihood(x, mu, alpha, epsilon)
        # cumsum adds in target order, as the original per-target loop did,
        # so the optimizer sees exactly the same values.
        return np.cumsum(nll)[-1]

    res = minimize_scalar(total_neg_log_likelihood, bounds=(epsilon, 1.0), method='bounded')
    if res.success:
        return max(res.x, 0.01)
    else:
        return 0.01


########################################################################
# CustomHMM class (Frequentist Hierarchical Approach)
########################################################################

def persistent_transitions(transitions, persistence):
    """
    Transitions where every gain and loss state stays with ``persistence``.

    When such a state leaves, it goes where it went before (the neutral
    state, or the other gain state for graded gains) in the same proportions.
    The neutral row is not changed, so the cost of starting an event is the
    same; only events, once started, last longer.

    :param transitions: State transition probabilities, with source states in rows; each
        row sums to 1.
    :type transitions: numpy.ndarray
    :param persistence: Probability that a gain or loss state stays at the next target,
        between 0 and 1.
    :type persistence: float

    :returns: A new transition matrix; each row still sums to 1.
    :rtype: numpy.ndarray
    :raises ValueError: ``persistence`` is not between 0 and 1.
    """
    if persistence <= 0:
        raise ValueError(f"HMM CNV persistence must be between 0 and 1, not {persistence}")
    if persistence >= 1:
        raise ValueError(f"HMM CNV persistence must be between 0 and 1, not {persistence}")

    new_transitions = np.array(transitions, dtype=float)
    n_states = len(new_transitions)
    for state in range(n_states):
        if state == NEUTRAL_STATE:
            continue
        leaving_weights = np.array(new_transitions[state], dtype=float)
        leaving_weights[state] = 0.0
        leaving_total = leaving_weights.sum()
        new_row = (1.0 - persistence) * leaving_weights / leaving_total
        new_row[state] = persistence
        new_transitions[state] = new_row
    return new_transitions


def preset_transitions(preset, persistence=DEFAULT_CNV_PERSISTENCE):
    """
    (transitions, start probabilities) of a TRANSITION_PRESETS entry.

    :param preset: Named segmentation mode or transition preset.
    :type preset: str
    :param persistence: Probability that a gain or loss state stays at the next target
        (see persistent_transitions). Defaults to ``None``: the persistence of
        TRANSITION_WEIGHTS.
    :type persistence: float or None

    :returns: (transitions, start probabilities) of a TRANSITION_PRESETS entry.
    :rtype: tuple[numpy.ndarray, numpy.ndarray]
    :raises ValueError: Unknown HMM transition preset: ``preset``.
    """
    if preset == "standard":
        transitions = normalized_rows(TRANSITION_WEIGHTS)
    elif preset == "conservative":
        transitions = normalized_rows(TRANSITION_WEIGHTS)
        transitions[NEUTRAL_STATE] = CONSERVATIVE_NEUTRAL_ROW
    else:
        raise ValueError(f"Unknown HMM transition preset: {preset}")

    if persistence is not None:
        transitions = persistent_transitions(transitions, persistence)
    start_prob = normalized_rows(START_WEIGHTS)
    return transitions, start_prob


def outlier_robust_emissions(emissions, outlier_weight):
    """
    Emissions with an outlier component mixed into every state.

    Each state keeps its own likelihood with weight 1 - w and gets, with
    weight w, the likelihood of the best state at that target. A target that
    fits another state much better (an outlier inside a CNV) then costs at
    most log(1 / w) nats, so it cannot split the event on its own. The best
    state of every target keeps its likelihood. States that are impossible
    at a target (-inf, e.g. CN states of an absent chromosome) stay impossible.

    :param emissions: Emission log-likelihoods, one row per target and one column per
        state.
    :type emissions: numpy.ndarray
    :param outlier_weight: Weight w of the outlier component, between 0 and 1; 0 returns
        the emissions unchanged.
    :type outlier_weight: float

    :returns: Emission log-likelihoods with the same shape.
    :rtype: numpy.ndarray
    :raises ValueError: ``outlier_weight`` is not between 0 and 1.
    """
    emissions = np.asarray(emissions, dtype=float)
    if outlier_weight == 0:
        return emissions
    if outlier_weight < 0:
        raise ValueError(f"HMM outlier weight must be between 0 and 1, not {outlier_weight}")
    if outlier_weight >= 1:
        raise ValueError(f"HMM outlier weight must be between 0 and 1, not {outlier_weight}")

    best = np.max(emissions, axis=1, keepdims=True)
    own_part = np.log(1.0 - outlier_weight) + emissions
    outlier_part = np.log(outlier_weight) + best
    robust = np.logaddexp(own_part, outlier_part)

    impossible = ~np.isfinite(emissions)
    robust[impossible] = emissions[impossible]
    return robust


class CustomHMM:
    """Hidden Markov Model with Negative Binomial emission probabilities.

    This version scales float normalized depths into count-like data and
    can learn a (global or state-specific) dispersion parameter via an EM-like procedure.

    The per-target values are read once into NumPy arrays, and the forward,
    backward and Viterbi recursions work on all states of a target at once.
    """
    def __init__(
        self,
        obs_dict,
        sample,
        chr,
        n_components=5,
        transitions=None,
        start_prob=None,
        outlier_weight=DEFAULT_OUTLIER_WEIGHT,
    ):
        """
        Set up the HMM of one sample on one chromosome and compute its emissions.
        Default transitions: TRANSITION_WEIGHTS with each row summing to 1.

        :param obs_dict: Chromosome-indexed target observations containing sample depth,
            reference statistics and expected CN.
        :type obs_dict: dict
        :param sample: Sample identifier used to select records or matrix entries.
        :type sample: str
        :param chr: Chromosome whose ordered target observations are used by the HMM.
        :type chr: str
        :param n_components: Number of HMM states or PCA components, according to the model
            described above. Defaults to ``5``.
        :type n_components: int
        :param transitions: State transition probabilities, with source states in rows. Defaults
            to ``None``.
        :type transitions: numpy.ndarray or None
        :param start_prob: Initial-state probabilities in state-index order. Defaults to
            ``None``.
        :type start_prob: numpy.ndarray or None
        :param outlier_weight: Weight of the outlier component used when decoding (see
            outlier_robust_emissions). Defaults to ``DEFAULT_OUTLIER_WEIGHT`` (off).
        :type outlier_weight: float

        :returns: None.
        :rtype: None
        """
        self.obs_dict = obs_dict
        self.outlier_weight = outlier_weight
        self.sample = sample
        self.chr = chr
        self.n_components = n_components
        if transitions is None:
            self.transitions = normalized_rows(TRANSITION_WEIGHTS)
        else:
            self.transitions = transitions
        if start_prob is None:
            self.start_prob = normalized_rows(START_WEIGHTS)
        else:
            self.start_prob = start_prob
        self.scale_factor = 100
        self.values = region_arrays(obs_dict, sample, chr)
        self.emissions = self.compute_log_likelihood()
        self.state_dispersion = None

    @property
    def observations(self):
        """
        Normalized depth of every target, in genomic order.

        :returns: Normalized depth of every target, in genomic order.
        :rtype: numpy.ndarray
        """
        return self.values["depth"]

    def state_copies(self, state):
        """
        Copy number of ``state`` at every target (depends on its expected copies).

        :param state: Internal HMM state index; neutral state is index 2.
        :type state: int

        :returns: Copy number of ``state`` at every target (depends on its expected copies).
        :rtype: numpy.ndarray
        """
        baseline = self.values["expected_cn"]
        copies = np.full(len(baseline), np.nan)
        # Only a few distinct expected copy numbers exist (0, 1, 2)
        for value in np.unique(baseline):
            copies[baseline == value] = state_copy_number(state, value)
        return copies

    def compute_log_likelihood(self, state_dispersion=None):
        """
        Emission log-likelihoods, one row per target and one column per state.

        Targets without a usable reference mean get 0 for every state
        (uninformative). Without ``state_dispersion`` each target uses a
        method-of-moments dispersion from its reference spread.

        :param state_dispersion: Optional negative-binomial dispersion for each state. Defaults
            to ``None``.
        :type state_dispersion: numpy.ndarray or None

        :returns: Emission log-likelihoods, one row per target and one column per state.
        :rtype: numpy.ndarray
        """
        epsilon = 1e-8
        sf = self.scale_factor
        n_targets = len(self.values["depth"])

        has_reference = np.isfinite(self.values["bg_mean"])

        sample_depth = self.values["depth"] * sf
        bg_depth = self.values["bg_mean"] * sf
        bg_std = self.values["bg_std"] * sf
        with np.errstate(invalid="ignore"):
            sample_depth[~np.isfinite(sample_depth) | (sample_depth < 0)] = epsilon
            bg_depth[~np.isfinite(bg_depth) | (bg_depth < epsilon)] = epsilon
            bg_std[~np.isfinite(bg_std) | (bg_std < epsilon)] = epsilon

        baseline = self.values["expected_cn"]
        emissions = np.zeros((n_targets, self.n_components))
        for state in range(self.n_components):
            copies = self.state_copies(state)

            if state == 0:
                effective_ratio = np.full(n_targets, 0.01)
            else:
                with np.errstate(divide="ignore", invalid="ignore"):
                    effective_ratio = copies / baseline

            mu_state = bg_depth * effective_ratio
            with np.errstate(invalid="ignore"):
                mu_state[mu_state < epsilon] = epsilon

            if state_dispersion is not None:
                alpha_used = np.full(n_targets, state_dispersion[state])
            else:
                alpha_used = (bg_std**2 - bg_depth) / (bg_depth**2)
                alpha_used = np.maximum(alpha_used, 0.001)
                alpha_used[bg_depth <= epsilon] = 0.01

            with np.errstate(divide="ignore", invalid="ignore"):
                logp = negative_binomial_log_likelihood(sample_depth, mu_state, alpha_used, epsilon)
            logp = np.round(logp, 6)
            logp[~np.isfinite(copies)] = -np.inf
            emissions[:, state] = logp

        # No usable reference (e.g. off-target window without in-run
        # references): uninformative, equal likelihood for all states.
        emissions[~has_reference] = 0.0
        return emissions

    def decoding_emissions(self):
        """
        Emissions used for decoding: those of compute_log_likelihood, with the
        outlier component when ``outlier_weight`` is set. The emissions written
        to the segment map file stay without it.

        :returns: Emission log-likelihoods, one row per target and one column per state.
        :rtype: numpy.ndarray
        """
        emissions = outlier_robust_emissions(self.emissions, self.outlier_weight)
        return emissions

    def decoding_arrays(self):
        """
        Emissions (targets x states), transitions and start probabilities used
        by forward, backward and Viterbi. MultiscaleHMM returns them for its
        expanded states.

        :returns: Emissions (targets x states), transitions and start probabilities used by
            forward, backward and Viterbi. MultiscaleHMM returns them for its expanded states.
        :rtype: tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
        """
        emissions = self.decoding_emissions()
        transitions = np.asarray(self.transitions, dtype=float)
        start_prob = np.asarray(self.start_prob, dtype=float)
        return emissions, transitions, start_prob

    def forward(self):
        """
        Forward log-probabilities (targets x states).

        :returns: Forward log-probabilities (targets x states).
        :rtype: numpy.ndarray
        """
        emissions, transitions, start_prob = self.decoding_arrays()
        n_targets = len(emissions)
        n_states = emissions.shape[1]
        epsilon = 1e-8
        log_transitions = np.log(transitions + epsilon)

        alpha = np.zeros((n_targets, n_states))
        alpha[0, :] = np.log(start_prob + epsilon) + emissions[0]
        for t in range(1, n_targets):
            # rows: previous state, columns: current state
            scores = alpha[t - 1][:, None] + log_transitions
            alpha[t] = log_sum_exp_axis(scores, axis=0) + emissions[t]
        return alpha

    def backward(self):
        """
        Backward log-probabilities (targets x states).

        :returns: Backward log-probabilities (targets x states).
        :rtype: numpy.ndarray
        """
        emissions, transitions, start_prob = self.decoding_arrays()
        n_targets = len(emissions)
        n_states = emissions.shape[1]
        epsilon = 1e-8
        log_transitions = np.log(transitions + epsilon)

        beta = np.zeros((n_targets, n_states))
        for t in range(n_targets - 2, -1, -1):
            # rows: current state, columns: next state
            scores = beta[t + 1][None, :] + log_transitions + emissions[t + 1][None, :]
            beta[t] = log_sum_exp_axis(scores, axis=1)
        return beta

    def posterior_decoding(self):
        """
        Posterior probability of every state at every target (forward-backward).

        :returns: Posterior probability of every state at every target (forward-backward).
        :rtype: numpy.ndarray
        """
        alpha = self.forward()
        beta = self.backward()
        log_post = alpha + beta - logsumexp(alpha + beta, axis=1, keepdims=True)
        return np.exp(log_post)

    def decode(self):
        """
        Viterbi decoding algorithm to infer the most probable state path.

        :returns: Viterbi decoding algorithm to infer the most probable state path.
        :rtype: tuple[list[str], numpy.ndarray]
        """
        emissions, transitions, start_prob = self.decoding_arrays()
        n_targets = len(emissions)
        n_states = emissions.shape[1]
        epsilon = 1e-16
        log_transitions = np.log(transitions + epsilon)

        omega = np.zeros((n_targets, n_states))
        omega[0, :] = np.log(start_prob + epsilon) + emissions[0, :]

        prev = np.zeros((n_targets - 1, n_states))
        transition_scores = np.zeros((n_targets, n_states))
        for t in range(1, n_targets):
            # rows: previous state, columns: current state
            probability = omega[t - 1][:, None] + log_transitions + emissions[t][None, :]
            best = np.max(probability, axis=0)
            reachable = np.isfinite(best)

            # Unreachable states have no valid predecessor: score 0, and
            # no subtraction of -inf from -inf during normalization.
            shift = np.where(reachable, best, 0.0)
            with np.errstate(invalid="ignore"):
                probs = np.exp(probability - shift[None, :])
                probs = probs / np.sum(probs, axis=0)[None, :]
            scores = np.max(probs, axis=0)

            transition_scores[t] = np.where(reachable, scores, 0.0)
            prev[t - 1] = np.where(reachable, np.argmax(probability, axis=0), 0)
            omega[t] = np.where(reachable, best, -np.inf)

        X = np.zeros(n_targets, dtype=int)
        X[n_targets - 1] = np.argmax(omega[n_targets - 1, :])
        for t in range(n_targets - 2, -1, -1):
            X[t] = int(prev[t, X[t + 1]])
        result = []
        for x in X:
            result.append(str(x))
        # These are local predecessor-transition scores, not posterior
        # probabilities or Phred values. Callers requiring confidence should use
        # posterior_decoding() for the assigned state.
        return result, transition_scores

    def fit_dispersion(self):
        """
        Fit one dispersion for all states by maximum likelihood, recompute the emissions
        with it and return it.

        :returns: The dispersion.
        :rtype: float
        """
        new_disp = estimate_global_dispersion_MLE(self.obs_dict, self.sample, self.chr, scale_factor=100, epsilon=1e-8)
        global_disp_array = np.ones(self.n_components) * new_disp
        self.emissions = self.compute_log_likelihood(state_dispersion=global_disp_array)
        self.state_dispersion = global_disp_array

        return new_disp


def substate_index(substate_base, substate_scale, base, scale):
    """
    Index of the sub-state of ``base`` at ``scale`` (the neutral state has one).

    :param substate_base: Base-state or scale index of each expanded HMM state.
    :type substate_base: numpy.ndarray
    :param substate_scale: Base-state or scale index of each expanded HMM state.
    :type substate_scale: numpy.ndarray
    :param base: Base HMM state represented by the requested sub-state.
    :type base: int
    :param scale: Persistence-scale index represented by the requested sub-state.
    :type scale: int

    :returns: Index of the sub-state of ``base`` at ``scale`` (the neutral state has one).
    :rtype: int
    :raises ValueError: No sub-state for base state ``base``.
    """
    for index in range(len(substate_base)):
        if substate_base[index] != base:
            continue
        if base == NEUTRAL_STATE or substate_scale[index] == scale:
            return index
    raise ValueError(f"No sub-state for base state {base}")


def multiscale_model(base_transitions, base_start, persistences):
    """
    Expanded state space of the multiscale HMM: (base state of every
    sub-state, transitions, start probabilities).

    The neutral state keeps one state. Every other base state gets one
    sub-state per persistence. A sub-state stays with its persistence; when it
    leaves, it goes where its base state goes in ``base_transitions`` (the
    neutral state, or the other gain state for graded gains), in the same
    proportions and to the sub-state of the same scale. Entering a base state
    from the neutral state is split evenly between its sub-states.

    :param base_transitions: State transition probabilities, with source states in rows.
    :type base_transitions: numpy.ndarray
    :param base_start: Initial-state probabilities in state-index order.
    :type base_start: numpy.ndarray
    :param persistences: Alternative-state self-transition probabilities for the multiscale
        model.
    :type persistences: sequence[float]

    :returns: Expanded state space of the multiscale HMM: (base state of every sub-state,
        transitions, start probabilities).
    :rtype: tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
    """
    base_transitions = np.asarray(base_transitions, dtype=float)
    base_start = np.asarray(base_start, dtype=float)
    n_base = len(base_start)
    n_scales = len(persistences)

    # Sub-states in order: base state, then scale
    substate_base = []
    substate_scale = []
    for base in range(n_base):
        if base == NEUTRAL_STATE:
            substate_base.append(base)
            substate_scale.append(None)
            continue
        for scale in range(n_scales):
            substate_base.append(base)
            substate_scale.append(scale)
    n_states = len(substate_base)

    transitions = np.zeros((n_states, n_states))
    start = np.zeros(n_states)
    for index in range(n_states):
        base = substate_base[index]
        scale = substate_scale[index]
        if base == NEUTRAL_STATE:
            start[index] = base_start[base]
            for target_base in range(n_base):
                if target_base == NEUTRAL_STATE:
                    transitions[index, index] = base_transitions[base, target_base]
                    continue
                for target_scale in range(n_scales):
                    target = substate_index(substate_base, substate_scale, target_base, target_scale)
                    transitions[index, target] = base_transitions[base, target_base] / n_scales
            continue

        start[index] = base_start[base] / n_scales
        persistence = persistences[scale]
        transitions[index, index] = persistence
        # Where the base state goes when it leaves, in the same proportions
        leaving_weights = np.array(base_transitions[base], dtype=float)
        leaving_weights[base] = 0.0
        leaving_total = leaving_weights.sum()
        for target_base in range(n_base):
            if leaving_weights[target_base] == 0:
                continue
            share = leaving_weights[target_base] / leaving_total
            target = substate_index(substate_base, substate_scale, target_base, scale)
            transitions[index, target] += (1.0 - persistence) * share

    return np.array(substate_base), transitions, start


class MultiscaleHMM(CustomHMM):
    """
    Experimental HMM whose copy-number states have focal, regional and broad
    sub-states (see multiscale_model). Emissions, dispersion fitting and the
    recursions are those of CustomHMM; the results are given back per base
    state (posteriors summed over sub-states, Viterbi states mapped to their
    base state), so segmentation and calling read them as usual.
    """

    def __init__(self, obs_dict, sample, chr, transitions=None, start_prob=None,
                 persistences=MULTISCALE_PERSISTENCE, outlier_weight=DEFAULT_OUTLIER_WEIGHT):
        """
        Set up the base HMM, then its expanded sub-states.

        :param obs_dict: Chromosome-indexed target observations containing sample depth,
            reference statistics and expected CN.
        :type obs_dict: dict
        :param sample: Sample identifier used to select records or matrix entries.
        :type sample: str
        :param chr: Chromosome whose ordered target observations are used by the HMM.
        :type chr: str
        :param transitions: State transition probabilities, with source states in rows. Defaults
            to ``None``.
        :type transitions: numpy.ndarray or None
        :param start_prob: Initial-state probabilities in state-index order. Defaults to
            ``None``.
        :type start_prob: numpy.ndarray or None
        :param persistences: Alternative-state self-transition probabilities for the multiscale
            model. Defaults to ``MULTISCALE_PERSISTENCE``.
        :type persistences: sequence[float]
        :param outlier_weight: Weight of the outlier component used when decoding. Defaults to
            ``DEFAULT_OUTLIER_WEIGHT`` (off).
        :type outlier_weight: float

        :returns: None.
        :rtype: None
        """
        super().__init__(obs_dict, sample, chr, transitions=transitions, start_prob=start_prob,
                         outlier_weight=outlier_weight)
        substate_base, transitions, start = multiscale_model(
            self.transitions, self.start_prob, persistences
        )
        self.substate_base = substate_base
        self.expanded_transitions = transitions
        self.expanded_start = start

    def decoding_arrays(self):
        """
        Emissions repeated for every sub-state, and the expanded model.

        :returns: Emissions repeated for every sub-state, and the expanded model.
        :rtype: tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
        """
        emissions = self.decoding_emissions()
        return emissions[:, self.substate_base], self.expanded_transitions, self.expanded_start

    def posterior_decoding(self):
        """
        Posterior of every base state: the sum over its sub-states.

        :returns: Posterior of every base state: the sum over its sub-states.
        :rtype: numpy.ndarray
        """
        expanded = super().posterior_decoding()
        posteriors = np.zeros((len(expanded), self.n_components))
        for index, base in enumerate(self.substate_base):
            posteriors[:, base] += expanded[:, index]
        return posteriors

    def decode(self):
        """
        Viterbi path as base states; scores are the best sub-state's per base state.

        :returns: Viterbi path as base states; scores are the best sub-state's per base state.
        :rtype: tuple[list[str], numpy.ndarray]
        """
        expanded_states, expanded_scores = super().decode()
        states = []
        for state in expanded_states:
            states.append(str(self.substate_base[int(state)]))
        scores = np.zeros((len(expanded_scores), self.n_components))
        for index, base in enumerate(self.substate_base):
            scores[:, base] = np.maximum(scores[:, base], expanded_scores[:, index])
        return states, scores
