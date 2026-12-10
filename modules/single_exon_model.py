#!/usr/bin/env python3
"""
Single-exon random forest: features shared by training
(benchmarks/cnv/train_single_exon_rf.py) and calling (modules/call.py).

The model scores single-exon candidates that passed the target-level test,
using target-level, context and per-base evidence. It is applied only when
per-base evidence exists (per-base coverage was produced); otherwise the
standard single-exon path is used.
"""
import pickle
from pathlib import Path

import numpy as np
import pandas as pd

from modules.ploidy import state_copy_number

MODEL_PATH = Path(__file__).resolve().parents[1] / "ml_models" / "single_exon_rf.pkl"
FEATURES = [
    "abs_log2", "abs_z", "target_sd", "n_refs", "target_posterior", "hmm_agrees",
    "hmm_posterior", "recurrence_fraction", "gc", "map", "length", "z_left_dir",
    "z_right_dir", "sample_sd", "is_dup", "abs_perbase_z", "perbase_ref_sd",
    "perbase_informative",
]

def trace_features(t):
    """
    Model features from trace columns (direction-free where possible).

    :param t: Target, candidate or trace row being inspected.
    :type t: pandas.DataFrame

    :returns: Model features from trace columns (direction-free where possible).
    :rtype: pandas.DataFrame
    """
    sign = np.where(t["svtype"] == "DUP", 1.0, -1.0)
    out = pd.DataFrame(index=t.index)
    out["abs_log2"] = t["log2_ratio"].abs()
    out["abs_z"] = t["target_z"].abs()
    out["target_sd"] = t["target_sd"]
    out["n_refs"] = t["n_refs"]
    out["target_posterior"] = t["target_posterior"]
    state = t["hmm_state"]
    if "expected_cn" in t:
        baseline = t["expected_cn"]
    else:
        baseline = pd.Series(2., index=t.index)
    copies_values = []
    for s, b in zip(state, baseline):
        copies_values.append(state_copy_number(s, b))
    copies = np.array(copies_values)
    out["hmm_agrees"] = np.where(t["svtype"] == "DUP", copies > baseline, copies < baseline).astype(float)
    out["hmm_posterior"] = t["hmm_posterior"]
    out["recurrence_fraction"] = t["recurrence_fraction"]
    out["gc"] = t["gc"]
    out["map"] = t["map"]
    out["length"] = t["length"]
    # neighbour z in the call's direction: positive = neighbour shifts the same way
    out["z_left_dir"] = t["z_left"] * sign
    out["z_right_dir"] = t["z_right"] * sign
    out["sample_sd"] = t["sample_sd"]
    out["is_dup"] = (t["svtype"] == "DUP").astype(float)
    out["abs_perbase_z"] = pd.to_numeric(t.get("perbase_z"), errors="coerce").abs()
    out["perbase_ref_sd"] = pd.to_numeric(t.get("perbase_ref_sd"), errors="coerce")
    out["perbase_informative"] = pd.to_numeric(t.get("perbase_informative"), errors="coerce")
    return out[FEATURES].astype(float)



SINGLE_EXON_MODEL_CACHE = {}


def load_single_exon_model(path=MODEL_PATH):
    """
    The model bundle (model, features, threshold, ...) or None if absent.

    :param path: Path to the file read or written by this operation. Defaults to
        ``MODEL_PATH``.
    :type path: str or pathlib.Path

    :returns: The model bundle (model, features, threshold, ...) or None if absent.
    :rtype: dict or None
    """
    key = str(path)
    if key not in SINGLE_EXON_MODEL_CACHE:
        bundle = None
        if Path(path).is_file():
            with open(path, "rb") as handle:
                bundle = pickle.load(handle)
        SINGLE_EXON_MODEL_CACHE[key] = bundle
    return SINGLE_EXON_MODEL_CACHE[key]


def score_records(records, bundle):
    """
    Model scores for trace records (list of dicts).

    :param records: Input records in the order used by the operation.
    :type records: sequence
    :param bundle: Loaded model, feature schema and classification threshold.
    :type bundle: dict

    :returns: Model scores for trace records (list of dicts).
    :rtype: numpy.ndarray
    """
    if not records:
        return np.array([])
    table = pd.DataFrame(records)
    for column in ["perbase_z", "perbase_ref_sd", "perbase_informative"]:
        if column not in table:
            table[column] = np.nan
    X = trace_features(table)[bundle["features"]]
    return bundle["model"].predict_proba(X)[:, 1]
