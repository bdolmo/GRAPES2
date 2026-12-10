#!/usr/bin/env python3
"""
Train the single-exon random forest (ml_models/single_exon_rf.pkl) from a
CNV injection benchmark (benchmarks/cnv/cnv_benchmark.py).

Training rows are the single-exon candidates that passed the target-level test
and do not overlap a multi-exon call, taken from GRAPES2's
*.GRAPES2.single_exon_candidates.tsv of the injected cohort:
  true          overlaps an injected event of the same type (+-1 kb)
  false         overlaps no injected event and was not a candidate in the
                baseline (un-injected) run of the same sample
  pre_existing  also a candidate in the baseline run: a real CNV or a
                recurring artefact; excluded from training, counted as burden

Evaluation holds out whole samples (GroupKFold). The decision threshold is
chosen so that held-out false + pre-existing candidates kept match the current
pipeline's (candidates that reach the VCF), and the report shows how many true
candidates each keeps at that burden.

Usage:
  python3 benchmarks/cnv/train_single_exon_rf.py --bench EXPERIMENT [--method gc] [--write]
"""
import argparse
import datetime
import glob
import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

import sys
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from modules.single_exon_model import FEATURES, MODEL_PATH, trace_features as features  # noqa: E402

PASSED_TARGET_TEST = {"per_base", "single_exon_rf", "accepted", "quality", "reported", "vcf", "vcf_dropped", "not_scored"}


def load_traces(folder):
    """
    Combine per-sample single-exon candidate traces from a benchmark method.

    :param folder: Directory containing the operation's inputs or outputs.
    :type folder: str or pathlib.Path

    :returns: Combine per-sample single-exon candidate traces from a benchmark method.
    :rtype: pandas.DataFrame
    :raises SystemExit: no candidate traces under ``folder``.
    """
    rows = []
    for path in glob.glob(str(folder / "*" / "*.GRAPES2.single_exon_candidates.tsv")):
        table = pd.read_csv(path, sep="\t", na_values=["."], dtype={"chr": str})
        table["sample"] = Path(path).parent.name
        rows.append(table)
    if not rows:
        raise SystemExit(f"no candidate traces under {folder}")
    return pd.concat(rows, ignore_index=True)


def experiment_dataset(bench):
    """
    The dataset folder of the experiment BENCH (from its experiment.json).

    :param bench: Benchmark dataset, experiment or output directory, as named.
    :type bench: str or pathlib.Path

    :returns: The dataset folder of the experiment BENCH (from its experiment.json).
    :rtype: pathlib.Path
    """
    record = json.loads((bench / "experiment.json").read_text())
    return Path(record["dataset"])


def original_bams_method(bench, method):
    """
    The method whose calls on the original BAMs stand for METHOD (methods.tsv).

    :param bench: Benchmark dataset, experiment or output directory, as named.
    :type bench: str or pathlib.Path
    :param method: Benchmark caller or normalization method identifier.
    :type method: str

    :returns: The method whose calls on the original BAMs stand for METHOD (methods.tsv).
    :rtype: str
    """
    methods = pd.read_csv(bench / "methods.tsv", sep="\t", dtype=str)
    row = methods[methods["method"] == method]
    if len(row) == 0:
        return method
    return row["calls_on_original_bams"].iloc[0]


def labelled(bench, method):
    """
    Assign truth, false-call and pre-existing labels to benchmark candidates.

    :param bench: Benchmark dataset, experiment or output directory, as named.
    :type bench: str or pathlib.Path
    :param method: Benchmark caller or normalization method identifier.
    :type method: str

    :returns: Assign truth, false-call and pre-existing labels to benchmark candidates.
    :rtype: pandas.DataFrame
    """
    dataset = experiment_dataset(bench)
    truth = pd.read_csv(dataset / "truth.tsv", sep="\t", dtype={"chr": str})
    cand = load_traces(dataset / "simulated" / "calls" / method)
    cand = cand[cand["stage"].isin(PASSED_TARGET_TEST)].reset_index(drop=True)
    base = load_traces(dataset / "raw" / "calls" / original_bams_method(bench, method))
    base = base[base["stage"].isin(PASSED_TARGET_TEST)]
    base_keys = set(zip(base["sample"], base["chr"], base["start"], base["end"]))
    by_sample = {}
    for s, g in truth.groupby("sample"):
        by_sample[s] = g
    labels = []
    for r in cand.itertuples():
        ev = by_sample.get(r.sample)
        if ev is not None:
            hit = ev[(ev.chr == r.chr) & (ev.start < r.end + 1000) & (ev.end > r.start - 1000)]
        else:
            hit = []
        if len(hit):
            labels.append("true" if (hit.svtype == r.svtype).any() else "wrong_type")
        elif (r.sample, r.chr, r.start, r.end) in base_keys:
            labels.append("pre_existing")
        else:
            labels.append("false")
    cand["label"] = labels
    cand["current_keeps"] = cand["stage"].isin({"vcf", "reported"})
    cand["current_pass"] = cand["stage"].eq("vcf") & cand["filter"].fillna("").eq("PASS")
    return cand[cand["label"] != "wrong_type"].reset_index(drop=True)


def new_model(seed=0):
    """
    Construct a reproducible random-forest classifier for single-exon candidates.

    :param seed: Random seed making sampling or model fitting reproducible. Defaults to
        ``0``.
    :type seed: int

    :returns: Construct a reproducible random-forest classifier for single-exon candidates.
    :rtype: sklearn.ensemble.RandomForestClassifier
    """
    return RandomForestClassifier(n_estimators=500, min_samples_leaf=5, max_features="sqrt",
                                  class_weight="balanced", random_state=seed, n_jobs=-1)


def kept(df, mask):
    """
    Summarize truth, false and pre-existing candidates retained by a mask.

    :param df: Input table; row and column requirements are described above.
    :type df: pandas.DataFrame
    :param mask: Boolean row selector aligned with the input table.
    :type mask: array-like[bool]

    :returns: Summarize truth, false and pre-existing candidates retained by a mask.
    :rtype: dict
    """
    result = {}
    for k in ["true", "false", "pre_existing"]:
        result[k] = int((mask & (df["label"] == k)).sum())
    return result


def main():
    """
    Train and evaluate the single-exon classifier from benchmark candidate traces.

    :returns: None.
    :rtype: None
    """
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--method", default="gc")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--write", action="store_true", help=f"save the model to {MODEL_PATH}")
    args = ap.parse_args()

    df = labelled(args.bench, args.method)
    X, train = features(df), df["label"].isin(["true", "false"])
    y = (df["label"] == "true").astype(int).to_numpy()
    print("candidates:", df["label"].value_counts().to_dict())

    # held-out scores for every candidate (pre-existing scored by the fold model too)
    score = np.zeros(len(df))
    for tr, te in GroupKFold(args.folds).split(X, y, df["sample"]):
        fit = tr[train.to_numpy()[tr]]
        model = new_model().fit(X.iloc[fit], y[fit])
        score[te] = model.predict_proba(X.iloc[te])[:, 1]
    df["score"] = score
    auc = roc_auc_score(y[train], score[train])
    print(f"held-out AUC (true vs false): {auc:.3f}")

    current = kept(df, df["current_keeps"])
    burden = current["false"] + current["pre_existing"]
    order = np.sort(score[df["label"].ne("true")])[::-1]
    if 0 < burden <= len(order):
        threshold = float(order[burden - 1])
    else:
        threshold = 0.5
    model_keeps = kept(df, df["score"] >= threshold)
    print(f"current pipeline (reaches VCF): {current}")
    print(f"current pipeline (PASS):        {kept(df, df['current_pass'])}")
    print(f"model, same burden (thr {threshold:.3f}): {model_keeps}")
    for thr in [0.3, 0.5, 0.7]:
        print(f"model thr {thr}: {kept(df, df['score'] >= thr)}")
    for svtype in ["DEL", "DUP"]:
        sub = df[df["svtype"] == svtype]
        print(f"  {svtype}: current {kept(sub, sub['current_keeps'])}  model {kept(sub, sub['score'] >= threshold)}")

    final = new_model().fit(X[train], y[train.to_numpy()])
    importance = sorted(zip(FEATURES, final.feature_importances_), key=lambda x: -x[1])
    parts = []
    for f, v in importance:
        parts.append(f"{f} {v:.3f}")
    print("importance:", ", ".join(parts))
    if args.write:
        bundle = {
            "model": final, "features": FEATURES, "threshold": threshold,
            "trained": datetime.date.today().isoformat(), "bench": str(args.bench),
            "method": args.method, "n_train": int(train.sum()), "n_true": int(y[train].sum()),
            "heldout_auc": round(auc, 4), "heldout_current": current, "heldout_model": model_keeps,
        }
        MODEL_PATH.parent.mkdir(exist_ok=True)
        with open(MODEL_PATH, "wb") as handle:
            pickle.dump(bundle, handle)
        print(f"written {MODEL_PATH}")
    df.to_csv(args.bench / "single_exon_rf_heldout.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
