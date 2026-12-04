#!/usr/bin/env python3
"""Top-of-list accuracy of each R27 normalization arm: precision@k beside the AUC that H1 tested.

POST HOC. R27 preregistered H1 on AUC, which is computed over every gene, so "better at ranking" is a
claim about whole-genome discrimination. A reader prioritising candidates cares about the top of the
list instead, and the two are different questions: on Gale the methods agree genome-wide (Spearman
0.86-0.90) while sharing only 6 of their top 10. This script answers the top-of-list question from
data R27 already wrote, and its result is exploratory -- it was not preregistered and no arm's label
or default should change on it alone.

precision@k comes from the benchmark itself (ytab.benchmarks.treated_vs_control.score): k is the
number of genes truly affected in that experiment, genes are ranked by |signed significance|, and a
top-k gene counts only if it is affected and its direction is right. Like AUC it ignores calls, so it
measures the ranking, not the calling rule.

Each arm is compared with its family's recommended reference arm, paired by experiment, over the
signal scenarios -- the same pairing and the same 95% bootstrap interval H1 used for AUC.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_METRICS = ROOT / "output/treated_vs_control/benchmark_r27_2026-10-31/metrics.tsv"
# The arm each family is measured against, as the preregistration fixes it.
REFERENCE = {"zscore": "zscore_bgc", "resampling": "resampling_bgc", "gumbel": "gumbel_ttr"}
FAMILY = {"zscore": "z-score", "resampling": "resampling", "gumbel": "Gumbel"}


def family_of(arm: str) -> str | None:
    for name in REFERENCE:
        if arm.startswith(name + "_"):
            return name
    return None


def paired_difference(metrics: pd.DataFrame, arm: str, reference: str, column: str, draws: int, seed: int):
    """Mean of (arm - reference) per experiment, with a percentile bootstrap over experiments."""
    key = ["scenario", "experiment"]
    a = metrics[metrics.arm == arm].set_index(key)[column]
    b = metrics[metrics.arm == reference].set_index(key)[column]
    both = pd.concat([a.rename("arm"), b.rename("ref")], axis=1).dropna()
    if both.empty:
        return None
    d = (both.arm - both.ref).to_numpy(float)
    rng = np.random.default_rng(seed)
    means = np.array([rng.choice(d, size=len(d), replace=True).mean() for _ in range(draws)])
    low, high = np.percentile(means, [2.5, 97.5])
    return dict(experiments=len(d), arm_mean=float(both.arm.mean()), reference_mean=float(both.ref.mean()),
                difference=float(d.mean()), ci_low=float(low), ci_high=float(high))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metrics", type=Path, default=DEFAULT_METRICS)
    ap.add_argument("--draws", type=int, default=10000, help="bootstrap resamples (default 10000)")
    ap.add_argument("--seed", type=int, default=27027)
    ap.add_argument("--output", type=Path, default=ROOT / "output/treated_vs_control/r27_precision_at_k.tsv")
    a = ap.parse_args()

    # "null" is a scenario name, not a missing value.
    metrics = pd.read_csv(a.metrics, sep="\t", low_memory=False, keep_default_na=False,
                          na_values={"auc": [""], "precision_at_k": [""], "precision_at_k_depletion": [""]})
    for column in ("auc", "precision_at_k", "precision_at_k_depletion"):
        metrics[column] = pd.to_numeric(metrics[column], errors="coerce")
    signal = metrics[metrics.scenario != "null"].copy()
    signal["family"] = signal.arm.map(family_of)
    signal = signal[signal.family.notna()]

    rows = []
    for arm in sorted(signal.arm.unique()):
        family = family_of(arm)
        reference = REFERENCE[family]
        if arm == reference:
            continue
        # The Gumbel tests depletion only, so its top-of-list measure is the depletion one.
        column = "precision_at_k_depletion" if family == "gumbel" else "precision_at_k"
        for measure, col in (("precision@k", column), ("auc", "auc")):
            result = paired_difference(signal, arm, reference, col, a.draws, a.seed)
            if result is None:
                continue
            rows.append(dict(family=FAMILY[family], arm=arm, reference=reference, measure=measure, **result))

    table = pd.DataFrame(rows)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(a.output, sep="\t", index=False)
    print(f"arms compared: {table.arm.nunique()}  measures: precision@k and auc  draws: {a.draws}")
    print(f"wrote {a.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
