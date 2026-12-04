#!/usr/bin/env python3
"""Refine the method comparison by requiring an effect size, and by scoring precision as well as recall.

Two things the recovery table alone cannot settle.

Recall saturates. Every z-score normalization recovers all 37 published depleted genes, so recall
cannot separate them; what separates them is how many genes each had to call to get there, which is
precision. Both are reported here, and a method is only better if it finds the same genes with fewer
false ones.

The methods call on different grounds. The z-score calls on a z against a control-control quantile,
while resampling calls on a BH q-value alone, with no requirement that a gene moved by very much.
The publication being compared against required both a z and at least a two-fold change. Since both
methods report log2FC as their effect, the same gate can be applied to each: `call` is kept only when
|log2FC| >= the threshold. That puts the two methods, and the publication, under one rule.

Reports each arm with the gate off and on, so the gate's cost in recall and gain in precision are
both visible rather than assumed.
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from ytab.fitness import agreement as ag  # noqa: E402

_spec = importlib.util.spec_from_file_location("report", ROOT / "scripts/local/ytab_method_comparison_report.py")


def load_report_module():
    """The report defines which datasets, filters and normalizations are in scope; reuse them rather
    than restating them, so this refinement cannot drift from the comparison it refines."""
    module = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(module)
    return module


def evaluate(report, gates: list[float]) -> pd.DataFrame:
    rows = []
    for dataset in report.DATASETS:
        published = report.published(dataset)
        for how in report.FILTERS:
            for method, norms in report.NORMS.items():
                for norm in norms:
                    x = report.result(dataset, how, method, norm)
                    if x is None or x.empty:
                        continue
                    merged = x[x.tested].merge(published, on=["ORF", "background", "condition"],
                                               suffixes=("", "_pub"))
                    if merged.empty:
                        continue
                    conditions = merged.groupby(["background", "condition"]).ngroups
                    for gate in gates:
                        # |log2FC| >= gate, applied to our call only. A gene whose effect is not
                        # finite cannot be shown to have moved, so it fails the gate.
                        passes = merged.effect.abs() >= gate if gate > 0 else pd.Series(True, index=merged.index)
                        passes = passes & np.isfinite(merged.effect) if gate > 0 else passes
                        row = dict(dataset=dataset, filter=how, method=method, normalization=norm,
                                   min_abs_log2fc=gate, conditions=conditions, genes_tested=len(merged))
                        for direction in ("depleted", "enriched"):
                            if direction == "enriched" and method in ag.DEPLETION_ONLY:
                                continue
                            truth = merged.call_pub.eq(direction)
                            hit = merged.call.eq(direction) & passes
                            recovered, called, n_true = int((truth & hit).sum()), int(hit.sum()), int(truth.sum())
                            row |= {
                                f"{direction}_published": n_true,
                                f"{direction}_recovered": recovered,
                                f"{direction}_called": called,
                                f"{direction}_recall": recovered / n_true if n_true else np.nan,
                                f"{direction}_precision": recovered / called if called else np.nan,
                                # Harmonic mean, so neither finding everything by calling everything
                                # nor calling almost nothing scores well on its own.
                                f"{direction}_f1": (2 * recovered / (called + n_true)) if (called + n_true) else np.nan,
                                f"{direction}_called_per_condition": called / max(conditions, 1),
                            }
                        rows.append(row)
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gates", type=float, nargs="+", default=[0.0, 1.0],
                    help="minimum |log2FC| to require of a call; 0 keeps every call (default: 0 1)")
    ap.add_argument("--output", type=Path, default=ROOT / "output/comparison/report/tables/effect_size_refined.tsv")
    a = ap.parse_args()

    report = load_report_module()
    table = evaluate(report, a.gates)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(a.output, sep="\t", index=False)
    print(f"arms x gates: {len(table)}")
    print(f"gates: {', '.join(str(g) for g in a.gates)}")
    print(f"wrote {a.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
