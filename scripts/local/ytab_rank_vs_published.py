#!/usr/bin/env python3
"""Rank-based comparison of YTAB's treated-vs-control statistics against a published genome-wide score.

This is a method comparison, not a hit-recovery exercise. A published call set depends on whatever
cutoff that paper chose, so matching it rewards agreeing with an arbitrary threshold. Ranking every
gene the publication scored asks the question that matters instead: given the same reads, does our
statistic order genes the way theirs does, and which of our statistics orders them best.

The published score is NOT ground truth. It is one analysis of the same libraries, so agreement means
"reproduces that analysis" and disagreement is not automatically error. Reported alongside is a null
design in which no gene should rank well; a statistic that finds structure there is reporting noise.

Outputs (one directory):
  rank_agreement.tsv     per statistic: Spearman rho, AUC swept over published cutoffs, recovery@k
  recovery_curves.tsv    recovery@k for every k, long form, for plotting
  canonical_ranks.tsv    rank and percentile of named genes under each statistic
  null_agreement.tsv     the same metrics on the swap-null design
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]

# Genes this laboratory's literature names for fluconazole response, by C. glabrata systematic id.
# Only entries whose published score matches the paper's own quoted value are listed: the gene_name
# column in our tables carries S. cerevisiae ortholog names, which do not always agree with the
# C. glabrata names a paper uses, so a name-based lookup can silently compare the wrong gene.
# Genes the C. glabrata fluconazole literature names, by systematic id taken from CGD's own feature
# file -- not from our gene_name column, which carries S. cerevisiae ortholog names and so need not
# agree with the C. glabrata name a paper uses. "confirmed" marks genes whose published score also
# matches the value the paper quotes in its text, which is an independent check on the join.
# The tail each is tested on follows the sign of its published score: disruption of the efflux and
# ergosterol genes causes hypersensitivity, while disruption of IDH1/IDH2 confers resistance.
CANONICAL = {
    "CAGL0A00451g": ("PDR1", "confirmed"),      # paper -2.7,  ours -2.71
    "CAGL0F03553g": ("DAP1", "confirmed"),      # paper -4.5,  ours -4.51
    "CAGL0G08712g": ("KGD1", "confirmed"),      # paper -5.7,  ours -5.73
    "CAGL0E01287g": ("KGD2", "confirmed"),      # paper -7.0,  ours -6.96
    "CAGL0G02673g": ("IDH1", "confirmed"),      # paper +8.4,  ours +8.39
    "CAGL0I07227g": ("IDH2", "confirmed"),      # paper +5.4,  ours +5.42
    "CAGL0M01760g": ("CDR1", "cgd only"),       # CGD's CgCDR1; ours -10.13 where the paper's text
                                                # gives -4.4 to CDR1 and -10 to PDR16, so the two
                                                # look transposed in that sentence. CDR1 being the
                                                # strongest of them is also the expected biology.
    "CAGL0C01199g": ("UPC2A", "cgd only"),      # paper says "far below the diagonal (-18)"; ours -18.72
    "CAGL0F06347g": ("STV1", "cgd only"),       # named in the abstract, no value quoted
}
# PDR16 (CAGL0J07436g) and PDR17 are named in the paper but absent from the reference table, so no
# rank can be reported for them.
CANONICAL_ABSENT = ["PDR16", "PDR17"]

KS = [10, 20, 50, 100, 150, 200, 300, 400, 500]
CUTOFFS = [-2.0, -3.0, -4.0, -5.0]


def signed_rank_key(frame: pd.DataFrame, statistic: str, tail: str) -> pd.Series:
    """One number per gene, smaller = more extreme in `tail`, so every statistic ranks the same way.

    A p-value carries no direction, so it is combined with the sign of the effect: genes moving the
    wrong way are pushed to the bottom rather than being allowed to rank highly on significance alone.
    """
    sign = -1.0 if tail == "depleted" else 1.0
    if statistic == "score":
        return -sign * frame["score"]
    if statistic == "p_value":
        wrong_way = np.sign(frame["score"]) != sign
        p = frame["p"].to_numpy(dtype=float, copy=True)
        p = np.where(np.isfinite(p), p, 1.0)
        return pd.Series(np.where(wrong_way, 1.0 + p, p), index=frame.index)
    raise ValueError(statistic)


def recovery_at_k(ours: pd.Series, theirs: pd.Series, ks) -> dict[int, float]:
    """Fraction of the published top-k that our top-k also contains, over the genes both scored."""
    our_order = list(ours.sort_values().index)
    their_order = list(theirs.sort_values().index)
    out = {}
    for k in ks:
        if k > len(their_order):
            out[k] = float("nan"); continue
        out[k] = len(set(our_order[:k]) & set(their_order[:k])) / k
    return out


def auc(ours: pd.Series, positive: pd.Series) -> float:
    """Probability a positive outranks a negative (Mann-Whitney), 0.5 = no better than chance."""
    pos, neg = ours[positive], ours[~positive]
    if not len(pos) or not len(neg):
        return float("nan")
    order = ours.rank()                       # smaller key = better, so a LOW rank should mean positive
    r = order[positive].sum()
    n1, n2 = len(pos), len(neg)
    u = n1 * n2 + n1 * (n1 + 1) / 2 - r
    return u / (n1 * n2)


def analyse(calls: pd.DataFrame, pub: pd.DataFrame, tail: str, label: str):
    scored = pub[pub.published_z.notna()].set_index("ORF")
    theirs_key = scored.published_z if tail == "depleted" else -scored.published_z
    rows, curves = [], []
    for arm, arm_calls in calls.groupby("arm"):
        arm_calls = arm_calls.set_index("gene")
        shared = arm_calls.index.intersection(scored.index)
        arm_calls, their = arm_calls.loc[shared], theirs_key.loc[shared]
        for statistic in ("score", "p_value"):
            if statistic == "p_value" and not arm_calls["p"].notna().any():
                continue                      # this arm produces no p-values; nothing to rank by
            ours = signed_rank_key(arm_calls, statistic, tail)
            rho = ours.corr(their, method="spearman")
            rec = recovery_at_k(ours, their, KS)
            row = dict(design=label, tail=tail, arm=arm, statistic=statistic, genes=len(shared),
                       spearman=rho)            # both keys are "smaller = better", so agreement is positive
            for cut in CUTOFFS:
                pos = (scored.published_z.loc[shared] <= cut) if tail == "depleted" else \
                      (scored.published_z.loc[shared] >= -cut)
                row[f"auc_z{cut:+.0f}"] = auc(ours, pos)
                row[f"n_z{cut:+.0f}"] = int(pos.sum())
            for k, v in rec.items():
                row[f"recovery@{k}"] = v
            rows.append(row)
            curves.extend(dict(design=label, tail=tail, arm=arm, statistic=statistic, k=k, recovery=v)
                          for k, v in rec.items())
    return pd.DataFrame(rows), pd.DataFrame(curves)


def canonical_table(calls: pd.DataFrame, pub: pd.DataFrame) -> pd.DataFrame:
    """Rank of each named gene under every statistic, on the tail its published score points to."""
    by_id = pub.set_index("publication_id")
    rows = []
    for cagl, (name, provenance) in CANONICAL.items():
        if cagl not in by_id.index:
            rows.append(dict(gene=name, publication_id=cagl, provenance=provenance,
                             note="absent from the reference table"))
            continue
        record = by_id.loc[cagl]
        if getattr(record, "ndim", 1) > 1:
            record = record.iloc[0]
        orf, pz = record["ORF"], float(record["published_z"])
        tail = "depleted" if pz < 0 else "enriched"
        for arm, arm_calls in calls.groupby("arm"):
            arm_calls = arm_calls.set_index("gene")
            if orf not in arm_calls.index:
                continue
            for statistic in ("score", "p_value"):
                if statistic == "p_value" and not arm_calls["p"].notna().any():
                    continue
                ours = signed_rank_key(arm_calls, statistic, tail)
                rank = int(ours.rank(method="min").loc[orf])
                rows.append(dict(gene=name, publication_id=cagl, provenance=provenance, ORF=orf,
                                 published_z=pz, tail=tail, arm=arm, statistic=statistic,
                                 our_rank=rank, of_genes=len(ours),
                                 percentile=100.0 * rank / len(ours)))
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", type=Path, required=True, help="calls_<design>.tsv for the real design")
    ap.add_argument("--null-calls", type=Path, help="calls_<design>.tsv for a design with no expected hits")
    ap.add_argument("--publication", type=Path, required=True, help="table with ORF, publication_id, published_z")
    ap.add_argument("--output", type=Path, required=True)
    a = ap.parse_args()

    pub = pd.read_csv(a.publication, sep="\t")
    calls = pd.read_csv(a.calls, sep="\t")
    a.output.mkdir(parents=True, exist_ok=True)

    agreement, curves = [], []
    for tail in ("depleted", "enriched"):
        g, c = analyse(calls, pub, tail, a.calls.stem.replace("calls_", ""))
        agreement.append(g); curves.append(c)
    agreement = pd.concat(agreement, ignore_index=True)
    curves = pd.concat(curves, ignore_index=True)
    agreement.to_csv(a.output / "rank_agreement.tsv", sep="\t", index=False)
    curves.to_csv(a.output / "recovery_curves.tsv", sep="\t", index=False)

    canon = canonical_table(calls, pub)
    canon.to_csv(a.output / "canonical_ranks.tsv", sep="\t", index=False)

    if a.null_calls and a.null_calls.is_file():
        null_calls = pd.read_csv(a.null_calls, sep="\t")
        null_rows = [analyse(null_calls, pub, tail, a.null_calls.stem.replace("calls_", ""))[0]
                     for tail in ("depleted", "enriched")]
        pd.concat(null_rows, ignore_index=True).to_csv(a.output / "null_agreement.tsv", sep="\t", index=False)

    print(f"genes with a published score: {pub.published_z.notna().sum()}")
    print(f"canonical genes anchored: {len(CANONICAL)} (CGD ids); named but absent: {', '.join(CANONICAL_ABSENT)}")
    print(f"wrote {a.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
