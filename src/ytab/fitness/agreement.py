"""Agreement between treated-vs-control methods on the same comparisons: the local-abundance z-score, resampling and
the control-conditioned Gumbel (and, optionally, published calls). Writes every table the app plots; the app reads
them and derives nothing.

Per background x treated condition ("group"), genes tested by both methods of a pair are compared on
- effect: Spearman of the effects (z-score and resampling log2FC; Gumbel log2 scaled read ratio). Rank correlation,
  because the scales and tails differ between methods;
- score: Spearman of signed significance (z for the z-score; sign(effect) x -log10 p for resampling; -(-log10 p) for
  the depletion-only Gumbel, so depletion is negative for every method);
- calls, per direction: how many each calls, how many both call, and recovery both ways, |A n B| / |A| (of A's calls,
  the share B also calls) and |A n B| / |B|. With published calls as A this is the recall of the published hits.
  No Jaccard: it is capped by unequal list sizes (37 published vs 250 called caps it at 0.15 with every published gene
  recovered), so it reads as disagreement where there is none. The Gumbel calls depletion only, so it is left out of
  enriched-call comparisons.

Outputs (output directory): genes.tsv (one row per group x gene: each method's effect, score, call), pairs.tsv (one row
per group x method pair), sets.tsv (exclusive call intersections per group and direction, for Venn/UpSet), manifest.json.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

from ytab.fitness.contract import VERSION

LABELS = {"zscore": "Local-abundance z-score", "zscore_allcontrols": "Local-abundance z-score (all controls)",
          "resampling": "Resampling", "gumbel": "Control-conditioned Gumbel", "published": "Published"}
DEPLETION_ONLY = {"gumbel"}


RANK_COLUMNS = ("rank_depleted", "rank_enriched", "rank_both")


def _pipeline_ranks(source: pd.DataFrame, frame: pd.DataFrame) -> pd.DataFrame:
    """Carry the pipeline's own hit ranks through when it wrote them, so a rank the pipeline computed is
    the one reported. Older runs, and the z-score's combined table, do not have them; those are ranked in
    call_hits() instead."""
    for column in RANK_COLUMNS:
        if column in source:
            frame[column] = pd.to_numeric(source[column], errors="coerce").to_numpy()
    return frame


def _zscore(path: Path) -> pd.DataFrame:
    table = path/"tables/treated_vs_parent.combined.log2fc_z.csv"
    x = pd.read_csv(table if table.exists() or not table.with_suffix(".csv.gz").exists() else table.with_suffix(".csv.gz"))   # archived runs keep it gzipped
    return _pipeline_ranks(x, pd.DataFrame(dict(background=x.background.astype(str), condition=x.treated_condition.astype(str), ORF=x.feature_id.astype(str),
                             Name=x.get("common_name", x.feature_id).astype(str), effect=x.log2FC, score=x.z,
                             call=np.where(x.call.isin(["depleted", "enriched"]), x.call, "none"), tested=np.isfinite(x.z))))


def _tvc(path: Path, method: str) -> pd.DataFrame:
    x = pd.read_csv(path/"genes.tsv", sep="\t", low_memory=False)
    tested = x.status.eq("tested") | (x["in_family"].astype(str).eq("True") if "in_family" in x else False)
    p = pd.to_numeric(x.p_value, errors="coerce").clip(lower=1e-300); lp = -np.log10(p)
    if method == "gumbel":
        effect = pd.to_numeric(x.log2_scaled_ratio, errors="coerce"); score = -lp
        call = np.where(x.call.eq("depleted run"), "depleted", "none")
    else:
        effect = pd.to_numeric(x.log2FC, errors="coerce"); score = np.sign(effect)*lp
        call = np.where(x.call.isin(["depleted", "enriched"]), x.call, "none")
    return _pipeline_ranks(x, pd.DataFrame(dict(background=x.background.astype(str), condition=x.condition.astype(str), ORF=x.ORF.astype(str),
                             Name=x.Name.astype(str), effect=effect, score=score, call=call, tested=tested & np.isfinite(score))))


# Two stages, as each pipeline defines them. A gene is CALLED when its change is unlikely under the null:
# the z-score on |z| against a control-control quantile, resampling on a BH q-value. A called gene is a HIT
# when its change is also large enough, |log2FC| >= the gate. The pipelines already write their own hit
# layer, but into tables this reader does not see (the z-score's goes to a frame other than the combined
# table), and a hit is a pure function of the call and the effect, so it is recomputed here. That lets a
# threshold be changed without re-running anything, and gives every method one rule instead of each
# method's own significance threshold alone.
# 1.0 is two-fold: the requirement in Gale et al. 2020 and both pipelines' hit_min_log2FC default.
MIN_ABS_LOG2FC = 1.0


def call_hits(x: pd.DataFrame, min_abs_log2FC: float = MIN_ABS_LOG2FC) -> pd.DataFrame:
    """Add `hit` and `hit_rank` from the pipeline's `call` and `effect`, leaving `call` untouched.

    `hit` is the call kept only where |effect| >= min_abs_log2FC; a gene whose effect is not finite cannot
    be shown to have moved, so it is not a hit at any gate above 0. At 0 every call is a hit, so a
    comparison that passes nothing behaves exactly as before.

    `hit_rank` is the pipeline's own rank_both when it wrote one -- an absolute ranking over hits of either
    direction -- and otherwise 1..n per background x condition by significance then effect, which is the
    order both pipelines use. rank_depleted and rank_enriched are carried through unchanged when present,
    for a caller that wants one direction's ranking instead of the absolute one.
    """
    gate = float(min_abs_log2FC or 0.0)
    hit = x.call if not gate else pd.Series(
        np.where(np.isfinite(x.effect) & (x.effect.abs() >= gate), x.call, "none"), index=x.index)
    out = x.assign(hit=hit, effect_gate=gate)
    if "rank_both" in out and out.rank_both.notna().any():
        # The pipeline ranked its own hits; keep that rank, blanked where this gate excludes the gene.
        out["hit_rank"] = out.rank_both.where(out.hit.isin(["depleted", "enriched"]))
        out["hit_rank_source"] = "pipeline"
        return out
    out["hit_rank"] = pd.Series(pd.NA, index=out.index, dtype="Float64")
    out["hit_rank_source"] = "recomputed"
    for _, group in out.groupby(["background", "condition"], sort=False):
        rows = group.index[group.hit.isin(["depleted", "enriched"])]
        if not len(rows):
            continue
        order = out.loc[rows].assign(_s=out.loc[rows].score.abs(), _e=out.loc[rows].effect.abs())
        order = order.sort_values(["_s", "_e"], ascending=[False, False], kind="mergesort")
        out.loc[order.index, "hit_rank"] = range(1, len(order)+1)
    return out


def read_method(path: Path, method: str, min_abs_log2FC: float = 0.0) -> pd.DataFrame:
    """One method's genes in the common shape: background, condition, ORF, Name, effect, score, call, tested,
    plus `hit` and `hit_rank`. Gene IDs are matched without a GFF type prefix ("gene:SPAC1002.01" in
    resampling output from PomBase GFFs).

    min_abs_log2FC is the hit gate; it defaults to 0, so `hit` equals `call` unless a caller asks for one.
    """
    # Any z-score variant writes the z-score layout (tables/), whatever the arm is called.
    x = _zscore(Path(path)) if method.startswith("zscore") else _tvc(Path(path), method)
    x["ORF"] = x.ORF.str.replace(r"^gene:", "", regex=True)
    return call_hits(x, min_abs_log2FC)


def read_published(path: Path) -> pd.DataFrame:
    """Published calls: a TSV with ORF, call (depleted / enriched / none) and optional effect, score, background,
    condition. Without background/condition the calls apply to every group."""
    x = pd.read_csv(path, sep="\t")
    out = pd.DataFrame(dict(ORF=x.ORF.astype(str), Name=x.get("Name", x.ORF).astype(str), effect=pd.to_numeric(x.get("effect"), errors="coerce"),
                            score=pd.to_numeric(x.get("score"), errors="coerce"), call=x.call.fillna("none").astype(str), tested=True))
    for k in ("background", "condition"):
        if k in x:out[k] = x[k].astype(str)
    return out


def _spearman(a: pd.Series, b: pd.Series) -> float:
    ok = np.isfinite(a) & np.isfinite(b)
    return float(a[ok].rank().corr(b[ok].rank())) if ok.sum() >= 3 else float("nan")


def _set_stats(a: set, b: set) -> dict:
    both = len(a & b)
    return dict(n_a=len(a), n_b=len(b), n_both=both, a_recovered_by_b=both/len(a) if a else float("nan"),
                b_recovered_by_a=both/len(b) if b else float("nan"))


def agreement(methods: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """methods: name -> read_method()/read_published() frame. Returns (genes, pairs, sets)."""
    names = list(methods)
    groups = sorted({(b, c) for n in names if "background" in methods[n] for b, c in zip(methods[n].background, methods[n].condition)})
    genes_rows, pair_rows, set_rows = [], [], []
    for b, c in groups:
        per = {}
        for n in names:
            x = methods[n]
            per[n] = (x[(x.background == b) & (x.condition == c)] if "background" in x else x).drop_duplicates("ORF").set_index("ORF")
        orfs = sorted(set().union(*[set(v.index) for v in per.values()]))
        g = pd.DataFrame(index=pd.Index(orfs, name="ORF"))
        g["Name"] = pd.concat([v.Name for v in per.values()]).groupby(level=0).first().reindex(orfs)
        for n, v in per.items():
            g[f"{n}_effect"] = v.effect.reindex(orfs); g[f"{n}_score"] = v.score.reindex(orfs)
            g[f"{n}_call"] = v.call.reindex(orfs).fillna("not tested"); g[f"{n}_tested"] = v.tested.reindex(orfs).fillna(False).astype(bool)
            # The comparison is on hits: called genes whose effect also clears the gate. With no gate a hit
            # is the call, so this is the previous behaviour unless a gate was asked for.
            g[f"{n}_hit"] = v.hit.reindex(orfs).fillna("not tested")
            # Numeric and left empty where a gene is not a hit; filling with "" would break the dtype.
            g[f"{n}_hit_rank"] = pd.to_numeric(v.hit_rank.reindex(orfs), errors="coerce")
        g.insert(0, "condition", c); g.insert(0, "background", b); g.insert(0, "group", f"{b}__{c}")
        genes_rows.append(g.reset_index())
        for m1, m2 in itertools.combinations(names, 2):
            both = g[g[f"{m1}_tested"] & g[f"{m2}_tested"]]
            row = dict(group=f"{b}__{c}", background=b, condition=c, method_a=m1, method_b=m2, genes_tested_by_both=len(both),
                       spearman_effect=_spearman(both[f"{m1}_effect"], both[f"{m2}_effect"]),
                       spearman_score=_spearman(both[f"{m1}_score"], both[f"{m2}_score"]))
            for d in ("depleted", "enriched"):
                if d == "enriched" and (m1 in DEPLETION_ONLY or m2 in DEPLETION_ONLY):
                    row |= {f"{d}_{k}": float("nan") for k in ("n_a", "n_b", "n_both", "a_recovered_by_b", "b_recovered_by_a")}; continue
                st = _set_stats(set(both.index[both[f"{m1}_hit"] == d]), set(both.index[both[f"{m2}_hit"] == d]))
                row |= {f"{d}_{k}": v for k, v in st.items()}
            pair_rows.append(row)
        for d in ("depleted", "enriched"):
            use = [n for n in names if not (d == "enriched" and n in DEPLETION_ONLY)]
            if len(use) < 2:continue
            tested = g[np.logical_and.reduce([g[f"{n}_tested"] for n in use])]
            member = pd.DataFrame({n: tested[f"{n}_call"].eq(d) for n in use})
            key = member.apply(lambda r: "&".join(n for n in use if r[n]), axis=1)
            for k, count in key[key != ""].value_counts().items():
                set_rows.append(dict(group=f"{b}__{c}", background=b, condition=c, direction=d, methods=k, n_methods=k.count("&")+1, genes=int(count)))
    genes = pd.concat(genes_rows, ignore_index=True) if genes_rows else pd.DataFrame()
    return genes, pd.DataFrame(pair_rows), pd.DataFrame(set_rows)


def run(inputs: dict[str, Path], output: Path, published: Path | None = None, sources: dict | None = None,
        min_abs_log2FC: float = 0.0) -> dict:
    """inputs: method -> result folder (z-score treated_vs_parent folder, resampling or Gumbel run folder).

    min_abs_log2FC gates every method's call on effect size, so the methods are compared on the same rule
    rather than on each one's own significance threshold alone. It defaults to 0, which keeps the calls as
    each pipeline made them; MIN_ABS_LOG2FC is the two-fold requirement the publications use.
    """
    methods = {m: read_method(p, m, min_abs_log2FC) for m, p in inputs.items()}
    if published is not None:methods["published"] = read_published(published)
    if len(methods) < 2:raise SystemExit("Agreement needs results of at least two methods.")
    genes, pairs, sets = agreement(methods)
    out = Path(output); out.mkdir(parents=True, exist_ok=True)
    genes.to_csv(out/"genes.tsv", sep="\t", index=False); pairs.to_csv(out/"pairs.tsv", sep="\t", index=False); sets.to_csv(out/"sets.tsv", sep="\t", index=False)
    manifest = dict(status="success", contract=VERSION, kind="tvc_agreement", methods=list(methods), labels={m: LABELS.get(m, m) for m in methods},
                    inputs={m: str(p) for m, p in inputs.items()} | ({"published": str(published)} if published else {}), sources=sources or {},
                    groups=sorted(genes.group.unique().tolist()) if len(genes) else [], depletion_only=sorted(DEPLETION_ONLY & set(methods)),
                    tables=["genes.tsv", "pairs.tsv", "sets.tsv"])
    (out/"manifest.json").write_text(json.dumps(manifest, indent=1))
    return manifest
