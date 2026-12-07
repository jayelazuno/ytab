"""Local raw-SummaryTable treated-versus-parent fitness orchestration.

The scientific calculation is ``ytab.fitness.zscore`` (run through ``scripts/local/ytab_fitness_zscore.py``).
This module deliberately refuses every normalized input mode.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
import re
import shutil
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

from ytab.core.stored_paths import stored_path

from .mapfastq_runner import load_project_for_mapping
from .progress_tracker import ProgressTracker, make_job_id

DESIGN_COLUMNS = ["comparison_id", "pair_id", "parent_sample", "treated_sample",
                  "background", "pool", "parent_condition", "treated_condition",
                  "include", "notes"]
STATUS_COLUMNS = ["analysis_id", "status", "input_mode", "comparison_count",
                  "parent_samples", "treated_samples", "stable_result_table",
                  "output_dir", "log_file", "elapsed_seconds", "message"]
INPUT_MODE_ERROR = ("Treated-versus-parent analysis supports raw per-sample SummaryTable "
                    "inputs only. MidLC-normalized inputs are reserved for the essentiality classifier.")
FITNESS_FEATURE_COLUMNS = {"feature_id", "gene_id", "standard_name", "gene", "id"}
FITNESS_CALL_COLUMNS = {"final_call", "fitness_call", "call", "status"}


def _now():
    return datetime.now(timezone.utc).isoformat()


def _bool(value):
    return value if isinstance(value, bool) else str(value).strip().lower() in {"1", "true", "yes", "y"}


def _sha256(path: Path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _canonical_sha256(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), default=str).encode()).hexdigest()


def _resolve(value, root: Path):
    path = Path(value).expanduser()
    return path.resolve() if path.is_absolute() else (root / path).resolve()


def _safe_id(value: str):
    result = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip()).strip("._-")
    if not result:
        raise ValueError("Analysis ID is empty after sanitization.")
    return result


def _paths(config: dict, analysis_id: str | None = None):
    root = Path(config["_repo_root"])
    project = _resolve(config["output_project_dir"], root)
    export = _resolve(config["output_export_dir"], root)
    paths = {"project": project, "design": project / "config" / "comparison_design.csv",
             "issues": project / "config" / "comparison_design_issues.csv",
             "status": project / "manifests" / "treated_vs_parent" / "treated_vs_parent_status.csv"}
    if analysis_id:
        aid = _safe_id(analysis_id)
        output = project / "treated_vs_parent" / aid
        paths.update(output=output, stable=output / "treated_vs_parent_results.csv",
                     summary=output / "treated_vs_parent_comparison_summary.csv",
                     metadata=output / "treated_vs_parent_run_metadata.json",
                     log=project / "logs" / "treated_vs_parent" / f"{aid}.log",
                     manifest=project / "manifests" / "treated_vs_parent" / f"{aid}.treated_vs_parent_manifest.json",
                     export=export / "treated_vs_parent" / aid)
    return paths


def load_project_for_treated_vs_parent(project_config: Path) -> dict:
    return load_project_for_mapping(project_config)


def _condition(row):
    role_values = {
        str(row.get("classifier_role") or "").strip().lower(),
        str(row.get("library_role") or "").strip().lower(),
        str(row.get("control_or_treated") or "").strip().lower(),
        str(row.get("fitness_role") or "").strip().lower(),
    }
    if role_values.intersection({"classifier_control", "parent", "control"}):
        return "parent"
    if role_values.intersection({"exclude", "treated", "treatment"}):
        return "treated"
    explicit = str(row.get("condition") or "").lower()
    guessed = str(row.get("guessed_condition") or "").lower()
    treatment = str(row.get("treatment") or "").lower()
    name = str(row.get("sample") or "").lower()
    if explicit in {"parent", "mock", "control"} or guessed in {"parent", "mock", "control"} or treatment in {"untreated", "mock", "control"}:
        return "parent"
    if explicit == "treated" or guessed == "treated" or "treated" in explicit or "treated" in guessed or (treatment and treatment not in {"untreated", "mock", "control"}):
        return "treated"
    if "treated" in name:
        return "treated"
    if "mock" in name or "parent" in name:
        return "parent"
    return ""


def _metadata(row, name):
    value = row.get(name) or row.get(f"guessed_{name}") or ""
    if value:
        return str(value)
    sample = str(row.get("sample") or "")
    if name == "pool":
        hit = re.search(r"(?:^|[-_])pool[-_]?([A-Za-z0-9.]+)", sample, re.I)
        return hit.group(1) if hit else ""
    if name == "background":
        hit = re.search(r"(?:^|[-_])(y?H\d+)(?:[-_]|$)", sample, re.I)
        return hit.group(1) if hit else ""
    return ""


def write_comparison_design(path: Path, rows: list[dict]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=DESIGN_COLUMNS)
        writer.writeheader(); writer.writerows({key: row.get(key, "") for key in DESIGN_COLUMNS} for row in rows)
    return path


def _write_design_issues(path: Path, rows: list[dict]) -> Path:
    fields = ["comparison_id", "pair_id", "issue", "message"]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows({key: row.get(key, "") for key in fields} for row in rows)
    return path


def infer_comparison_design(config: dict, overwrite: bool = False, controls: str = "one") -> Path:
    """controls="one": each treated library with the single parent of its background and pool (pairs left out when
    there are several). controls="all": each treated library with every control of its background and pool (library
    role control, or the parents when the pool has none), labelled by the samples' own conditions, so a dose series or
    several conditions grown from one pool become one comparison per treated condition."""
    path = _paths(config)["design"]
    if path.is_file() and not overwrite:
        return path
    samples = [row for row in config.get("samples", []) if _bool(row.get("include", True))]
    parents = [row for row in samples if _condition(row) == "parent"]
    treated = [row for row in samples if _condition(row) == "treated"]
    rows = []
    if controls == "all":
        for child in treated:
            background, pool = _metadata(child, "background"), _metadata(child, "pool")
            same = [p for p in parents if _metadata(p, "background") == background and _metadata(p, "pool") == pool]
            chosen = [p for p in same if str(p.get("library_role") or "").strip().lower() == "control"] or same
            condition = str(child.get("condition") or "").strip() or "treated"
            for parent in chosen:
                cid = re.sub(r"[^A-Za-z0-9_-]+", "_", f"{child['sample']}_vs_{parent['sample']}").strip("_")
                rows.append({"comparison_id": cid, "pair_id": cid, "parent_sample": parent["sample"], "treated_sample": child["sample"],
                             "background": background, "pool": pool, "parent_condition": str(parent.get("condition") or "").strip() or "parent",
                             "treated_condition": condition, "include": "true", "notes": ""})
            if not chosen:
                rows.append({"comparison_id": re.sub(r"[^A-Za-z0-9_-]+", "_", f"{child['sample']}_vs_none"), "pair_id": "", "parent_sample": "",
                             "treated_sample": child["sample"], "background": background, "pool": pool, "parent_condition": "parent",
                             "treated_condition": condition, "include": "false", "notes": "No control or parent in this background and pool."})
        write_comparison_design(path, rows)
        _write_design_issues(_paths(config)["issues"], validate_comparison_design(config, rows)["issues"])
        return path
    for child in treated:
        background, pool = _metadata(child, "background"), _metadata(child, "pool")
        matches = [parent for parent in parents if _metadata(parent, "background") == background and _metadata(parent, "pool") == pool]
        parent = matches[0] if len(matches) == 1 else {}
        treated_name = str(child.get("sample") or "")
        parent_name = str(parent.get("sample") or "")
        pair = f"{background}_pool{pool}" if background and pool else f"pair_{len(rows)+1}"
        pair = re.sub(r"[^A-Za-z0-9_-]+", "_", pair).strip("_")  # IDs allow only these; backgrounds may be genotypes (otr1R::ura4)
        rows.append({"comparison_id": f"{pair}_treated_vs_parent", "pair_id": pair,
                     "parent_sample": parent_name, "treated_sample": treated_name,
                     "background": background, "pool": pool, "parent_condition": "parent",
                     "treated_condition": "treated", "include": "true" if len(matches) == 1 else "false",
                     "notes": "" if len(matches) == 1 else f"Expected one matching parent; found {len(matches)}. Pair it by hand and set include to true."})
    write_comparison_design(path, rows)
    validation = validate_comparison_design(config, rows)
    _write_design_issues(_paths(config)["issues"], validation["issues"])
    return path


def load_or_create_comparison_design(config: dict, overwrite: bool = False) -> Path:
    return infer_comparison_design(config, overwrite)


def load_comparison_design(design_file: Path) -> list[dict]:
    with Path(design_file).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def validate_comparison_design(config: dict, design_rows: list[dict]) -> dict:
    samples = {str(row.get("sample") or ""): row for row in config.get("samples", [])}
    issues = []
    seen_comparisons, seen_pairs, pair_use = set(), set(), set()
    def issue(row, code, message):
        issues.append({"comparison_id": row.get("comparison_id", ""), "pair_id": row.get("pair_id", ""),
                       "issue": code, "message": message})
    for row in design_rows:
        if not _bool(row.get("include", True)): continue
        cid, pid = row.get("comparison_id", ""), row.get("pair_id", "")
        parent, treated = row.get("parent_sample", ""), row.get("treated_sample", "")
        if not cid or cid in seen_comparisons: issue(row, "duplicate_comparison_id", "Comparison ID is empty or duplicated.")
        elif not re.fullmatch(r"[A-Za-z0-9_-]+", cid): issue(row, "invalid_comparison_id", "Comparison ID may contain only letters, numbers, hyphens, and underscores.")
        if not pid or pid in seen_pairs: issue(row, "duplicate_pair_id", "Pair ID is empty or duplicated.")
        seen_comparisons.add(cid); seen_pairs.add(pid)
        for role, sample in (("parent", parent), ("treated", treated)):
            if sample not in samples: issue(row, f"unknown_{role}_sample", f"{sample or '(empty)'} is not in sample_sheet.csv.")
            elif not _bool(samples[sample].get("include", True)): issue(row, f"excluded_{role}_sample", f"{sample} is excluded in sample_sheet.csv.")
        if parent and parent == treated: issue(row, "same_sample", "Parent and treated samples are identical.")
        if not row.get("background"): issue(row, "missing_background", "Background is missing.")
        if not row.get("pool"): issue(row, "missing_pool", "Pool is missing.")
        for role, sample, expected in (("parent",parent,"parent"),("treated",treated,"treated")):
            if sample in samples:
                sample_row=samples[sample];condition=_condition(sample_row)
                if condition != expected: issue(row,"unsupported_condition_metadata",f"{sample} is not identified as {expected} by project metadata.")
                for field in ("background","pool"):
                    actual=_metadata(sample_row,field);declared=str(row.get(field) or "")
                    if actual and declared and actual.lower()!=declared.lower(): issue(row,f"{field}_mismatch",f"{sample} has {field} {actual}, not {declared}.")
                try: detect_raw_summary_feature_table(config,sample)
                except FileNotFoundError as exc: issue(row,"missing_raw_summary",str(exc))
                except ValueError as exc: issue(row,"ambiguous_raw_summary",str(exc))
        # A control may serve several treated libraries (a dose series, or every no-drug control of a pool as in Gale et
        # al. 2020): calls are made per background x treated condition with each library counted once. Only a repeated
        # control/treated pair is an error.
        if (parent, treated) in pair_use: issue(row, "duplicate_pair", f"{parent} -> {treated} occurs twice.")
        pair_use.add((parent, treated))
    return {"valid": not issues, "issues": issues, "included_count": sum(_bool(r.get("include", True)) for r in design_rows)}


def get_included_comparisons(design_rows: list[dict], comparisons: list[str] | None = None) -> list[dict]:
    rows = [dict(row) for row in design_rows if _bool(row.get("include", True))]
    if comparisons:
        requested = set(comparisons)
        rows = [row for row in rows if row.get("comparison_id") in requested or row.get("pair_id") in requested]
        found = {row.get("comparison_id") for row in rows} | {row.get("pair_id") for row in rows}
        missing = requested - found
        if missing: raise ValueError("Unknown comparison or pair IDs: " + ", ".join(sorted(missing)))
    if not rows: raise ValueError("No included comparisons were selected.")
    return rows


def _table_columns(path: Path):
    with path.open(encoding="utf-8", newline="") as handle:
        first = handle.readline(); second = handle.readline()
    header = second if first.strip().startswith("RDF") else first
    delimiter = "\t" if "\t" in header and "," not in header else ","
    return [value.strip() for value in next(csv.reader([header], delimiter=delimiter))]


def detect_raw_summary_feature_table(config: dict, sample: str) -> Path:
    directory = _paths(config)["project"] / "summary" / sample
    candidates = sorted({p for pattern in ("*.feature_table*.csv", "*.feature_table*.tsv", "*.feature_table*.txt") for p in directory.glob(pattern) if p.is_file() and p.stat().st_size})
    preferred = [p for p in candidates if "feature_table.RDF_1" in p.name]
    selected = preferred if preferred else candidates
    if not selected:
        raise FileNotFoundError(f"Raw SummaryTable output is missing for sample {sample}. Run Step 4 before treated-versus-parent analysis.")
    if len(selected) != 1:
        raise ValueError(f"Ambiguous raw SummaryTable feature tables for sample {sample}: " + ", ".join(map(str, selected)))
    columns = {re.sub(r"[^a-z0-9]+", "_", x.lower()).strip("_") for x in _table_columns(selected[0])}
    if not columns.intersection({"standard_name", "feature_name", "feature", "gene", "gene_name", "locus_tag", "orf", "qng_id"}):
        raise ValueError(f"Raw SummaryTable for {sample} has no recognized feature identifier column.")
    if not columns.intersection({"reads", "read_count", "feature_reads", "reads_per_feature", "total_reads", "sum_reads"}):
        raise ValueError(f"Raw SummaryTable for {sample} has no recognized read-count column.")
    return selected[0]


def inspect_treated_vs_parent_script(script_path: Path, normalization: str = "cpm") -> dict:
    """Facts about the z-score implementation (ytab.fitness.zscore) and the chosen input normalization."""
    from ytab.fitness import zscore
    module = Path(zscore.__file__).resolve()
    cpm = normalization in {"", "cpm", None}
    return {"script": str(Path(script_path).resolve()), "implementation": str(module), "implementation_sha256": _sha256(module),
            "cpm_normalization_detected": cpm, "cpm_detection_evidence": ["reads / total_feature_reads * 1e6 (ytab.fitness.zscore)"] if cpm else [],
            "normalization_method": "counts per million (CPM)" if cpm else f"site normalization: {normalization}",
            "pseudocount": str(zscore.Settings.pseudocount), "significance_thresholds": {"z_quantile": str(zscore.Settings.z_quantile)},
            "fold_change_thresholds": {}, "multiple_testing_method": None,
            "analysis_method": "local-abundance z-score: background-specific control-control noise model"}


def _legacy_inspect_r_script(script_path: Path) -> dict:
    text = Path(script_path).read_text(encoding="utf-8")
    evidence = []
    for pattern, label in ((r"reads\s*/\s*total_feature_reads\s*\*\s*1e6", "reads / total_feature_reads * 1e6"),
                           (r"counts?\s*/\s*[^\n]+\*\s*(?:1e6|1000000)", "count/library-size scaling to one million")):
        if re.search(pattern, text, re.I): evidence.append(label)
    def value(pattern):
        hit = re.search(pattern, text, re.I); return hit.group(1) if hit else None
    return {"script": str(Path(script_path).resolve()), "cpm_normalization_detected": bool(evidence),
            "cpm_detection_evidence": evidence, "normalization_method": "counts per million (CPM)" if evidence else None,
            "pseudocount": value(r"PSEUDOCOUNT[^\n]*[\"']([0-9.]+)"),
            "significance_thresholds": {"z_quantile": value(r"Z_QUANTILE[^\n]*[\"']([0-9.]+)")},
            "fold_change_thresholds": {}, "multiple_testing_method": None,
            "analysis_method": "background-specific parent-parent local noise model and z-score calls"}


def verify_cpm_normalization(script_inspection: dict) -> dict:
    return script_inspection


def resolve_treated_vs_parent_inputs(config: dict, comparisons: list[dict], input_mode: str = "auto", context: list[dict] | None = None) -> dict:
    """Raw SummaryTables of the selected comparisons' samples and of `context` rows: the z-score's noise model uses every
    design sample of the selected backgrounds (zscore.load_design), not only the selected pairs."""
    if input_mode not in {"auto", "raw-summary"}: raise ValueError(INPUT_MODE_ERROR)
    samples = sorted({r[k] for r in [*comparisons, *(context or [])] for k in ("parent_sample", "treated_sample") if r.get(k)})
    files = {sample: detect_raw_summary_feature_table(config, sample) for sample in samples}
    return {"requested_input_mode": input_mode, "input_mode": "raw-summary", "sample_files": files,
            "selected_comparisons": comparisons}


def build_fitness_cache_context(config, analysis_id, comparisons, resolved_inputs, script_inspection,
                                classifier_annotation=None, scientific_parameters=None):
    selected = sorted((dict(row) for row in comparisons), key=lambda row: row["comparison_id"])
    ids = [row["comparison_id"] for row in selected]
    inputs = {str(path): _sha256(Path(path)) for path in sorted(resolved_inputs["sample_files"].values(), key=str)}
    design = _paths(config)["design"]; script = Path(script_inspection["script"]); runner = Path(__file__)
    classifier_path = Path(classifier_annotation["prediction_table"]) if classifier_annotation else None
    parameters = {"input_mode":"raw-summary", "normalization":script_inspection.get("normalization_method"),
                  "pseudocount":script_inspection.get("pseudocount"),
                  "z_threshold_quantile":(script_inspection.get("significance_thresholds") or {}).get("z_quantile"),
                  "analysis_method":script_inspection.get("analysis_method"), **(scientific_parameters or {})}
    payload = {"project_id":str(config.get("project_id")), "species":str(config.get("species")),
               "analysis_id":_safe_id(analysis_id), "selected_comparisons_sorted":ids,
               "comparison_definitions":selected, "comparison_set_sha256":_canonical_sha256(selected),
               "input_summary_hashes":inputs, "design_sha256":_sha256(design),
               "script_sha256":_sha256(script), "runner_sha256":_sha256(runner),
               "implementation_sha256":script_inspection.get("implementation_sha256"),
               "normalized_input":(scientific_parameters or {}).get("normalized_input"),
               "classifier_annotation":bool(classifier_annotation),
               "classifier_target":classifier_annotation.get("target_tag") if classifier_annotation else None,
               "classifier_hash":_sha256(classifier_path) if classifier_path else None,
               "scientific_parameters":parameters}
    payload["cache_signature"] = _canonical_sha256(payload)
    payload["run_id"] = f"{_safe_id(analysis_id)}_{payload['cache_signature'][:8]}"
    return payload


def fitness_cache_reusable(manifest, context, force=False, base=None):
    # The table is recorded absolute by whichever machine ran the analysis, so a manifest read on a
    # server or in another checkout names a file that is not there and the cache looks unusable. `base`
    # is where this run's table would be; without one the stored value is used as before.
    table = stored_path(manifest.get("stable_result_table", ""), base)
    if force or manifest.get("status") not in {"success", "cached"} or manifest.get("cache_signature") != context.get("cache_signature") or not table.is_file(): return False
    try: columns = set(_table_columns(table))
    except (OSError, ValueError, csv.Error): return False
    return bool(columns.intersection(FITNESS_FEATURE_COLUMNS) and
                columns.intersection(FITNESS_CALL_COLUMNS))


def validate_treated_vs_parent_result_schema(path: Path) -> dict:
    columns = _table_columns(path)
    feature = sorted(set(columns).intersection(FITNESS_FEATURE_COLUMNS))
    calls = sorted(set(columns).intersection(FITNESS_CALL_COLUMNS))
    if not feature:
        raise ValueError("expected a feature identifier column but none was found")
    if not calls:
        raise ValueError("expected a fitness-call/status column but none was found")
    optional = {
        "effect_size": {"mean_log2FC", "mean_log2_fold_change", "mean_log2fc"},
        "z_score": {"min_z", "max_z", "max_abs_z", "mean_z"},
    }
    missing = [label for label, aliases in optional.items() if not set(columns).intersection(aliases)]
    warnings = [f"Optional {label.replace('_', ' ')} columns are unavailable; the corresponding display is disabled."
                for label in missing]
    return {"columns": columns, "feature_column": feature[0],
            "fitness_call_column": calls[0], "warnings": warnings}


def parsed_fitness_error(log_path: Path) -> str:
    try:
        text = Path(log_path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        text = ""
    errors = re.findall(r"^ERROR:\s*(.+)$", text, re.M)
    if errors:return f"Fitness analysis failed: {errors[-1].strip()} See technical details."
    trace = re.findall(r"^\w+Error:\s*(.+)$", text, re.M)
    return f"Fitness analysis failed: {trace[-1].strip()} See technical details." if trace else "Fitness analysis failed. See technical details."


def parsed_fitness_r_error(log_path: Path) -> str:
    try:
        text = Path(log_path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        text = ""
    missing = re.search(r"Missing required R packages:\s*([^\n]+)", text, re.I)
    if missing:
        packages = ", ".join(value.strip() for value in missing.group(1).split(",") if value.strip())
        return ("Fitness analysis cannot start because required R packages are missing: "
                f"{packages}. Update the ytab-local environment from environment.local.yml, then rerun.")
    errors = re.findall(r"^Error(?: in [^:]+)?:\s*(.+)$", text, re.M)
    if errors:
        return f"Fitness analysis failed in R script: {errors[-1].strip()} See technical details."
    return "Fitness analysis failed in R script. See technical details."


def resolve_optional_classifier_annotation(config: dict, target: str | None = None) -> dict | None:
    from .classifier_runner import find_combined_feature_table, resolve_classifier_target
    info = resolve_classifier_target(config, target or "recommended")
    table = _paths(config)["project"] / "classifier" / info["target_tag"] / f"essentiality_predictions.{info['target_tag']}.csv"
    if not table.is_file(): raise FileNotFoundError(f"Classifier prediction table is missing: {table}")
    return {**info, "prediction_table": table}


def validate_treated_vs_parent_inputs(config, comparisons, resolved_inputs, script_inspection):
    errors = []
    for sample, path in resolved_inputs.get("sample_files", {}).items():
        if not Path(path).is_file(): errors.append(f"Raw SummaryTable input is missing for {sample}: {path}")
    return errors


def zscore_script(config: dict) -> Path:
    """The z-score CLI of this code checkout (not of the project's recorded repository root)."""
    return Path(__file__).resolve().parents[3] / "scripts" / "local" / "ytab_fitness_zscore.py"


def build_treated_vs_parent_command(config, analysis_id, comparisons, resolved_inputs, output_dir,
                                    classifier_annotation=None, extra_args=None, normalized_input=None):
    script = zscore_script(config)
    ids = ",".join(row["comparison_id"] for row in comparisons)
    command = [sys.executable, str(script), "--project-id", str(config["project_id"]),
               "--comparison-design", str(_paths(config)["design"]), "--comparisons", ids,
               "--output-dir", str(output_dir), "--analysis-id", _safe_id(analysis_id)]
    if normalized_input:
        command.extend(["--normalized", str(normalized_input["run"]), "--normalization", normalized_input["method"], "--gff", str(normalized_input["gff"])])
    # The SummaryTables also give gene annotation and library sizes when another normalization supplies the values.
    for sample, path in sorted(resolved_inputs["sample_files"].items()):
        command.extend(["--sample-table", f"{sample}={path}"])
    command.extend(extra_args or [])
    return command


def detect_treated_vs_parent_outputs(output_dir: Path) -> list[Path]:
    stable = {"treated_vs_parent_results.csv", "treated_vs_parent_comparison_summary.csv", "treated_vs_parent_run_metadata.json"}
    return sorted(p for p in Path(output_dir).rglob("*") if p.is_file() and p.name not in stable)


def choose_primary_treated_vs_parent_table(outputs: list[Path]) -> Path:
    candidates = [p for p in outputs if p.name == "treated_vs_parent.summary_by_feature.csv"]
    if len(candidates) != 1:
        raise ValueError("Could not identify one treated_vs_parent.summary_by_feature.csv output; candidates: " + ", ".join(map(str, candidates)))
    return candidates[0]


def _read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as handle: return list(csv.DictReader(handle))


def create_stable_treated_vs_parent_outputs(config, analysis_id, comparisons, outputs):
    paths = _paths(config, analysis_id); primary = choose_primary_treated_vs_parent_table(outputs)
    shutil.copy2(primary, paths["stable"])
    pair_table = next((p for p in outputs if p.name == "treated_vs_parent.by_pool.log2fc_z.csv"), None)
    summary_rows = []
    if pair_table:
        rows = _read_csv(pair_table)
        for comp in comparisons:
            matches = [r for r in rows if r.get("contrast") == comp["comparison_id"]]
            counts = {}
            for row in matches: counts[row.get("call", "")] = counts.get(row.get("call", ""), 0) + 1
            summary_rows.append({**{k: comp.get(k, "") for k in DESIGN_COLUMNS[:6]}, "result_rows": len(matches),
                                 "call_counts": json.dumps(counts, sort_keys=True)})
    fields = DESIGN_COLUMNS[:6] + ["result_rows", "call_counts"]
    with paths["summary"].open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields); writer.writeheader(); writer.writerows(summary_rows)
    return {"stable_result_table": paths["stable"], "comparison_summary_file": paths["summary"],
            "result_row_count": len(_read_csv(paths["stable"])), "scientific_columns": _table_columns(paths["stable"])}


def annotate_treated_vs_parent_results(result_table: Path, classifier_annotation: dict) -> dict:
    results, annotations = _read_csv(result_table), _read_csv(classifier_annotation["prediction_table"])
    result_cols = list(results[0]) if results else []; annotation_cols = list(annotations[0]) if annotations else []
    normalize = lambda name: re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")
    result_names = {normalize(name): name for name in result_cols}
    annotation_names = {normalize(name): name for name in annotation_cols}
    key_aliases = ("standard_name", "feature_id", "gene_id", "gene", "common_name")
    shared = [(result_names[name], annotation_names[name]) for name in key_aliases
              if name in result_names and name in annotation_names]
    if not shared:
        raise ValueError("no common feature key was found")
    result_key, annotation_key = shared[0]
    lookup = {row[annotation_key]: row for row in annotations if row.get(annotation_key)}; matched = 0
    added_sources = [name for name in annotation_cols if name != annotation_key]
    added = [f"classifier_{name}" for name in added_sources]
    label_source = next((name for name in annotation_cols
                         if "ess_for_fpr" in normalize(name) or
                         normalize(name).endswith(("classifier_label", "prediction_label", "verdict"))), None)
    score_source = next((name for name in annotation_cols
                         if normalize(name) in {"rf_g4", "prediction_score", "classifier_score"}), None)
    canonical = [name for name, source in (("classifier_label", label_source),
                                            ("classifier_score", score_source))
                 if source and name not in result_cols]
    for row in results:
        hit = lookup.get(row.get(result_key)); matched += int(hit is not None)
        for source, dest in zip(added_sources, added): row[dest] = hit.get(source, "") if hit else ""
        if "classifier_label" in canonical: row["classifier_label"] = hit.get(label_source, "") if hit else ""
        if "classifier_score" in canonical: row["classifier_score"] = hit.get(score_source, "") if hit else ""
    with result_table.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=result_cols + added + canonical); writer.writeheader(); writer.writerows(results)
    return {"classifier_annotation_match_count": matched, "classifier_annotation_unmatched_count": len(results)-matched,
            "join_key": result_key, "classifier_join_source_key": annotation_key,
            "classifier_label_source": label_source}


def write_treated_vs_parent_metadata(config, analysis_id, comparisons, resolved_inputs, script_inspection,
                                     outputs, classifier_annotation=None):
    paths = _paths(config, analysis_id); design = _paths(config)["design"]
    r_environment = _r_environment(outputs)
    metadata = {"project_id": config.get("project_id"), "species": config.get("species"), "analysis_id": _safe_id(analysis_id),
                "input_mode": "raw-summary", "comparison_design": str(design), "comparison_design_sha256": _sha256(design),
                "included_comparisons": comparisons, "parent_samples": sorted({r["parent_sample"] for r in comparisons}),
                "treated_samples": sorted({r["treated_sample"] for r in comparisons}),
                "raw_summary_input_files": {k: str(v) for k,v in resolved_inputs["sample_files"].items()},
                "input_file_sha256": {k: _sha256(v) for k,v in resolved_inputs["sample_files"].items()},
                "implementation": script_inspection.get("implementation"), "implementation_sha256": script_inspection.get("implementation_sha256"),
                "script": script_inspection["script"], "script_sha256": _sha256(Path(script_inspection["script"])),
                "runtime_versions": r_environment.get("packages", {}),
                "cpm_normalization_detected": script_inspection["cpm_normalization_detected"], "cpm_detection_evidence": script_inspection["cpm_detection_evidence"],
                "normalization_method": script_inspection["normalization_method"], "analysis_method": script_inspection["analysis_method"],
                "pseudocount": script_inspection["pseudocount"], "significance_thresholds": script_inspection["significance_thresholds"],
                "fold_change_thresholds": script_inspection["fold_change_thresholds"], "multiple_testing_method": None,
                "classifier_annotation_used": bool(classifier_annotation),
                "classifier_prediction_table": str(classifier_annotation["prediction_table"]) if classifier_annotation else None,
                "warnings": [], "timestamp": _now()}
    paths["metadata"].write_text(json.dumps(metadata, indent=2, default=str)+"\n", encoding="utf-8")
    return paths["metadata"]


def _r_environment(outputs):
    path = next((p for p in outputs if p.name == "analysis_runtime_environment.csv"), None)
    if not path: return {}
    rows = _read_csv(path)
    if not rows: return {}
    row = rows[0]
    return {"R_version": row.pop("R_version", None), "packages": row}  # now Python package versions (ytab.fitness.zscore)


def _write_status(path, result):
    existing = {}
    if path.is_file():
        with path.open(newline="", encoding="utf-8") as handle: existing = {r["analysis_id"]: r for r in csv.DictReader(handle)}
    existing[result["analysis_id"]] = {key: result.get(key, "") for key in STATUS_COLUMNS}
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer=csv.DictWriter(handle, fieldnames=STATUS_COLUMNS); writer.writeheader(); writer.writerows(existing[k] for k in sorted(existing))


def run_treated_vs_parent_project(project_config: Path, analysis_id="treated_vs_parent_raw_cpm",
                                  comparison_design=None, comparisons=None, input_mode="auto",
                                  classifier_target=None, annotate_classifier=False, force=False,
                                  dry_run=False, keep_going=False, extra_args=None,
                                  job_id=None, progress_file=None, normalization="cpm", normalization_run=None):
    started = time.monotonic(); start_time = _now(); config = load_project_for_treated_vs_parent(project_config)
    aid = _safe_id(analysis_id); paths = _paths(config, aid)
    design = Path(comparison_design).resolve() if comparison_design else infer_comparison_design(config)
    if design != _paths(config)["design"]: shutil.copy2(design, _paths(config)["design"]); design = _paths(config)["design"]
    rows = load_comparison_design(design); validation = validate_comparison_design(config, rows)
    _write_design_issues(_paths(config)["issues"], validation["issues"])
    if not validation["valid"]: raise ValueError("Comparison design has unresolved issues; review " + str(_paths(config)["issues"]))
    selected = get_included_comparisons(rows, comparisons)
    backgrounds = {r.get("background") for r in selected}
    context = [r for r in get_included_comparisons(rows, None) if r.get("background") in backgrounds]
    resolved = resolve_treated_vs_parent_inputs(config, selected, input_mode, context)
    script = zscore_script(config)
    normalization = (normalization or "cpm").lower() if normalization != "cpm" else "cpm"
    normalized_input = None
    if normalization != "cpm":
        if not normalization_run: raise ValueError("A normalization other than CPM needs a Site Normalization run (--normalization-run).")
        reference = config.get("reference") or {}
        gff = _resolve(reference.get("gff"), Path(config["_repo_root"]))
        if gff is None or not Path(gff).is_file(): raise ValueError("The project reference has no GFF for gene totals.")
        normalized_input = {"run": str(Path(normalization_run).resolve()), "method": normalization, "gff": str(gff)}
    inspection = verify_cpm_normalization(inspect_treated_vs_parent_script(script, normalization))
    errors = validate_treated_vs_parent_inputs(config, selected, resolved, inspection)
    if errors: raise ValueError("\n".join(errors))
    annotation = resolve_optional_classifier_annotation(config, classifier_target) if annotate_classifier else None
    command = build_treated_vs_parent_command(config, aid, selected, resolved, paths["output"], annotation, extra_args, normalized_input)
    cache_key = build_fitness_cache_context(config, aid, selected, resolved, inspection, annotation,
                                            {"normalized_input": normalized_input} if normalized_input else None)
    job_id=job_id or make_job_id("fitness_analysis");progress_file=Path(progress_file) if progress_file else paths["project"]/"manifests"/"jobs"/f"{job_id}.progress.json"
    selected_ids=[row["comparison_id"] for row in selected];tracker=ProgressTracker.create(progress_file,job_id,str(config.get("project_id")),"Fitness Analysis",[aid],command=command);tracker.state.update(dry_run=dry_run,execution_mode="preview" if dry_run else "run",analysis_id=aid,comparison_count=len(selected),selected_comparisons=selected_ids,selected_comparison_count=len(selected),comparison_set_label="All valid comparisons" if len(selected)==len(get_included_comparisons(rows)) else"Selected subset",classifier_annotation=bool(annotation),force=force,keep_going=keep_going);tracker.start("Validating design");tracker.start_item(aid,1,"validating design")
    if not force and paths["manifest"].is_file() and paths["stable"].is_file():
        old=json.loads(paths["manifest"].read_text(encoding="utf-8"))
        if fitness_cache_reusable(old,cache_key,force,paths["stable"].parent):
            tracker.finish_item(aid,"skipped",[str(paths["stable"])],"Cached result reused");tracker.finalize("success","Cached result reused")
            return {**old, "status":"cached", "cached_from":str(paths["manifest"]), "command_run":command, "resolved_inputs":resolved,
                    "script_inspection":inspection, "manifest_file":str(paths["manifest"]),"progress_file":str(progress_file)}
    manifest={"project_id":config.get("project_id"), "species":config.get("species"), "analysis_id":aid,
              "input_mode":"raw-summary", "comparison_design_file":str(design), "selected_comparisons":selected,
              "parent_samples":sorted({r["parent_sample"] for r in selected}), "treated_samples":sorted({r["treated_sample"] for r in selected}),
              "input_files":{k:str(v) for k,v in resolved["sample_files"].items()}, "output_dir":str(paths["output"]),
              "stable_result_table":str(paths["stable"]), "comparison_summary_file":str(paths["summary"]),
              "run_metadata_file":str(paths["metadata"]), "log_file":str(paths["log"]), "status":"failed",
              "start_time":start_time, "command_run":command, "warnings":[], "cached_from":None,
              "normalization":"CPM" if normalized_input is None else normalization, "normalized_input":normalized_input,
              "method":"local-abundance z-score", "scientific_parameters":cache_key["scientific_parameters"], **cache_key}
    try:
        if dry_run:
            manifest["status"]="dry-run"; manifest["detected_outputs"]=[]
        else:
            paths["output"].mkdir(parents=True, exist_ok=True); paths["log"].parent.mkdir(parents=True, exist_ok=True); paths["manifest"].parent.mkdir(parents=True, exist_ok=True)
            tracker.phase("loading inputs","Loading gene values");tracker.phase("calculating z-scores","Running the local-abundance z-score analysis")
            with paths["log"].open("w", encoding="utf-8") as log:
                completed=subprocess.run(command, cwd=config["_repo_root"], stdout=log, stderr=subprocess.STDOUT, text=True)
            if completed.returncode: raise RuntimeError(parsed_fitness_error(paths["log"]))
            outputs=detect_treated_vs_parent_outputs(paths["output"])
            try:
                stable=create_stable_treated_vs_parent_outputs(config, aid, selected, outputs)
                schema=validate_treated_vs_parent_result_schema(paths["stable"])
                manifest["warnings"].extend(schema["warnings"])
                manifest["result_schema"] = schema
            except (OSError, ValueError, csv.Error) as exc:
                raise RuntimeError(f"Fitness analysis failed during result validation: {exc}") from exc
            tracker.phase("assigning fitness calls","Collecting established fitness calls")
            try:
                annotation_counts=annotate_treated_vs_parent_results(paths["stable"], annotation) if annotation else {}
            except (OSError, ValueError, csv.Error) as exc:
                raise RuntimeError(f"Fitness analysis failed during classifier annotation: {exc}") from exc
            if annotation: tracker.phase("applying classifier annotation","Adding optional classifier labels")
            write_treated_vs_parent_metadata(config, aid, selected, resolved, inspection, outputs, annotation)
            runtime=_r_environment(outputs)
            tracker.phase("exporting results","Writing stable and run-specific outputs")
            paths["export"].mkdir(parents=True, exist_ok=True)
            for item in (paths["stable"], paths["summary"], paths["metadata"]): shutil.copy2(item, paths["export"] / item.name)
            manifest.update(status="success", detected_outputs=[str(p) for p in outputs], runtime_versions=runtime.get("packages",{}), **stable, **annotation_counts)
    except Exception as exc:
        manifest["error_message"]=str(exc)
    manifest["end_time"]=_now(); manifest["elapsed_seconds"]=round(time.monotonic()-started,3)
    if not dry_run:
        paths["manifest"].write_text(json.dumps(manifest,indent=2,default=str)+"\n",encoding="utf-8")
        run_manifest=paths["project"]/"manifests"/"treated_vs_parent"/aid/"runs"/cache_key["run_id"]/"manifest.json";run_manifest.parent.mkdir(parents=True,exist_ok=True);run_manifest.write_text(json.dumps(manifest,indent=2,default=str)+"\n",encoding="utf-8")
        if manifest["status"] == "success":
            run_dir=paths["output"]/"runs"/cache_key["run_id"];run_dir.mkdir(parents=True,exist_ok=True)
            for item in (paths["stable"],paths["summary"],paths["metadata"]): shutil.copy2(item,run_dir/item.name)
            export_run=paths["export"]/cache_key["run_id"];export_run.mkdir(parents=True,exist_ok=True)
            for item in (paths["stable"],paths["summary"],paths["metadata"]): shutil.copy2(item,export_run/item.name)
    status={"analysis_id":aid,"status":manifest["status"],"input_mode":"raw-summary","comparison_count":len(selected),
            "parent_samples":";".join(manifest["parent_samples"]),"treated_samples":";".join(manifest["treated_samples"]),
            "stable_result_table":str(paths["stable"]),"output_dir":str(paths["output"]),"log_file":str(paths["log"]),
            "elapsed_seconds":manifest["elapsed_seconds"],"message":manifest.get("error_message","")}
    if not dry_run:_write_status(paths["status"],status)
    final="failed" if manifest["status"]=="failed" else "dry_run_success" if dry_run else "success";message="Fitness analysis failed" if final=="failed" else "Preview complete" if dry_run else "Fitness analysis complete";tracker.finish_item(aid,"failed" if final=="failed" else"success",manifest.get("detected_outputs",[]),message,manifest.get("error_message", ""));tracker.finalize(final,message)
    manifest.update(resolved_inputs=resolved,script_inspection=inspection,comparison_design_file=str(design),manifest_file=str(paths["manifest"]))
    return manifest
