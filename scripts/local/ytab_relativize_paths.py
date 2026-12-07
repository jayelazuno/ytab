#!/usr/bin/env python3
"""Rewrite absolute paths in recorded results to repository-relative ones.

Runs recorded where their files were, and recorded it absolute. That is invisible until the same
results are read somewhere else -- a server, another checkout, a colleague's copy -- where the stored
prefix names a directory that does not exist. Readers now re-anchor such a path (ytab.core.stored_paths)
and writers record relative ones, but results produced before that still carry the machine that made
them, which is both unportable and a small privacy leak: a home directory names a person.

This rewrites those strings in place. Only a value that is an absolute path inside this repository is
touched, and only its prefix: the path still points at the same file, read from this repository. A path
outside the repository is left alone, because making it relative would change which file it names.

Dry run by default. Nothing is written until --apply.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SUFFIXES = (".json", ".yaml", ".yml")


def rewrite_json(path: Path, root: Path, apply: bool) -> int:
    """Replace the prefix where a JSON string value begins with it, leaving the file otherwise byte-identical.

    Parsing and re-dumping would reformat the whole file, which buries a two-line change in a diff of
    hundreds. Anchoring on the opening quote is both precise and non-destructive: it rewrites a value that
    IS a path under the repository, and not one merely containing it, such as a recorded command argument.
    """
    try:
        original = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return 0
    needle = '"' + str(root) + "/"
    count = original.count(needle)
    if count and apply:
        path.write_text(original.replace(needle, '"'), encoding="utf-8")
    return count


def rewrite_text(path: Path, root: Path, apply: bool) -> int:
    """YAML and anything else: a plain string replacement, since the prefix is unambiguous."""
    try:
        original = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return 0
    count = original.count(str(root) + "/")
    if count and apply:
        path.write_text(original.replace(str(root) + "/", ""), encoding="utf-8")
    return count



def protected_files(files: list[Path]) -> set[Path]:
    """Files whose checksum another manifest records, which must not be rewritten.

    A normalization stores sha256 of its catalogue's files so that a later run can prove the inputs did
    not change underneath it. Rewriting such a file -- even only its paths -- changes that checksum, and
    the next run correctly refuses the catalogue as altered. The only ways round that are to forge the
    recorded hash or to drop the check, so these files keep their absolute paths and are re-anchored on
    read instead.
    """
    protected: set[Path] = set()
    for path in files:
        if path.suffix != ".json":
            continue
        try:
            document = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if not isinstance(document, dict):
            continue
        hashes = document.get("source_hashes")
        if not isinstance(hashes, dict):
            continue
        base = stored_catalogue(document, path)
        protected.update((base/name).resolve() for name in hashes)
    return protected


def stored_catalogue(document: dict, manifest: Path) -> Path:
    """Where the hashed files sit: the recorded catalogue when it is here, else beside the manifest."""
    catalogue = Path(str(document.get("catalogue") or ""))
    if catalogue.is_dir():
        return catalogue
    for base in (manifest.parent, *list(manifest.parent.parents)[:4]):
        candidate = base/catalogue.name if catalogue.name else base
        if candidate.is_dir():
            return candidate
    return manifest.parent


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*", type=Path, default=[ROOT / "output"],
                    help="files or directories to rewrite (default: output/)")
    ap.add_argument("--root", type=Path, default=ROOT, help="repository root the paths are made relative to")
    ap.add_argument("--apply", action="store_true", help="write the changes; without it nothing is modified")
    a = ap.parse_args()

    root = a.root.resolve()
    files: list[Path] = []
    for target in a.paths:
        target = Path(target)
        target = target.resolve()      # a relative argument would break relative_to() when reporting
        files.extend(sorted(p for p in target.rglob("*") if p.suffix in SUFFIXES) if target.is_dir()
                     else [target])

    protected = protected_files(files)
    changed, total, skipped = 0, 0, 0
    for path in files:
        if path.resolve() in protected:
            skipped += 1
            continue
        n = rewrite_json(path, root, a.apply) if path.suffix == ".json" else rewrite_text(path, root, a.apply)
        if n:
            changed += 1; total += n
            try:
                shown = path.relative_to(root)
            except ValueError:
                shown = path               # outside the repository: report it as given
            print(f"{'rewrote' if a.apply else 'would rewrite'} {n:3d} in {shown}")
    print(f"\n{'rewrote' if a.apply else 'would rewrite'} {total} path(s) in {changed} file(s) of {len(files)} scanned")
    if skipped:
        print(f"{skipped} file(s) left alone: another manifest records their checksum")
    if not a.apply and changed:
        print("nothing was written; pass --apply")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
