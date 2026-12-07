"""Reading a path that another machine wrote.

Runs record where their inputs and outputs were, and they record them absolute. That is fine while a
run is only ever read back on the machine that made it, and wrong as soon as it is not: a project
cloned to a server, a results tree copied between checkouts, or a colleague opening a shared run all
see a path naming a directory that does not exist for them. The stored prefix is the part that does
not travel; the tail -- where the file sits inside its own run -- is the part that does.

`stored_path` keeps the stored value when it resolves, and otherwise re-anchors its longest trailing
part under somewhere the caller knows is real. When nothing matches it returns the stored value
unchanged, so the caller's own "not found" error still names what was looked for rather than a guess.

Writers should prefer `relative_to_root`, which records a path relative to the repository instead, so
that nothing needs re-anchoring next time.
"""
from __future__ import annotations

from pathlib import Path

MAX_BASES = 6          # how far up from a base to look; a run is never deeper than this inside a tree


def relative_to_root(path, root) -> str:
    """The path as a repository-relative string when it lies inside `root`, else unchanged.

    Use when writing a manifest: a relative path is readable from any checkout, so it survives being
    copied to a server without needing to be re-anchored at all.
    """
    try:
        return Path(path).resolve().relative_to(Path(root).resolve()).as_posix()
    except (ValueError, OSError):
        return str(path)


def stored_path(value, *bases, marker: str | None = None) -> Path:
    """Resolve a path read from a file, re-anchoring it under `bases` when the stored one is not there.

    `marker` is a file name a candidate directory must contain, which keeps a short tail such as
    "matrix" from matching some unrelated directory of the same name.
    """
    if not str(value or "").strip():
        return Path("")        # nothing was recorded; a base would otherwise be returned as if it were the value
    stored = Path(value)
    if _ok(stored, marker):
        return stored.resolve()
    for base in _candidate_bases(bases):
        # Relative values resolve directly; this also covers a path already written repo-relative.
        candidate = base/stored
        if _ok(candidate, marker):
            return candidate.resolve()
    parts = stored.parts
    for size in range(len(parts), 0, -1):          # longest tail first: the most specific match wins
        tail = Path(*parts[-size:])
        for base in _candidate_bases(bases):
            candidate = base/tail
            if _ok(candidate, marker):
                return candidate.resolve()
    return stored


def _candidate_bases(bases) -> list[Path]:
    out: list[Path] = []
    for base in bases:
        if base is None:
            continue
        base = Path(base).resolve()
        for p in (base, *list(base.parents)[:MAX_BASES]):
            if p not in out:
                out.append(p)
    return out


def _ok(path: Path, marker: str | None) -> bool:
    if not str(path) or str(path) == ".":
        return False
    return (path/marker).is_file() if marker else path.exists()
