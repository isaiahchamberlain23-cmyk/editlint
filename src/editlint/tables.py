"""Loading and verifying coefficient tables.

The original design said: a check whose table is missing reports n/a rather
than guessing. That left one hole, which the README named out loud — the
manifest's `installed: true` flag was taken on trust, so flipping it without
supplying data would make the tool produce scores from nothing.

This module closes it. A table counts as installed only if it loads, matches
its declared shape (row count, key pattern, value range) and matches its
recorded checksum. Anything else is a verification failure, which is reported
in the same place as a missing table and gates the check exactly the same way.

The *values* in these tables come from the cited papers. The *procedures* that
consume them are implemented in scoring.py from the published method
descriptions. Nothing is shipped populated — `scripts/fetch_tables.py` obtains
each table from a documented source and records its provenance.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional


@dataclass(frozen=True)
class TableSpec:
    """What a valid table of this kind must look like."""

    id: str
    filename: str
    sections: tuple[str, ...]
    expect_rows: Optional[int]
    key_pattern: Optional[str]
    value_range: tuple[float, float]
    citation: str
    note: str = ""


SPECS: dict[str, TableSpec] = {
    "table:cfd@doench2016": TableSpec(
        id="table:cfd@doench2016",
        filename="cfd.json",
        sections=("mismatch", "pam"),
        expect_rows=256,                     # 240 mismatch + 16 PAM
        key_pattern=r"^[ACGT]{2}([1-9]|1[0-9]|20)$|^[ACGT]{2}$",
        value_range=(0.0, 1.0),
        citation="Doench et al. 2016, Nat Biotechnol 34:184-191",
        note="240 mismatch penalties (4 guide bases x 4 off-target bases minus "
             "matches, over 20 positions) and 16 PAM penalties",
    ),
    "table:mit@hsu2013": TableSpec(
        id="table:mit@hsu2013",
        filename="mit.json",
        sections=("weights",),
        expect_rows=20,
        key_pattern=None,
        value_range=(0.0, 1.0),
        citation="Hsu et al. 2013, Nat Biotechnol 31:827-832",
        note="one positional weight per protospacer position",
    ),
    "table:ontarget@doench2014": TableSpec(
        id="table:ontarget@doench2014",
        filename="ruleset1.json",
        sections=("terms",),
        expect_rows=None,
        key_pattern=None,
        value_range=(-5.0, 5.0),
        citation="Doench et al. 2014, Nat Biotechnol 32:1262-1267, Suppl. Table 7",
        note="intercept, two GC terms, and position-specific single- and "
             "dinucleotide weights over the 30-mer context",
    ),
    "table:mh_pattern@bae2014": TableSpec(
        id="table:mh_pattern@bae2014",
        filename="mh_pattern.json",
        sections=("length_weight", "gc_weight", "scale"),
        expect_rows=None,
        key_pattern=None,
        value_range=(0.0, 1000.0),
        citation="Bae et al. 2014, Nat Methods 11:705-706",
        note="formula constants, not a fitted table: the exponential decay "
             "constant, the GC weighting and the scale factor",
    ),
}


@dataclass
class LoadedTable:
    spec: TableSpec
    path: Optional[Path] = None
    data: dict[str, Any] = field(default_factory=dict)
    sha256: Optional[str] = None
    rows: int = 0
    ok: bool = False
    problem: Optional[str] = None
    provenance: dict[str, Any] = field(default_factory=dict)

    def section(self, name: str) -> Any:
        return self.data.get(name)


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _count_rows(spec: TableSpec, data: dict) -> int:
    total = 0
    for name in spec.sections:
        value = data.get(name)
        if isinstance(value, dict):
            total += len(value)
        elif isinstance(value, list):
            total += len(value)
        elif value is not None:
            total += 1
    return total


def _iter_values(spec: TableSpec, data: dict):
    for name in spec.sections:
        value = data.get(name)
        if isinstance(value, dict):
            for k, v in value.items():
                yield name, k, v
        elif isinstance(value, list):
            for i, v in enumerate(value):
                yield name, str(i), v
        elif value is not None:
            yield name, name, value


def load(spec: TableSpec, path: Path,
         expect_sha256: Optional[str] = None) -> LoadedTable:
    """Load and verify one table. Never raises; failures come back as problems."""
    out = LoadedTable(spec=spec, path=path)

    if not path.exists():
        out.problem = "file not found"
        return out

    try:
        blob = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        out.problem = f"unreadable: {exc}"
        return out
    if not isinstance(blob, dict):
        out.problem = "top level must be an object"
        return out

    out.data = blob
    out.provenance = blob.get("provenance") or {}
    out.sha256 = sha256_of(path)

    if expect_sha256 and out.sha256 != expect_sha256:
        out.problem = (f"checksum mismatch: manifest expects "
                       f"{expect_sha256[:12]}..., file is {out.sha256[:12]}...")
        return out

    missing = [s for s in spec.sections if blob.get(s) is None]
    if missing:
        out.problem = f"missing section(s): {', '.join(missing)}"
        return out

    out.rows = _count_rows(spec, blob)
    if spec.expect_rows is not None and out.rows != spec.expect_rows:
        out.problem = (f"expected {spec.expect_rows} rows, found {out.rows}; "
                       "a partially transcribed table silently degrades every "
                       "score computed from it")
        return out

    lo, hi = spec.value_range
    pattern = re.compile(spec.key_pattern) if spec.key_pattern else None
    for section, key, value in _iter_values(spec, blob):
        if isinstance(value, list):           # e.g. ruleset1 term triples
            continue
        if not isinstance(value, (int, float)):
            out.problem = f"{section}[{key}] is not a number"
            return out
        if not lo <= float(value) <= hi:
            out.problem = f"{section}[{key}] = {value} outside [{lo}, {hi}]"
            return out
        if pattern and isinstance(blob.get(section), dict) and not pattern.match(key):
            out.problem = f"{section} key {key!r} does not match the expected form"
            return out

    # kind-specific structural checks
    problem = _structural(spec, blob)
    if problem:
        out.problem = problem
        return out

    out.ok = True
    return out


def _structural(spec: TableSpec, blob: dict) -> Optional[str]:
    if spec.id == "table:cfd@doench2016":
        mm, pam = blob.get("mismatch") or {}, blob.get("pam") or {}
        if len(mm) != 240:
            return f"mismatch section must have 240 entries, found {len(mm)}"
        if len(pam) != 16:
            return f"pam section must have 16 entries, found {len(pam)}"
        for key in mm:
            if key[0] == key[1]:
                return (f"mismatch key {key!r} has identical bases; matches "
                        "carry no penalty and must not appear")
    elif spec.id == "table:mit@hsu2013":
        w = blob.get("weights")
        if not isinstance(w, list) or len(w) != 20:
            return "weights must be a list of 20 numbers"
    elif spec.id == "table:ontarget@doench2014":
        terms = blob.get("terms")
        if not isinstance(terms, list) or not terms:
            return "terms must be a non-empty list"
        for t in terms:
            if (not isinstance(t, list) or len(t) != 3
                    or not isinstance(t[0], int) or not isinstance(t[1], str)):
                return f"malformed term {t!r}; expected [position, motif, weight]"
        for name in ("intercept", "gc_low", "gc_high"):
            if not isinstance(blob.get(name), (int, float)):
                return f"missing numeric {name}"
    elif spec.id == "table:mh_pattern@bae2014":
        for name in ("length_weight", "gc_weight", "scale"):
            if not isinstance(blob.get(name), (int, float)):
                return f"missing numeric {name}"
        if blob["length_weight"] <= 0:
            return "length_weight must be positive"
    return None


def load_all(tables_dir: Path,
             manifest: Optional[dict[str, Any]] = None) -> dict[str, LoadedTable]:
    """Load every declared table. Tables the manifest does not mark installed
    are skipped without being treated as errors."""
    manifest = manifest or {}
    out: dict[str, LoadedTable] = {}
    for tid, spec in SPECS.items():
        entry = manifest.get(tid) or {}
        if not entry.get("installed"):
            continue
        path = Path(entry["path"]) if entry.get("path") else tables_dir / spec.filename
        if not path.is_absolute() and path.parts[0] == "data":
            # Manifest paths are repo-relative ("data/tables/cfd.json"). Drop
            # the leading component and rejoin onto the directory we were
            # handed, so this works in a checkout and in an installed wheel,
            # where the data lives at editlint/_data rather than <repo>/data.
            path = tables_dir.parent.joinpath(*path.parts[1:])
        out[tid] = load(spec, path, entry.get("sha256"))
    return out
