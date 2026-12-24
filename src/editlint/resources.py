"""Resource registry and provenance gating.

The design rule this module enforces:

    A check that cannot get its inputs reports NA. It never guesses, and it
    never silently disappears from the report.

Without this, a linter built on published coefficient tables degrades into a
confident-sounding random number generator the moment a table is missing or
half-populated. Every score the engine emits is traceable to either (a) the
submitted input, (b) a named table at a named version, or (c) a default the
user can see and change.

Tables are NOT shipped populated. The coefficient values live in the
supplementary data of the papers cited below; `data/tables/README.md` explains
how to extract each one. A table file that fails its declared self-test
(checksum + row count) counts as not installed.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

def _find_data_dir() -> Path:
    """Locate the directory holding resources.json, tables/ and tracks/.

    Two layouts, and the difference only shows up after `pip install`:

      checkout    <repo>/src/editlint/resources.py  ->  <repo>/data
      installed   <site-packages>/editlint/...      ->  <site-packages>/editlint/_data

    The installed layout is checked first because it is unambiguous: the wheel
    puts the shipped tables under `_data`, so if that directory is present it
    is the right answer. Walking up two levels, which is correct in a checkout,
    lands on site-packages' parent when installed — a directory that exists but
    holds no data, so every table would silently report as missing.
    """
    here = Path(__file__).resolve()
    packaged = here.parent / "_data"
    if packaged.is_dir():
        return packaged
    return here.parents[2] / "data"


DATA_DIR = _find_data_dir()


def resolve_data_path(path: Path) -> Path:
    """Resolve a manifest path against whichever layout is in play.

    Manifest paths are written repo-relative (`data/tables/cfd.json`) because
    that is what a contributor sees and what `fetch_tables.py` writes. An
    installed package has no repo root, so a leading `data` component is
    dropped and the remainder joined onto DATA_DIR. In a checkout that is a
    round trip; installed, it maps into `_data`.
    """
    if path.is_absolute():
        return path
    if path.parts and path.parts[0] == "data":
        return DATA_DIR.joinpath(*path.parts[1:])
    return DATA_DIR.parent / path

# The committed manifest claims nothing is installed, and that is the point:
# a fresh clone must not assert the presence of data it does not carry. What
# a local `fetch_tables.py` run installs is recorded in the overlay, which is
# git-ignored alongside the table files themselves.
MANIFEST = DATA_DIR / "resources.json"
MANIFEST_LOCAL = DATA_DIR / "resources.local.json"


@dataclass(frozen=True)
class Resource:
    id: str                  # "table:cfd@doench2016"
    kind: str                # table | db | assumption
    purpose: str             # short phrase used in the "NOT CHECKED" footer
    citation: str
    install: str             # how to obtain it
    installed: bool = False
    path: Optional[str] = None
    rows: Optional[int] = None
    note: str = ""


# Everything the engine would like to have. Shipped uninstalled.
DECLARED: list[Resource] = [
    Resource(
        "table:cfd@doench2016", "table", "CFD-weighted off-target specificity",
        "Doench et al. 2016, Nat Biotechnol 34:184-191, Supplementary Table 19",
        "extract the per-position mismatch and PAM penalty tables into "
        "data/tables/cfd.json (schema: cfd.schema.json)",
        note="product of per-position penalties; pure arithmetic once the table exists",
    ),
    Resource(
        "table:mit@hsu2013", "table", "MIT specificity score",
        "Hsu et al. 2013, Nat Biotechnol 31:827-832",
        "transcribe the position weight vector W into data/tables/mit.json",
        note="closed-form; needs the 20-element weight vector",
    ),
    Resource(
        "table:ontarget@doench2014", "table", "on-target cleavage efficiency",
        "Doench et al. 2014, Nat Biotechnol 32:1262-1267, Supplementary Table 7",
        "transcribe the position-specific nucleotide weights into "
        "data/tables/ruleset1.json",
        note="a linear model: intercept plus per-position nucleotide weights. "
             "This is why 'no training required' is not a limitation - the "
             "published model IS arithmetic.",
    ),
    Resource(
        "table:mh_pattern@bae2014", "table", "weighted out-of-frame score",
        "Bae et al. 2014, Nat Methods 11:705-706",
        "transcribe the microhomology pattern scoring formula constants into "
        "data/tables/mh_pattern.json",
        note="the enumeration of microhomology patterns is implemented and runs "
             "without this table; only the WEIGHTED score needs it",
    ),
    Resource(
        "db:genome@GRCh38", "db", "target context and alternative guide search",
        "GRCh38/hg38 primary assembly",
        "point data/resources.json at a .fa/.2bit; or pass sequence inline per guide",
    ),
    Resource(
        "db:genes@gencode", "db", "genes in interval, off-target annotation, exon position",
        "GENCODE basic annotation GTF",
        "point data/resources.json at a GTF and build the interval index",
    ),
    Resource(
        "db:centromere@GRCh38", "db", "centromere and acrocentric arm crossing",
        "UCSC cytoBand / centromere track for GRCh38",
        "download cytoBand.txt.gz into data/tracks/",
        note="cheap and small; the highest-value db resource relative to its size",
    ),
    Resource(
        "db:atac@cell-line", "db", "chromatin accessibility at target",
        "ENCODE ATAC-seq or DNase narrowPeak for the stated cell line",
        "drop a narrowPeak/bigWig per cell line into data/tracks/atac/<cell_line>/",
    ),
    Resource(
        "db:karyotype@cellosaurus", "db", "cell-line ploidy and copy number at target",
        "Cellosaurus / CCLE copy-number data",
        "drop a per-cell-line CNV table into data/tracks/cnv/",
        note="matters more than people expect: a guide in an amplified region "
             "needs more cutting events for a complete knockout",
    ),
    Resource(
        "db:essential@depmap", "db", "co-essential knockout and fitness collapse",
        "DepMap common-essential gene list",
        "drop the common-essentials CSV into data/tracks/",
    ),
    Resource(
        "assumption:watchlist", "assumption", "protected-locus off-target screen",
        "built-in short list of commonly monitored tumour suppressors and oncogenes",
        "edit data/resources.json -> assumptions.watchlist",
        installed=True,
        note="NOT a curated clinical list. A placeholder so the check is "
             "demonstrable; replace it for anything beyond exploratory work.",
    ),
    Resource(
        "assumption:rates", "assumption", "per-pair rearrangement rate",
        "user-set; no measured default is supplied",
        "edit data/resources.json -> assumptions.rates",
        installed=True,
        note="the engine reports DSB pair COUNTS, which are exact, and refuses "
             "to convert them into an expected rearrangement frequency unless "
             "you supply a rate you are willing to defend",
    ),
]


DEFAULT_ASSUMPTIONS: dict = {
    "watchlist": [
        "TP53", "MYC", "BCL2", "BCL6", "CDKN2A", "RB1", "PTEN", "APC", "NF1",
        "BRCA1", "BRCA2", "EGFR", "KRAS", "NRAS", "ABL1", "KMT2A", "LMO2",
        "CCND1", "MECOM", "TET2", "ASXL1", "STAG2", "NOTCH1", "PIM1",
    ],
    "rates": {"per_pair_rearrangement": None},
    "gc_window": [30, 80],
    "homopolymer_max": 4,
    "seed_len": 12,
    "array_repeat_max": 11,
    "shared_locus_bp": 100,
    "offtarget_mismatch_ceiling": 3,
    "oof_floor": 50,
    # Compute CFD / MIT / Rule Set 1 for an editor that shares SpCas9's
    # targeting grammar but is a different protein. Off by default: the
    # weights were measured on SpCas9 and extrapolating them is a choice the
    # user should make deliberately, not a default they inherit.
    "allow_extrapolated_scores": False,
}


@dataclass
class Registry:
    resources: dict[str, Resource] = field(default_factory=dict)
    assumptions: dict = field(default_factory=lambda: dict(DEFAULT_ASSUMPTIONS))
    source: Optional[str] = None
    tables: dict = field(default_factory=dict)          # id -> LoadedTable
    tracks: dict = field(default_factory=dict)          # id -> track object
    verification_problems: dict = field(default_factory=dict)

    # -- construction ----------------------------------------------------

    @classmethod
    def load(cls, manifest: Optional[Path] = None) -> "Registry":
        reg = cls(resources={r.id: r for r in DECLARED})
        path = manifest or MANIFEST
        layers = [path]
        if manifest is None and MANIFEST_LOCAL.exists():
            layers.append(MANIFEST_LOCAL)

        raw_resources: dict = {}
        sources: list[str] = []
        for layer in layers:
            if not layer.exists():
                continue
            try:
                blob = json.loads(layer.read_text(encoding="utf-8"))
            except json.JSONDecodeError as exc:
                raise ValueError(f"{layer} is not valid JSON: {exc}") from exc
            sources.append(str(layer))
            raw_resources.update(blob.get("resources") or {})
            reg.assumptions.update(blob.get("assumptions") or {})

        if sources:
            reg.source = " + ".join(sources)
            for rid, over in raw_resources.items():
                base = reg.resources.get(rid)
                if base is None:
                    continue
                reg.resources[rid] = Resource(
                    id=base.id, kind=base.kind, purpose=base.purpose,
                    citation=base.citation, install=base.install,
                    installed=bool(over.get("installed", False)),
                    path=over.get("path"), rows=over.get("rows"),
                    note=over.get("note") or base.note,
                )

        reg._verify_tables(raw_resources)
        reg._verify_tracks(raw_resources)
        return reg

    def _demote(self, rid: str, problem: str) -> None:
        """Record a verification failure and strip the installed claim."""
        self.verification_problems[rid] = problem or "unknown problem"
        base = self.resources.get(rid)
        if base is not None:
            self.resources[rid] = Resource(
                id=base.id, kind=base.kind, purpose=base.purpose,
                citation=base.citation, install=base.install,
                installed=False, path=base.path, rows=None,
                note=f"VERIFICATION FAILED: {problem}",
            )

    def _promote(self, rid: str, path, rows: Optional[int]) -> None:
        base = self.resources.get(rid)
        if base is not None:
            self.resources[rid] = Resource(
                id=base.id, kind=base.kind, purpose=base.purpose,
                citation=base.citation, install=base.install,
                installed=True, path=str(path), rows=rows, note=base.note,
            )

    def _verify_tracks(self, raw_resources: dict) -> None:
        """Load and verify annotation tracks, on the same terms as tables."""
        from . import genes as genes_mod
        from . import tracks as tracks_mod

        loaders = (
            ("db:centromere@GRCh38", "data/tracks/centromere.GRCh38.json",
             tracks_mod.load_centromere, lambda t: len(t.chroms)),
            ("db:genes@gencode", "data/tracks/genes.GRCh38.json",
             genes_mod.load, lambda t: t.gene_count),
        )

        for rid, default_path, loader, count in loaders:
            entry = raw_resources.get(rid) or {}
            if not entry.get("installed"):
                continue
            path = resolve_data_path(Path(entry.get("path") or default_path))

            loaded = loader(path, "GRCh38", entry.get("sha256"))
            if loaded.ok:
                self.tracks[rid] = loaded
                self._promote(rid, loaded.path, count(loaded))
            else:
                self._demote(rid, loaded.problem or "unknown problem")

    def centromere(self):
        """The verified centromere track, or None. Callers must handle None."""
        return self.tracks.get("db:centromere@GRCh38")

    def genes(self):
        """The verified gene index, or None. Callers must handle None."""
        return self.tracks.get("db:genes@gencode")

    def _verify_tables(self, raw_resources: dict) -> None:
        """Load every table the manifest claims, and demote the ones that fail.

        The manifest is a claim, not evidence. A table that does not load,
        does not match its declared shape, or does not match its recorded
        checksum is treated exactly like a missing one: the checks that need
        it report n/a, and the reason is rendered. Without this step the
        `installed` flag would be taken on trust, which is the one way this
        tool could be made to produce scores from data that is not there.
        """
        from . import tables as tables_mod  # local import: tables imports nothing from here

        self.tables = tables_mod.load_all(DATA_DIR / "tables", raw_resources)
        for tid, loaded in self.tables.items():
            if loaded.ok:
                self._promote(tid, loaded.path, loaded.rows)
            else:
                self._demote(tid, loaded.problem or "unknown problem")

    # -- gating ----------------------------------------------------------

    def have(self, *ids: str) -> bool:
        for i in ids:
            r = self.resources.get(i)
            if not r or not r.installed:
                return False
            loaded = self.tables.get(i)
            if loaded is not None and not loaded.ok:
                return False
        return True

    def missing(self, *ids: str) -> list[str]:
        return [i for i in ids if not self.have(i)]

    def table(self, tid: str):
        """The verified table, or None. Callers must handle None."""
        loaded = self.tables.get(tid)
        return loaded if (loaded is not None and loaded.ok) else None

    def purpose(self, rid: str) -> str:
        r = self.resources.get(rid)
        return r.purpose if r else rid

    def describe_missing(self, ids: list[str]) -> str:
        """One-line reason for an NA finding."""
        parts = []
        for rid in ids:
            r = self.resources.get(rid)
            parts.append(f"{rid} not installed" if r else f"{rid} unknown")
        return "; ".join(parts)

    def assumption(self, key: str, default=None):
        return self.assumptions.get(key, DEFAULT_ASSUMPTIONS.get(key, default))

    # -- reporting -------------------------------------------------------

    def installed_summary(self) -> list[str]:
        out = []
        for r in self.resources.values():
            if r.installed and r.kind != "assumption":
                out.append(f"{r.id}" + (f" ({r.rows} rows)" if r.rows else ""))
        return out

    def resource_rows(self) -> list[dict]:
        """Flat rows for rendering. Not to be confused with `table(id)`, which
        returns one loaded coefficient table."""
        return [
            {
                "id": r.id, "kind": r.kind, "installed": r.installed,
                "purpose": r.purpose, "citation": r.citation,
                "install": r.install, "note": r.note, "path": r.path,
                "rows": r.rows,
            }
            for r in self.resources.values()
        ]
