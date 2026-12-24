"""Genomic annotation tracks, loaded and verified like the coefficient tables.

Currently one track: centromere and chromosome geometry, derived from the UCSC
cytoBand table. It is 12 KB and unlocks three checks, which makes it the best
value of any resource here.

Two design points worth stating.

**Coordinate systems.** UCSC cytoBand is 0-based half-open, like BED. This
module converts to 1-based inclusive at load time, because that is what
`model.Site` uses and because a silent off-by-one in centromere boundaries
would be invisible — every answer would still look plausible. The conversion
happens in exactly one place, below, and nowhere else.

**The track verifies its own assembly.** Chromosome lengths are derived from
the band table, and GRCh38's are known constants. An hg19 file has chr1 at
249,250,621 rather than 248,956,422, so feeding the wrong build is rejected
rather than silently shifting every centromere by a few hundred kilobases.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, Optional

from .tables import sha256_of

PRIMARY = tuple(f"chr{n}" for n in list(range(1, 23)) + ["X", "Y"])

# Chromosomes whose p-arm is short, gene-poor, and largely rDNA and satellite
# repeat. A guide there is usually a mistake rather than a design.
ACROCENTRIC = frozenset({"chr13", "chr14", "chr15", "chr21", "chr22"})

# GRCh38 primary assembly lengths, used to confirm the build. These are
# assembly constants, not fitted values.
BUILD_ANCHORS = {
    "GRCh38": {"chr1": 248956422, "chr2": 242193529, "chrX": 156040895},
    "GRCh37": {"chr1": 249250621, "chr2": 243199373, "chrX": 155270560},
}

Arm = Literal["p", "q", "centromere"]


@dataclass(frozen=True)
class ChromGeometry:
    """All 1-based inclusive."""

    chrom: str
    length: int
    cen_start: int
    cen_end: int
    p_arm_end: int

    @property
    def acrocentric(self) -> bool:
        return self.chrom in ACROCENTRIC


@dataclass
class CentromereTrack:
    build: str = ""
    chroms: dict[str, ChromGeometry] = field(default_factory=dict)
    path: Optional[Path] = None
    sha256: Optional[str] = None
    ok: bool = False
    problem: Optional[str] = None
    provenance: dict = field(default_factory=dict)

    # -- queries. Every one returns None for an unknown chromosome, so a
    # -- caller can distinguish "no" from "cannot say".

    def geometry(self, chrom: str) -> Optional[ChromGeometry]:
        return self.chroms.get(chrom)

    def length(self, chrom: str) -> Optional[int]:
        g = self.chroms.get(chrom)
        return g.length if g else None

    def arm(self, chrom: str, pos: int) -> Optional[Arm]:
        g = self.chroms.get(chrom)
        if g is None:
            return None
        if g.cen_start <= pos <= g.cen_end:
            return "centromere"
        return "p" if pos < g.cen_start else "q"

    def spans_centromere(self, chrom: str, a: int, b: int) -> Optional[bool]:
        """Does the interval between two positions contain centromeric sequence?"""
        g = self.chroms.get(chrom)
        if g is None:
            return None
        lo, hi = (a, b) if a <= b else (b, a)
        return lo <= g.cen_end and hi >= g.cen_start

    def in_acrocentric_p_arm(self, chrom: str, pos: int) -> Optional[bool]:
        g = self.chroms.get(chrom)
        if g is None:
            return None
        return g.acrocentric and pos < g.cen_start

    def out_of_bounds(self, chrom: str, pos: int) -> Optional[bool]:
        g = self.chroms.get(chrom)
        if g is None:
            return None
        return pos < 1 or pos > g.length


# --------------------------------------------------------------------------
# parsing UCSC cytoBand
# --------------------------------------------------------------------------

def parse_cytoband(lines) -> dict[str, dict]:
    """Derive per-chromosome geometry from cytoBand rows.

    Input rows are UCSC's: chrom, chromStart, chromEnd, name, gieStain, with
    0-based half-open coordinates. The centromere is the span covered by the
    two `acen` bands; the p/q boundary sits between them.

    Output is 1-BASED INCLUSIVE. This is the only place the conversion
    happens.
    """
    raw: dict[str, dict] = {}
    for line in lines:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 5:
            continue
        chrom, start_s, end_s, name, stain = parts[:5]
        if chrom not in PRIMARY:
            continue
        try:
            start, end = int(start_s), int(end_s)
        except ValueError:
            continue

        entry = raw.setdefault(chrom, {"length": 0, "cen_start": None,
                                       "cen_end": None, "p_arm_end": 0})
        entry["length"] = max(entry["length"], end)
        if name.startswith("p"):
            entry["p_arm_end"] = max(entry["p_arm_end"], end)
        if stain == "acen":
            cs, ce = entry["cen_start"], entry["cen_end"]
            entry["cen_start"] = start if cs is None else min(cs, start)
            entry["cen_end"] = end if ce is None else max(ce, end)

    out: dict[str, dict] = {}
    for chrom, e in raw.items():
        if e["cen_start"] is None:
            continue
        out[chrom] = {
            # 0-based half-open [start, end) -> 1-based inclusive [start+1, end]
            "length": e["length"],
            "cen_start": e["cen_start"] + 1,
            "cen_end": e["cen_end"],
            "p_arm_end": e["p_arm_end"],
        }
    return out


def detect_build(chroms: dict[str, dict]) -> Optional[str]:
    for build, anchors in BUILD_ANCHORS.items():
        if all(chroms.get(c, {}).get("length") == n for c, n in anchors.items()):
            return build
    return None


# --------------------------------------------------------------------------
# loading and verification
# --------------------------------------------------------------------------

def load_centromere(path: Path, expect_build: str = "GRCh38",
                    expect_sha256: Optional[str] = None) -> CentromereTrack:
    track = CentromereTrack(path=path)

    if not path.exists():
        track.problem = "file not found"
        return track
    try:
        blob = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        track.problem = f"unreadable: {exc}"
        return track

    track.sha256 = sha256_of(path)
    track.provenance = blob.get("provenance") or {}
    if expect_sha256 and track.sha256 != expect_sha256:
        track.problem = (f"checksum mismatch: manifest expects "
                         f"{expect_sha256[:12]}..., file is {track.sha256[:12]}...")
        return track

    raw = blob.get("chromosomes")
    if not isinstance(raw, dict) or not raw:
        track.problem = "missing or empty 'chromosomes' section"
        return track

    missing = [c for c in PRIMARY if c not in raw]
    if missing:
        track.problem = (f"{len(missing)} primary chromosome(s) absent "
                         f"({', '.join(missing[:4])}...); an incomplete track "
                         "would report 'no centromere' for them, which is "
                         "indistinguishable from a real answer")
        return track

    build = blob.get("build") or detect_build(raw)
    actual = detect_build(raw)
    if actual is None:
        track.problem = ("chromosome lengths match no known assembly; refusing "
                         "to guess which build these coordinates are in")
        return track
    if actual != expect_build:
        track.problem = (f"this track is {actual}, but {expect_build} was "
                         f"expected; centromere positions differ between "
                         "assemblies by hundreds of kilobases")
        return track

    for chrom in PRIMARY:
        e = raw[chrom]
        try:
            length = int(e["length"])
            cs, ce, pa = int(e["cen_start"]), int(e["cen_end"]), int(e["p_arm_end"])
        except (KeyError, TypeError, ValueError):
            track.problem = f"{chrom}: malformed geometry {e!r}"
            return track
        if not 0 < cs <= ce <= length:
            track.problem = (f"{chrom}: implausible centromere {cs}-{ce} "
                             f"on a {length} bp chromosome")
            return track
        if not cs <= pa <= ce:
            track.problem = (f"{chrom}: p-arm ends at {pa}, outside the "
                             f"centromere span {cs}-{ce}; the p/q boundary "
                             "must lie between the two acen bands")
            return track
        track.chroms[chrom] = ChromGeometry(chrom, length, cs, ce, pa)

    track.build = build or actual
    track.ok = True
    return track
