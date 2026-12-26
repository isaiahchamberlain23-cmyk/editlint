"""Propose replacement guides by scanning a locus for PAM sites.

This is the "design" half of the problem, and it is a window scan: find every
PAM in the supplied sequence, read off the adjacent protospacer, apply the
arithmetic-only hygiene checks, and rank by how far the new cut site moves away
from whatever it was conflicting with.

What this deliberately does NOT do is claim a candidate is specific. Guide
specificity requires a genome-wide search. Every candidate is returned with an
explicit "off-target search still required" flag, because a ranked list looks
authoritative and that impression needs to be actively defeated.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

from . import editors
from .ctx import gc_percent, longest_run, revcomp
from .model import fmt_distance


@dataclass
class Candidate:
    spacer: str
    pam: str
    strand: str
    offset: int                 # index of the protospacer 5' end within the locus
    cut_offset: int             # index of the cut within the locus
    gc: float
    issues: list[str] = field(default_factory=list)
    distance_from: dict[str, int] = field(default_factory=dict)
    rank_score: float = 0.0

    def to_dict(self) -> dict:
        return {
            "spacer": self.spacer, "pam": self.pam, "strand": self.strand,
            "locus_offset": self.offset, "cut_locus_offset": self.cut_offset,
            "gc_percent": round(self.gc, 1),
            "issues": self.issues,
            "distance_from": self.distance_from,
            "offtarget_search_required": True,
        }


def _iupac_scan(seq: str, motif: str) -> list[int]:
    from .editors import _IUPAC  # noqa: PLC0415 - local to keep the table private

    out = []
    n, m = len(seq), len(motif)
    for i in range(n - m + 1):
        if all(seq[i + j] in _IUPAC.get(motif[j], "") for j in range(m)):
            out.append(i)
    return out


def scan(locus: str, editor_name: str = "SpCas9",
         avoid: Optional[dict[str, int]] = None,
         max_candidates: int = 8) -> tuple[list[Candidate], list[str]]:
    """Find candidate guides in `locus` (plus-strand sequence).

    `avoid` maps a label to an offset within the locus that the new cut should
    move away from - typically the cut site of a conflicting guide.
    Returns (candidates, notes).
    """
    ed = editors.get(editor_name)
    notes: list[str] = []
    seq = "".join(c for c in locus.upper() if c in "ACGTN")
    if len(seq) != len(locus.strip()):
        notes.append("non-ACGTN characters were stripped from the locus")
    if ed.lesion == "none":
        notes.append(f"{ed.name} makes no lesion; candidates are binding sites only")

    L = ed.spacer_default
    out: list[Candidate] = []

    for strand in ("+", "-"):
        work = seq if strand == "+" else revcomp(seq)
        for pam_at in _iupac_scan(work, ed.pam):
            if ed.pam_side == "3prime":
                start = pam_at - L
                if start < 0:
                    continue
                spacer = work[start:pam_at]
            else:
                start = pam_at + len(ed.pam)
                if start + L > len(work):
                    continue
                spacer = work[start:start + L]
            if len(spacer) != L or "N" in spacer:
                continue

            cut_local = (start + (ed.cut_offset or L)) if ed.cut_offset else start + L
            if strand == "+":
                offset, cut = start, cut_local
            else:
                offset = len(work) - (start + L)
                cut = len(work) - cut_local

            gc = gc_percent(spacer)
            issues = []
            if "TTTT" in spacer:
                issues.append("Pol III terminator (TTTT)")
            if not 30 <= gc <= 80:
                issues.append(f"GC {gc:.0f}%")
            base, run = longest_run(spacer)
            if run > 4:
                issues.append(f"{run}x{base} run")
            for enz, motif in (("BsmBI", "CGTCTC"), ("BbsI", "GAAGAC")):
                if motif in spacer or revcomp(motif) in spacer:
                    issues.append(f"{enz} site")

            cand = Candidate(
                spacer=spacer, pam=work[pam_at:pam_at + len(ed.pam)],
                strand=strand, offset=offset, cut_offset=cut, gc=gc, issues=issues,
            )
            for label, target in (avoid or {}).items():
                cand.distance_from[label] = abs(cut - target)
            out.append(cand)

    # A spacer that occurs more than once in the locus is not a unique target.
    # Without flagging it, a repeat region silently yields several identical
    # "candidates" that all look clean.
    occurrences: dict[str, int] = {}
    for c in out:
        occurrences[c.spacer] = occurrences.get(c.spacer, 0) + 1
    for c in out:
        n = occurrences[c.spacer]
        if n > 1:
            c.issues.append(f"occurs {n}x in the supplied locus — not unique")

    for c in out:
        penalty = 3.0 * len(c.issues)
        gc_term = abs(c.gc - 55) / 25.0
        gain = min(c.distance_from.values()) / 1000.0 if c.distance_from else 0.0
        c.rank_score = gain - penalty - gc_term

    out.sort(key=lambda c: -c.rank_score)
    if any(v > 1 for v in occurrences.values()):
        notes.append("some spacers occur more than once in the supplied locus; "
                     "uniqueness across the whole genome is a separate question "
                     "that needs db:genome@GRCh38")
    # scan() never scores on-target efficiency: it does not call the scoring
    # path at all, and it is handed no Registry, so it cannot observe whether
    # any table is installed. Naming one was wrong twice over - it asserted a
    # resource state this function has no way to see, and it sent the reader
    # off to install something that would not change this output.
    notes.append("candidates are ranked on sequence hygiene and distance only; "
                 "on-target efficiency is not scored for candidates, whether "
                 "or not table:ontarget@doench2014 is installed")
    notes.append("NONE of these candidates has been checked for off-targets; "
                 "run a genome-wide search before using any of them")
    return out[:max_candidates], notes


def render(candidates: list[Candidate], notes: list[str],
           avoid: Optional[dict[str, int]] = None, width: int = 68) -> str:
    lines = [f"GUIDE CANDIDATES — {len(candidates)} returned", ""]
    if not candidates:
        lines.append("no PAM-adjacent protospacer found in the supplied locus")
    for i, c in enumerate(candidates, start=1):
        head = f"{i}. {c.spacer} {c.pam.lower()}  {c.strand}  GC {c.gc:.0f}%"
        lines.append(head)
        if c.distance_from:
            moved = ", ".join(f"{fmt_distance(d)} from {k}"
                              for k, d in sorted(c.distance_from.items()))
            lines.append(f"   {moved}")
        lines.append("   " + ("flags: " + "; ".join(c.issues) if c.issues
                              else "no sequence flags"))
    lines.append("")
    for n in notes:
        lines.append("! " + n)
    return "\n".join(lines)
