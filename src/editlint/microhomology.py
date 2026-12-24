"""Microhomology enumeration around a cut site.

This is the clearest example of the project's discipline. The *enumeration* of
microhomology patterns is a deterministic combinatorial walk over the sequence:
it is exactly correct and needs nothing but the input. The *weighted* score
from Bae et al. 2014 needs that paper's constants, which are not invented here.

So MH001 reports enumerated patterns and an explicitly unweighted frame
fraction, and MH002 reports NA until the table is installed. The unweighted
number is useful and clearly labelled; the weighted one would be a fabrication.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from .ctx import revcomp


@dataclass(frozen=True)
class MHPattern:
    mh: str              # the microhomologous sequence
    mh_len: int
    del_len: int
    left: int            # deletion start index in the context
    right: int           # deletion end index (exclusive)

    @property
    def out_of_frame(self) -> bool:
        return self.del_len % 3 != 0


def enumerate_patterns(
    context: str,
    cut: int,
    window: int = 30,
    min_mh: int = 2,
    max_del: int = 40,
) -> list[MHPattern]:
    """All microhomology-mediated deletions spanning `cut`.

    A deletion of context[i:j] can be produced by MMEJ when the sequence
    immediately 5' of i matches the sequence immediately 5' of j: the two
    repeats anneal and one copy is retained. We require the deletion to span
    the cut, the microhomology to be no longer than the deletion, and we
    deduplicate patterns that yield an identical repair product (sliding a
    microhomology by one base gives the same product, not a new outcome).
    """
    context = context.upper()
    n = len(context)
    if not (0 < cut < n):
        return []
    lo = max(0, cut - window)
    hi = min(n, cut + window)

    best: dict[str, MHPattern] = {}
    for i in range(lo + 1, cut + 1):
        for j in range(cut, hi + 1):
            del_len = j - i
            if del_len < 1 or del_len > max_del:
                continue
            limit = min(i - lo, del_len)
            k = 0
            while k < limit and context[i - 1 - k] == context[j - 1 - k]:
                k += 1
            if k < min_mh:
                continue
            product = context[:i] + context[j:]
            prev = best.get(product)
            if prev is None or k > prev.mh_len:
                best[product] = MHPattern(
                    mh=context[i - k:i], mh_len=k, del_len=del_len, left=i, right=j
                )
    return sorted(best.values(), key=lambda p: (-p.mh_len, p.del_len))


def summarise(patterns: list[MHPattern]) -> dict:
    if not patterns:
        return {"patterns": 0, "out_of_frame": 0, "fraction": None, "longest_mh": 0}
    oof = sum(p.out_of_frame for p in patterns)
    return {
        "patterns": len(patterns),
        "out_of_frame": oof,
        "fraction": oof / len(patterns),
        "longest_mh": max(p.mh_len for p in patterns),
        "examples": [
            {"mh": p.mh, "mh_len": p.mh_len, "del_len": p.del_len,
             "frame": "out" if p.out_of_frame else "in"}
            for p in patterns[:3]
        ],
    }


def locate_cut(context: str, spacer: str, cut_offset: int) -> Optional[int]:
    """Find the cut index inside a supplied context by locating the spacer.

    Returns None when the spacer is absent or ambiguous, rather than guessing:
    an off-by-n cut index silently invalidates every pattern downstream.
    """
    if not context or not spacer:
        return None
    ctx = context.upper()
    sp = spacer.upper()
    rc = revcomp(sp)

    hits = []
    start = ctx.find(sp)
    while start != -1:
        hits.append((start, "+"))
        start = ctx.find(sp, start + 1)
    start = ctx.find(rc)
    while start != -1:
        hits.append((start, "-"))
        start = ctx.find(rc, start + 1)

    if len(hits) != 1:
        return None
    pos, strand = hits[0]
    if strand == "+":
        return pos + cut_offset
    return pos + (len(sp) - cut_offset)
