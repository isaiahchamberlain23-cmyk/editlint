"""Shared context passed to every check, plus small sequence utilities."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

from . import editors
from .model import EditSet, Finding, Guide, Prov, Site, Tier
from .policy import Policy
from .resources import Registry

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


def gc_percent(s: str) -> float:
    s = s.upper()
    if not s:
        return 0.0
    return 100.0 * sum(c in "GC" for c in s) / len(s)


def longest_run(s: str) -> tuple[str, int]:
    best_ch, best = "", 0
    cur_ch, cur = "", 0
    for ch in s.upper():
        if ch == cur_ch:
            cur += 1
        else:
            cur_ch, cur = ch, 1
        if cur > best:
            best_ch, best = cur_ch, cur
    return best_ch, best


def longest_common_substring(a: str, b: str) -> str:
    """O(n*m) DP, fine for 20-mers."""
    if not a or not b:
        return ""
    prev = [0] * (len(b) + 1)
    best_len, best_end = 0, 0
    for i in range(1, len(a) + 1):
        cur = [0] * (len(b) + 1)
        for j in range(1, len(b) + 1):
            if a[i - 1] == b[j - 1]:
                cur[j] = prev[j - 1] + 1
                if cur[j] > best_len:
                    best_len, best_end = cur[j], i
        prev = cur
    return a[best_end - best_len:best_end]


def hamming(a: str, b: str) -> Optional[int]:
    if len(a) != len(b):
        return None
    return sum(x != y for x, y in zip(a, b))


_TIER_DOWN = {Tier.HIGH: Tier.MED, Tier.MED: Tier.LOW, Tier.LOW: Tier.LOW}


def tier_down(t: Tier) -> Tier:
    return _TIER_DOWN.get(t, t)


POL3_DELIVERY = {"plasmid", "plasmid-array", "lentiviral", "lentiviral-array", "aav"}
CLONED_DELIVERY = {"plasmid", "plasmid-array", "lentiviral", "lentiviral-array"}

DELIVERY_GUIDE_CEILING = {
    "rnp": 6, "plasmid": 4, "plasmid-array": 6, "lentiviral": 3,
    "lentiviral-array": 6, "aav": 2, "mrna": 6,
}


@dataclass
class CheckContext:
    edit_set: EditSet
    policy: Policy
    registry: Registry
    na: list[Finding] = field(default_factory=list)
    ran: list[str] = field(default_factory=list)

    # -- editor / geometry helpers ---------------------------------------

    def editor(self, g: Guide) -> editors.Editor:
        return editors.get(g.editor)

    def makes_dsb(self, g: Guide) -> bool:
        return self.editor(g).lesion == "dsb"

    def seed(self, g: Guide) -> str:
        """PAM-proximal region of the spacer, where mismatches matter most."""
        n = int(self.registry.assumption("seed_len", 12))
        sp = g.norm_spacer()
        if not sp:
            return ""
        return sp[-n:] if self.editor(g).pam_side == "3prime" else sp[:n]

    def pol3_transcribed(self) -> Optional[bool]:
        """True / False / None when it cannot be determined."""
        es = self.edit_set
        if es.promoter:
            return es.promoter.upper() in {"U6", "H1", "7SK"}
        d = es.delivery.lower()
        if d in POL3_DELIVERY:
            return True
        if d in {"rnp", "mrna"}:
            return False
        return None

    def is_array(self) -> bool:
        return self.edit_set.delivery.lower().endswith("-array")

    def is_cloned(self) -> bool:
        return self.edit_set.delivery.lower() in CLONED_DELIVERY

    # -- NA bookkeeping ---------------------------------------------------

    def skip(self, check: str, headline: str, *required: str,
             subjects: Optional[list[str]] = None) -> None:
        """Record that a check could not run, and why."""
        missing = self.registry.missing(*required)
        self.na.append(Finding(
            check=check, tier=Tier.NA, headline=headline,
            subjects=subjects or [],
            blocked_on=", ".join(missing or required),
            provenance=[Prov.DB.value if any(m.startswith("db:") for m in missing)
                        else Prov.TABLE.value],
            detail={"missing": missing or list(required),
                    "purpose": [self.registry.purpose(m) for m in (missing or required)]},
        ))

    def mark(self, check: str) -> None:
        if check not in self.ran:
            self.ran.append(check)


def cut_site(g: Guide, ed: editors.Editor) -> Optional[Site]:
    """Compute the cut coordinate from the protospacer position.

    `g.site.pos` is the leftmost genomic coordinate of the protospacer. For a
    plus-strand protospacer SpCas9 breaks between spacer positions 17 and 18;
    we report the coordinate immediately 3' of the break on the plus strand.
    Minus-strand protospacers are mirrored. The convention is +/-1 bp depending
    on whose definition you read, which is stated in the check's limits rather
    than hidden.
    """
    if g.cut_site is not None:
        return g.cut_site
    if g.site is None or ed.cut_offset is None or ed.lesion == "none":
        return None
    length = len(g.norm_spacer()) or ed.spacer_default
    if g.site.strand == "-":
        pos = g.site.pos + (length - ed.cut_offset)
    else:
        pos = g.site.pos + ed.cut_offset
    return Site(g.site.chrom, pos, None)
