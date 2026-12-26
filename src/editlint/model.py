"""Core data types for an edit set and the findings a lint run produces.

Everything here is plain stdlib so the engine can be imported, tested and run
without the MCP SDK present.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Iterable, Optional


# --------------------------------------------------------------------------
# severity
# --------------------------------------------------------------------------

class Tier(str, Enum):
    """Severity of a finding.

    NA is load-bearing: it means *the check did not run*, which is different
    from the check running and finding nothing. A linter that silently drops
    checks it cannot perform is worse than no linter, because the reader
    cannot tell "clean" from "unexamined".
    """

    HIGH = "HIGH"
    MED = "MED"
    LOW = "LOW"
    OK = "OK"
    NA = "NA"


TIER_RANK = {Tier.HIGH: 0, Tier.MED: 1, Tier.LOW: 2, Tier.NA: 3, Tier.OK: 4}


class Scope(str, Enum):
    GUIDE = "guide"
    PAIR = "pair"
    SET = "set"


# --------------------------------------------------------------------------
# provenance
# --------------------------------------------------------------------------

class Prov(str, Enum):
    """Where a number came from. Attached to every finding.

    ARITH       computed from the submitted input alone (sequence, coordinates)
    TABLE       required a published coefficient table shipped as data
    DB          required a genome, annotation track or cell-line resource
    ASSUMPTION  required a configurable default that is not measured
    GIVEN       taken verbatim from the user's submission
    """

    ARITH = "arith"
    TABLE = "table"
    DB = "db"
    ASSUMPTION = "assumption"
    GIVEN = "given"


# --------------------------------------------------------------------------
# genomic sites
# --------------------------------------------------------------------------

_SITE_RE = re.compile(
    r"^(?P<chrom>[\w.]+)\s*:\s*(?P<pos>[\d,_]+)(?:\s*:\s*(?P<strand>[-+]))?$"
)


@dataclass(frozen=True)
class Site:
    """A 1-based genomic position.

    For a protospacer, `pos` is the LEFTMOST (lowest) genomic coordinate of the
    20-mer regardless of strand, and `strand` is the protospacer's orientation.
    This convention is stated in reference/editset-format.md and is the single
    most common source of off-by-20 errors in guide coordinate handling.
    """

    chrom: str
    pos: int
    strand: Optional[str] = None

    @classmethod
    def parse(cls, raw: str) -> "Site":
        m = _SITE_RE.match(raw.strip())
        if not m:
            raise ValueError(
                f"cannot parse site {raw!r}; expected 'chr7:5530601:+' "
                "(chrom:1-based-leftmost-position:strand)"
            )
        return cls(
            chrom=_norm_chrom(m.group("chrom")),
            pos=int(m.group("pos").replace(",", "").replace("_", "")),
            strand=m.group("strand"),
        )

    def __str__(self) -> str:
        s = f"{self.chrom}:{self.pos:,}"
        return f"{s}:{self.strand}" if self.strand else s


def _norm_chrom(c: str) -> str:
    c = c.strip()
    low = c.lower()
    if low.startswith("chr"):
        return "chr" + c[3:]
    if low in {"x", "y", "m", "mt"} or low.isdigit():
        return "chr" + c
    return c


# --------------------------------------------------------------------------
# off-targets
# --------------------------------------------------------------------------

@dataclass
class OffTarget:
    """One predicted off-target site, as supplied by the user.

    This tool does not enumerate off-targets. Genome-wide mismatch search is
    not arithmetic on the submitted input; it needs an index. Researchers
    already run CRISPOR / Cas-OFFinder / CHOPCHOP, so we consume their output
    and analyse what those tools structurally cannot see: interactions between
    the guides in a set.
    """

    chrom: str
    pos: int
    strand: Optional[str] = None
    mismatches: int = 0
    sequence: Optional[str] = None     # the 20 nt off-target protospacer
    pam: Optional[str] = None          # the off-target's own PAM
    gene: Optional[str] = None
    region: Optional[str] = None          # e.g. "intron 2", "CDS", "intergenic"
    cfd: Optional[float] = None           # if the upstream tool supplied one
    source: str = "user-supplied"
    # Where the gene label came from. A row annotated from the local index is
    # not the same claim as one the user supplied, and the report says which.
    gene_source: str = "user-supplied"

    @property
    def site(self) -> Site:
        return Site(self.chrom, self.pos, self.strand)

    def observed_mismatches(self, spacer: str) -> Optional[int]:
        """Mismatches counted from the supplied sequence, or None.

        Used to cross-check the declared count: a disagreement means a
        transcription error somewhere upstream, and every score computed from
        the row is suspect.
        """
        if not self.sequence or not spacer or len(self.sequence) != len(spacer):
            return None
        return sum(a != b for a, b in zip(self.sequence.upper(), spacer.upper()))

    def label(self) -> str:
        bits = [str(self.site)]
        if self.gene:
            bits.append(self.gene + (f" {self.region}" if self.region else ""))
        elif self.region:
            bits.append(self.region)
        return " ".join(bits)


# --------------------------------------------------------------------------
# guides
# --------------------------------------------------------------------------

@dataclass
class Guide:
    id: str
    spacer: str = ""
    pam: str = ""
    editor: str = "SpCas9"
    site: Optional[Site] = None
    cut_site: Optional[Site] = None       # if given, overrides the computed cut
    gene: Optional[str] = None
    intent: str = "knockout"              # knockout | hdr | base-edit | prime-edit | tag | crispri
    context: Optional[str] = None         # plus-strand sequence around the cut
    context_cut_offset: Optional[int] = None  # index into `context` of the cut
    offtargets: list[OffTarget] = field(default_factory=list)
    offtargets_supplied: bool = False
    notes: Optional[str] = None

    # filled in by the engine
    resolved_cut: Optional[Site] = None
    cut_provenance: Prov = Prov.ARITH

    @property
    def display(self) -> str:
        if self.gene:
            return f"{self.id} ({self.gene})"
        return self.id

    def norm_spacer(self) -> str:
        return re.sub(r"[^ACGTN]", "", self.spacer.upper())


# --------------------------------------------------------------------------
# edit set
# --------------------------------------------------------------------------

@dataclass
class EditSet:
    guides: list[Guide]
    name: Optional[str] = None
    genome: str = "unspecified"
    cell_line: Optional[str] = None
    delivery: str = "unspecified"         # rnp | plasmid | plasmid-array | lentiviral |
                                          # lentiviral-array | aav | mrna | unspecified
    promoter: Optional[str] = None        # U6 | H1 | T7 | none; inferred when absent
    concurrent: bool = True               # delivered together, or already staged?
    policy: str = "cell-line-ko"
    stages: Optional[dict[str, int]] = None   # guide id -> stage, when concurrent=False
    notes: Optional[str] = None

    def guide(self, gid: str) -> Guide:
        for g in self.guides:
            if g.id == gid:
                return g
        raise KeyError(gid)

    def fingerprint(self) -> str:
        """Stable short hash, so two runs in a transcript are distinguishable."""
        payload = json.dumps(
            {
                "genome": self.genome,
                "cell_line": self.cell_line,
                "delivery": self.delivery,
                "concurrent": self.concurrent,
                "policy": self.policy,
                "guides": sorted(
                    [g.id, g.norm_spacer(), str(g.site or ""), g.editor, g.intent]
                    for g in self.guides
                ),
            },
            sort_keys=True,
        )
        return hashlib.sha256(payload.encode()).hexdigest()[:6]

    def concurrent_groups(self) -> list[list[Guide]]:
        """Guides that are present in the same cell at the same time.

        Pairwise interaction checks only apply within a group. Staging an edit
        set is precisely the act of breaking these groups apart.
        """
        if self.concurrent or not self.stages:
            return [list(self.guides)]
        buckets: dict[int, list[Guide]] = {}
        for g in self.guides:
            buckets.setdefault(self.stages.get(g.id, 0), []).append(g)
        return [buckets[k] for k in sorted(buckets)]


# --------------------------------------------------------------------------
# findings
# --------------------------------------------------------------------------

@dataclass
class Finding:
    check: str                            # registry id, e.g. "PRX001"
    tier: Tier
    headline: str
    subjects: list[str] = field(default_factory=list)
    facts: list[str] = field(default_factory=list)
    action: Optional[str] = None
    provenance: list[str] = field(default_factory=list)
    blocked_on: Optional[str] = None      # resource id, when tier is NA
    detail: dict[str, Any] = field(default_factory=dict)

    @property
    def compact(self) -> bool:
        return not self.facts and not self.action

    def sort_key(self) -> tuple:
        return (TIER_RANK[self.tier], self.check, ",".join(self.subjects))


@dataclass
class LintReport:
    edit_set: EditSet
    findings: list[Finding]
    unavailable: list[Finding]
    counts: dict[str, int]
    verdict: str
    blocking: int
    policy_name: str
    ran_checks: list[str]

    def by_tier(self, tier: Tier) -> list[Finding]:
        return [f for f in self.findings if f.tier is tier]

    @staticmethod
    def _representative(items: list[Finding],
                        budget: Optional[int]) -> list[Finding]:
        """Cap `items` while keeping every distinct check represented.

        not_checked is the load-bearing half of this report: it is what stops
        "no flag" being read as "safe". Its entries are highly redundant - at
        300 guides there are 1,802 of them covering only 8 distinct checks -
        so a plain slice could keep 200 copies of two checks and silently
        drop the other six, which would misreport what was examined. Take one
        entry per (check, blocker) first, then fill the rest of the budget.
        """
        if budget is None or len(items) <= budget:
            return items
        seen: set[tuple] = set()
        first: list[Finding] = []
        rest: list[Finding] = []
        for f in items:
            key = (f.check, f.blocked_on)
            (rest if key in seen else first).append(f)
            seen.add(key)
        return (first + rest)[:budget]

    def to_dict(self, max_findings: Optional[int] = None) -> dict[str, Any]:
        """Structured form of the report.

        `max_findings` caps the `findings` list, keeping the most severe, and
        records the shortfall in `findings_omitted`. It defaults to no cap,
        because a CLI dump goes to a file and a file can be as large as it
        likes; the MCP server passes one, because there the JSON lands in a
        context window. `counts`, `verdict` and `blocking` are computed by the
        engine over every finding and so always describe the full set.
        """
        def fin(f: Finding) -> dict[str, Any]:
            d = {
                "check": f.check,
                "tier": f.tier.value,
                "headline": f.headline,
                "subjects": f.subjects,
                "facts": f.facts,
                "provenance": f.provenance,
            }
            if f.action:
                d["action"] = f.action
            if f.blocked_on:
                d["blocked_on"] = f.blocked_on
            if f.detail:
                d["detail"] = f.detail
            return d

        shown = self.findings
        if max_findings is not None and len(shown) > max_findings:
            shown = sorted(shown, key=lambda f: TIER_RANK[f.tier])[:max_findings]
        # not_checked is linear in guide count rather than quadratic, but at
        # 300 guides it was still 627 KB and dominated the capped document.
        shown_na = self._representative(self.unavailable, max_findings)

        return {
            "set": {
                "name": self.edit_set.name,
                "fingerprint": self.edit_set.fingerprint(),
                "genome": self.edit_set.genome,
                "cell_line": self.edit_set.cell_line,
                "delivery": self.edit_set.delivery,
                "concurrent": self.edit_set.concurrent,
                "guides": len(self.edit_set.guides),
                "policy": self.policy_name,
            },
            "verdict": self.verdict,
            "blocking": self.blocking,
            "counts": self.counts,
            "findings": [fin(f) for f in shown],
            "findings_omitted": len(self.findings) - len(shown),
            "not_checked": [fin(f) for f in shown_na],
            "not_checked_omitted": len(self.unavailable) - len(shown_na),
            "checks_run": self.ran_checks,
        }


# --------------------------------------------------------------------------
# formatting helpers used by checks and the renderer
# --------------------------------------------------------------------------

def fmt_distance(bp: int) -> str:
    if bp < 1_000:
        return f"{bp:,} bp"
    if bp < 1_000_000:
        return f"{bp / 1_000:.1f} kb"
    return f"{bp / 1_000_000:.2f} Mb"


def pluralise(n: int, one: str, many: Optional[str] = None) -> str:
    return f"{n} {one}" if n == 1 else f"{n} {many or one + 's'}"


def and_list(items: Iterable[str]) -> str:
    items = list(items)
    if len(items) <= 1:
        return "".join(items)
    if len(items) == 2:
        return f"{items[0]} and {items[1]}"
    return ", ".join(items[:-1]) + f" and {items[-1]}"
