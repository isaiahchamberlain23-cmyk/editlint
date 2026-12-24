"""Pairwise and set-level checks.

This is the part that does not exist in per-guide tools, and not because they
were lazy: a tool that scores one guide at a time cannot see a property of a
pair. Everything here is arithmetic on coordinates, strings and counts.

The checks fall into four families:

  PRX  two breaks on one chromosome - the intervening segment is at risk
  TRN  two breaks on different chromosomes - reciprocal joining
  XRX  the guides interfere with each other, including via their off-targets
  CON  the construct carrying the guides recombines before it ever edits
  SET  properties of the whole set, chiefly combinatorial growth
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Optional

from . import editors
from .ctx import (CheckContext, cut_site, hamming, longest_common_substring,
                  revcomp, tier_down, DELIVERY_GUIDE_CEILING)
from .model import (Finding, Guide, Prov, Site, Tier, and_list, fmt_distance,
                    pluralise)


@dataclass(frozen=True)
class Conflict:
    """An edge in the interference graph, consumed by staging."""
    a: str
    b: str
    check: str
    tier: Tier
    reason: str


def run(ctx: CheckContext) -> tuple[list[Finding], list[Conflict]]:
    findings: list[Finding] = []
    conflicts: list[Conflict] = []

    _coordinate_coverage(ctx)

    for group in ctx.edit_set.concurrent_groups():
        f, c = _group_checks(ctx, group)
        findings += f
        conflicts += c

    findings += _con_checks(ctx, conflicts)
    findings += _set_checks(ctx)
    _gated_pair_checks(ctx)
    _offtarget_comparison_gaps(ctx)
    _gated_set_checks(ctx)
    return findings, conflicts


def _offtarget_comparison_gaps(ctx: CheckContext) -> None:
    """Report the cross-guide off-target comparisons that could not run.

    These two checks are the ones a per-guide tool cannot do, which makes
    their silence the most misleading silence in the report. XRX002 returns
    early when fewer than two guides supplied rows, and XRX003 when the guide
    whose off-targets would be measured supplied none; neither marked itself,
    so the check was absent from the findings AND absent from the footer. To a
    reader that reads as "compared, nothing shared" when nothing was compared.

    One n/a per set rather than one per pair, matching _gated_pair_checks, and
    the subjects are the guides whose rows are missing - those are what the
    reader has to go and get.
    """
    shared_gap: set[str] = set()
    adjacency_gap: set[str] = set()

    for group in ctx.edit_set.concurrent_groups():
        if len(group) < 2:
            continue
        cuts = _cuts(ctx, group)
        for g in group:
            if g.offtargets_supplied:
                continue
            shared_gap.add(g.id)
            # XRX003 measures this guide's off-targets against another
            # guide's cut, so it needs a DSB at both ends of the comparison.
            if not ctx.makes_dsb(g):
                continue
            if any(o.id != g.id and ctx.makes_dsb(o) and o.id in cuts
                   for o in group):
                adjacency_gap.add(g.id)

    def who(names: list[str]) -> str:
        return (and_list(names) if len(names) <= 3
                else pluralise(len(names), "guide"))

    if shared_gap:
        names = sorted(shared_gap)
        ctx.na.append(Finding(
            check="XRX002", tier=Tier.NA, subjects=names,
            headline=f"shared off-target loci not compared for {who(names)}",
            blocked_on="user-supplied off-target list",
            provenance=[Prov.GIVEN.value],
            detail={"guides": names,
                    "why": "intersecting off-target loci needs rows from the "
                           "guides delivered together. A guide with no rows is "
                           "simply absent from the intersection, which is not "
                           "the same as having no locus in common with the "
                           "others.",
                    "how": "pass guides[].offtargets for every guide in the "
                           "set, or offtargets: [] to assert a search found "
                           "none"},
        ))

    if adjacency_gap:
        names = sorted(adjacency_gap)
        ctx.na.append(Finding(
            check="XRX003", tier=Tier.NA, subjects=names,
            headline=f"off-targets of {who(names)} not placed against the "
                     "other guides' cut sites",
            blocked_on="user-supplied off-target list",
            provenance=[Prov.GIVEN.value],
            detail={"guides": names,
                    "why": "this check measures the distance from one guide's "
                           "off-target to another guide's on-target cut, so it "
                           "needs the first guide's rows. The reverse "
                           "comparison may still have run.",
                    "how": "pass guides[].offtargets for that guide"},
        ))


def _gated_pair_checks(ctx: CheckContext) -> None:
    """Report the pair-level checks that could not run, once per set.

    One n/a per unavailable resource, not one per pair: a six-guide set has
    fifteen pairs and fifteen identical n/a lines would bury the report.
    """
    same_chrom: list[tuple[str, str]] = []
    for group in ctx.edit_set.concurrent_groups():
        cuts = _cuts(ctx, group)
        for a, b in combinations([g for g in group if ctx.makes_dsb(g)], 2):
            ca, cb = cuts.get(a.id), cuts.get(b.id)
            if ca and cb and ca.chrom == cb.chrom:
                same_chrom.append((a.id, b.id))
    if not same_chrom:
        return

    subjects = sorted({g for pair in same_chrom for g in pair})
    for check, resource, what in (
        ("PRX002", "db:centromere@GRCh38", "centromere crossing"),
        ("PRX003", "db:genes@gencode", "genes in the intervening segment"),
    ):
        if not ctx.registry.have(resource):
            ctx.skip(check,
                     f"{what} not checked for "
                     f"{pluralise(len(same_chrom), 'same-chromosome pair')}",
                     resource, subjects=subjects)


# --------------------------------------------------------------------------
# geometry availability
# --------------------------------------------------------------------------

def _coordinate_coverage(ctx: CheckContext) -> None:
    """Report guides whose cut site could not be established, and say why.

    Two different causes, and conflating them sends the reader the wrong way:
    no coordinates at all, versus coordinates supplied but no modelled cut
    geometry for that editor. The second is the TIGR-Tas case, where cleavage
    leaves an 8-nt 3' overhang and the offset is not pinned down — there the
    fix is `cut_site`, not `site`.
    """
    no_coords, no_geometry = [], []
    for g in ctx.edit_set.guides:
        if not ctx.makes_dsb(g) or cut_site(g, ctx.editor(g)) is not None:
            continue
        (no_coords if g.site is None else no_geometry).append(g.id)

    if no_coords:
        ctx.na.append(Finding(
            check="PRX001", tier=Tier.NA, subjects=no_coords,
            headline=f"{pluralise(len(no_coords), 'guide')} without coordinates — "
                     "proximity and translocation checks skipped for them",
            blocked_on="guides[].site",
            provenance=[Prov.GIVEN.value],
            detail={"guides": no_coords,
                    "how": "supply site: 'chr7:5530601:+' per guide, or cut_site "
                           "directly. Without coordinates the interaction checks "
                           "cannot run at all - they are the point of this tool."},
        ))

    if no_geometry:
        names = sorted({ctx.editor(ctx.edit_set.guide(i)).name for i in no_geometry})
        ctx.na.append(Finding(
            check="PRX001", tier=Tier.NA, subjects=no_geometry,
            headline=f"cut geometry for {and_list(names)} is not modelled — "
                     f"proximity checks skipped for "
                     f"{pluralise(len(no_geometry), 'guide')}",
            blocked_on="guides[].cut_site",
            provenance=[Prov.GIVEN.value],
            detail={"guides": no_geometry, "editors": names,
                    "why": "the offset from the guide to the break is not "
                           "established for this editor, and a staggered cut is "
                           "a short range rather than a point. Guessing an "
                           "offset would silently shift every distance in the "
                           "report.",
                    "how": "supply cut_site: 'chr11:5227000' per guide. Every "
                           "interaction check then runs normally — they work "
                           "from the cut coordinate, not from the editor."},
        ))


def _cuts(ctx: CheckContext, group: list[Guide]) -> dict[str, Site]:
    out = {}
    for g in group:
        c = cut_site(g, ctx.editor(g))
        if c is not None:
            out[g.id] = c
    return out


# --------------------------------------------------------------------------
# pairwise, within one concurrent group
# --------------------------------------------------------------------------

def _group_checks(ctx: CheckContext,
                  group: list[Guide]) -> tuple[list[Finding], list[Conflict]]:
    findings: list[Finding] = []
    conflicts: list[Conflict] = []
    cuts = _cuts(ctx, group)
    by_id = {g.id: g for g in group}

    cross_chr_pairs: list[tuple[str, str]] = []

    for a, b in combinations(group, 2):
        ea, eb = ctx.editor(a), ctx.editor(b)
        lesion_class, lesion_text = editors.pair_lesion(ea, eb)

        # --- XRX001 spacer cross-reactivity (no coordinates needed) ------
        f = _xrx001(ctx, a, b)
        if f:
            findings.append(f)
            if f.tier in (Tier.HIGH, Tier.MED):
                conflicts.append(Conflict(a.id, b.id, "XRX001", f.tier,
                                          "spacers may cross-target"))

        # --- CON002 duplicate spacers ------------------------------------
        f = _con002(ctx, a, b)
        if f:
            findings.append(f)

        ca, cb = cuts.get(a.id), cuts.get(b.id)
        if ca is None or cb is None:
            continue

        if ca.chrom == cb.chrom:
            f = _prx001(ctx, a, b, ca, cb, lesion_class, lesion_text)
            if f:
                findings.append(f)
                if f.tier in (Tier.HIGH, Tier.MED):
                    conflicts.append(Conflict(
                        a.id, b.id, "PRX001", f.tier,
                        f"{fmt_distance(abs(ca.pos - cb.pos))} apart on {ca.chrom}"))
            f = _prx002(ctx, a, b, ca, cb, lesion_class)
            if f:
                findings.append(f)
                conflicts.append(Conflict(a.id, b.id, "PRX002", f.tier,
                                          f"spans the {ca.chrom} centromere"))
            f = _prx003(ctx, a, b, ca, cb, lesion_class)
            if f:
                findings.append(f)
                if f.tier in (Tier.HIGH, Tier.MED):
                    conflicts.append(Conflict(a.id, b.id, "PRX003", f.tier,
                                              "genes in the intervening segment"))
        elif lesion_class == "dsb-dsb":
            cross_chr_pairs.append((a.id, b.id))

        # --- XRX003 off-target next to the other guide's target ----------
        for first, second, c_second in ((a, b, cb), (b, a, ca)):
            f = _xrx003(ctx, first, second, c_second, lesion_class)
            if f:
                findings.append(f)
                if f.tier is Tier.HIGH:
                    conflicts.append(Conflict(first.id, second.id, "XRX003", f.tier,
                                              "off-target adjacent to the other target"))

    # --- XRX002 shared off-target loci ----------------------------------
    for f in _xrx002(ctx, group):
        findings.append(f)
        if len(f.subjects) >= 2:
            for x, y in combinations(f.subjects, 2):
                conflicts.append(Conflict(x, y, "XRX002", f.tier,
                                          "shared off-target locus"))

    # --- TRN001 aggregated ----------------------------------------------
    if cross_chr_pairs:
        tier = ctx.policy.translocation_tier
        involved = sorted({g for pair in cross_chr_pairs for g in pair})
        facts = [
            f"{pluralise(len(cross_chr_pairs), 'break pair')} on different "
            f"chromosomes, delivered together",
            "any two simultaneous double-strand breaks can be joined reciprocally",
        ]
        rate = (ctx.registry.assumption("rates", {}) or {}).get("per_pair_rearrangement")
        if rate is None:
            facts.append("pair count is exact; no rearrangement rate is assumed, so "
                         "no frequency is reported")
        findings.append(Finding(
            check="TRN001", tier=tier, subjects=involved,
            headline=f"{len(cross_chr_pairs)} cross-chromosome break pairs",
            facts=facts,
            action=("stage the edits, or assay for translocations"
                    if tier in (Tier.HIGH, Tier.MED) else
                    "worth an assay if the population will be expanded long-term"),
            provenance=[Prov.ARITH.value],
            detail={"pairs": [list(p) for p in cross_chr_pairs]},
        ))
        if ctx.policy.is_blocking(tier):
            for x, y in cross_chr_pairs:
                conflicts.append(Conflict(x, y, "TRN001", tier,
                                          "cross-chromosome break pair"))
    ctx.mark("TRN001")
    return findings, conflicts


def _prx001(ctx: CheckContext, a: Guide, b: Guide, ca: Site, cb: Site,
            lesion_class: str, lesion_text: str) -> Optional[Finding]:
    ctx.mark("PRX001")
    d = abs(ca.pos - cb.pos)

    if lesion_class == "no-dsb":
        return None

    track = ctx.registry.centromere()
    spans = track.spans_centromere(ca.chrom, ca.pos, cb.pos) if track else None

    tier = ctx.policy.proximity_tier(d)
    if lesion_class == "dsb-nick":
        tier = tier_down(tier)
    elif lesion_class == "nick-nick":
        if d > 1_000:
            return None
        tier = Tier.LOW

    # A pair that straddles a centromere is categorically worse than its
    # distance suggests, so the distance bands do not get to downgrade it.
    if spans and lesion_class == "dsb-dsb":
        tier = Tier.HIGH
    elif tier is Tier.LOW and d > 5_000_000:
        return None

    lo, hi = (ca, cb) if ca.pos <= cb.pos else (cb, ca)
    facts = [
        f"{lo} and {hi} — {fmt_distance(d)} apart, same chromosome",
        f"{lesion_text}; the intervening segment can be deleted or inverted",
    ]

    sa = a.site.strand if a.site else None
    sb = b.site.strand if b.site else None
    if sa and sb:
        facts.append("same orientation — deletion is the more likely product"
                     if sa == sb else
                     "opposite orientation — inversion is a common product alongside deletion")

    index = ctx.registry.genes()
    if index is None:
        facts.append("genes in the interval: not checked (db:genes@gencode)")
    else:
        lo, hi = sorted((ca.pos, cb.pos))
        split = index.partition(ca.chrom, lo, hi) or {"lost": [], "truncated": []}
        lost = split["lost"]
        coding = [g for g in lost if g.protein_coding]
        if lost:
            facts.append(f"{pluralise(len(lost), 'gene')} lie entirely in the "
                         f"interval ({len(coding)} protein-coding) — see PRX003")
        else:
            facts.append("no annotated gene lies entirely in the interval")

    if spans is None:
        facts.append("centromere crossing: not checked (db:centromere@GRCh38)")
    elif spans:
        facts.append(f"the interval spans the {ca.chrom} centromere — "
                     "see PRX002, which is the more serious finding here")
    else:
        facts.append(f"does not span the {ca.chrom} centromere ({track.build})")

    swap = [g for g in (a, b) if ctx.editor(g).lesion == "dsb"]
    action = "stage the edits into separate deliveries (see plan_staging)"
    if swap:
        action = (f"use a base or prime editor for {and_list(g.id for g in swap)}, "
                  "or stage the edits")

    return Finding(
        check="PRX001", tier=tier, subjects=[a.id, b.id],
        headline=f"{a.id} & {b.id} proximity — {fmt_distance(d)} on {ca.chrom}",
        facts=facts, action=action,
        provenance=[Prov.ARITH.value, Prov.ASSUMPTION.value],
        detail={"distance_bp": d, "chrom": ca.chrom,
                "cuts": [str(ca), str(cb)], "lesion": lesion_class},
    )


def _prx002(ctx: CheckContext, a: Guide, b: Guide, ca: Site, cb: Site,
            lesion_class: str) -> Optional[Finding]:
    track = ctx.registry.centromere()
    if track is None or lesion_class != "dsb-dsb":
        return None
    # Marked before the test, not after: a check that looked at this pair and
    # found no centromere between them has run. Marking only on a hit made
    # "no centromere crossing" indistinguishable from "never examined".
    ctx.mark("PRX002")
    if not track.spans_centromere(ca.chrom, ca.pos, cb.pos):
        return None

    geom = track.geometry(ca.chrom)
    lo, hi = sorted((ca.pos, cb.pos))
    arms = {track.arm(ca.chrom, ca.pos), track.arm(cb.chrom, cb.pos)}
    straddle = arms == {"p", "q"}

    facts = [
        f"cuts at {lo:,} and {hi:,} flank the {ca.chrom} centromere "
        f"({geom.cen_start:,}-{geom.cen_end:,}, {track.build})",
        "deleting across a centromere does not shorten the chromosome, it "
        "removes the kinetochore from one product: an acentric fragment with "
        "no way to segregate, lost at the next division",
        "an inversion across the centromere can instead give a dicentric, "
        "which breaks in mitosis and seeds further rearrangement",
    ]
    if straddle:
        facts.append("the two cuts are on opposite arms, so every repair "
                     "product involves centromeric sequence")
    facts.append("band boundaries are cytogenetic estimates, not base-precise; "
                 "the rate of chromosome loss that follows is not estimated here")

    return Finding(
        check="PRX002", tier=Tier.HIGH, subjects=[a.id, b.id],
        headline=f"{a.id} & {b.id} straddle the {ca.chrom} centromere",
        facts=facts,
        action="stage these two edits, or move one to a base or prime editor; "
               "do not deliver them together",
        provenance=[Prov.DB.value, Prov.ARITH.value],
        detail={"chrom": ca.chrom, "cuts": [lo, hi],
                "centromere": [geom.cen_start, geom.cen_end],
                "arms": sorted(x for x in arms if x)},
    )


def _prx003(ctx: CheckContext, a: Guide, b: Guide, ca: Site, cb: Site,
            lesion_class: str) -> Optional[Finding]:
    """What is actually in the segment these two cuts could remove."""
    index = ctx.registry.genes()
    if index is None or lesion_class != "dsb-dsb":
        return None
    lo, hi = sorted((ca.pos, cb.pos))
    split = index.partition(ca.chrom, lo, hi)
    if split is None:
        return None

    ctx.mark("PRX003")
    lost, disrupted = split["lost"], split["truncated"]
    coding_lost = [g for g in lost if g.protein_coding]
    coding_disrupted = [g for g in disrupted if g.protein_coding]

    if not lost and not disrupted:
        return Finding(
            check="PRX003", tier=Tier.LOW, subjects=[a.id, b.id],
            headline=f"{a.id} & {b.id} — no annotated genes between the cuts",
            facts=[f"nothing annotated in {ca.chrom}:{lo:,}-{hi:,} "
                   f"({index.release})",
                   "regulatory elements, enhancers and TAD boundaries are not "
                   "counted here and can matter as much as genes"],
            provenance=[Prov.DB.value],
            detail={"contained": 0, "disrupted": 0},
        )

    tier = Tier.MED if coding_lost else Tier.LOW
    if len(coding_lost) >= 3:
        tier = Tier.HIGH

    facts = []
    if lost:
        names = ", ".join(g.name for g in sorted(coding_lost or lost,
                                                 key=lambda g: g.start)[:6])
        more = len(coding_lost or lost) - 6
        facts.append(
            f"{pluralise(len(lost), 'gene')} lie entirely between the cuts "
            f"and would be lost by a deletion"
            + (f", {len(coding_lost)} protein-coding" if coding_lost else "")
        )
        facts.append(f"{'coding: ' if coding_lost else ''}{names}"
                     + (f" (+{more} more)" if more > 0 else ""))
    if disrupted:
        facts.append(
            f"{pluralise(len(disrupted), 'gene')} span a breakpoint and would "
            f"be truncated rather than removed"
            + (f", including {', '.join(g.name for g in coding_disrupted[:3])}"
               if coding_disrupted else "")
        )
    if not ctx.registry.have("db:essential@depmap"):
        facts.append("whether any of these are common-essential: not checked "
                     "(db:essential@depmap)")
    facts.append("classified by coding extent, not by the annotation's gene "
                 "span, which read-through transcripts can inflate hugely")
    facts.append("regulatory elements in the interval are not counted")

    return Finding(
        check="PRX003", tier=tier, subjects=[a.id, b.id],
        headline=(f"{a.id} & {b.id} — {pluralise(len(lost), 'gene')} in the "
                  f"segment at risk on {ca.chrom}"),
        facts=facts,
        action=("check whether losing these is acceptable before delivering "
                "both guides together" if coding_lost else None),
        provenance=[Prov.DB.value],
        detail={"interval": [lo, hi],
                "contained": [g.name for g in lost],
                "contained_coding": [g.name for g in coding_lost],
                "disrupted": [g.name for g in disrupted]},
    )


def _xrx001(ctx: CheckContext, a: Guide, b: Guide) -> Optional[Finding]:
    ctx.mark("XRX001")
    sa, sb = a.norm_spacer(), b.norm_spacer()
    if not sa or not sb or sa == sb:
        return None

    seed_a, seed_b = ctx.seed(a), ctx.seed(b)
    seed_match = bool(seed_a) and seed_a == seed_b
    h = hamming(sa, sb)
    h_rc = hamming(sa, revcomp(sb))
    best = min([x for x in (h, h_rc) if x is not None], default=None)

    ceiling = ctx.policy.offtarget_mismatch_ceiling
    if not seed_match and (best is None or best > ceiling):
        return None

    facts = []
    if seed_match:
        facts.append(f"identical PAM-proximal seed ({len(seed_a)} nt): {seed_a}")
    if best is not None:
        orientation = "" if h is not None and best == h else " (reverse complement)"
        facts.append(f"spacers differ at {best} of {len(sa)} positions{orientation}")
    facts.append("each guide may cut the other's target site, giving unintended "
                 "break pairs at both loci")
    if not ctx.registry.have("db:genome@GRCh38"):
        facts.append("whether a usable PAM sits at the other site: not checked "
                     "(db:genome@GRCh38)")

    return Finding(
        check="XRX001", tier=ctx.policy.crossreact_tier, subjects=[a.id, b.id],
        headline=f"{a.id} & {b.id} — spacers may cross-target",
        facts=facts,
        action="re-site one guide to reduce seed identity",
        provenance=[Prov.ARITH.value],
        detail={"hamming": best, "seed_match": seed_match},
    )


def _xrx002(ctx: CheckContext, group: list[Guide]) -> list[Finding]:
    supplied = [g for g in group if g.offtargets_supplied]
    if len(supplied) < 2:
        return []
    ctx.mark("XRX002")
    window = int(ctx.registry.assumption("shared_locus_bp", 100))
    ceiling = ctx.policy.offtarget_mismatch_ceiling

    rows: list[tuple[str, str, int, object]] = []
    for g in supplied:
        for o in g.offtargets:
            if o.mismatches <= ceiling:
                rows.append((o.chrom, g.id, o.pos, o))
    rows.sort(key=lambda r: (r[0], r[2]))

    out: list[Finding] = []
    i = 0
    while i < len(rows):
        j = i + 1
        cluster = [rows[i]]
        while (j < len(rows) and rows[j][0] == rows[i][0]
               and rows[j][2] - cluster[-1][2] <= window):
            cluster.append(rows[j])
            j += 1
        guides = sorted({c[1] for c in cluster})
        if len(guides) >= 2:
            chrom, _, pos, ot = cluster[0]
            out.append(Finding(
                check="XRX002", tier=ctx.policy.shared_offtarget_tier,
                subjects=guides,
                headline=f"{' & '.join(guides)} — shared off-target locus at "
                         f"{chrom}:{pos:,}",
                facts=[f"{pluralise(len(guides), 'guide')} have a predicted "
                       f"off-target within {window} bp of each other",
                       getattr(ot, "gene", None) and f"locus: {ot.label()}" or
                       "locus is unannotated in the supplied rows",
                       "two cuts at one unintended locus is a break pair nobody "
                       "is assaying"],
                action="re-site one of the guides",
                provenance=[Prov.GIVEN.value, Prov.ARITH.value],
                detail={"chrom": chrom, "pos": pos, "guides": guides},
            ))
        i = j
    return out


def _xrx003(ctx: CheckContext, owner: Guide, other: Guide,
            other_cut: Optional[Site], lesion_class: str) -> Optional[Finding]:
    if not owner.offtargets_supplied or other_cut is None:
        return None
    if lesion_class != "dsb-dsb":
        return None
    ctx.mark("XRX003")
    ceiling = ctx.policy.offtarget_mismatch_ceiling
    best: Optional[tuple[int, object]] = None
    for o in owner.offtargets:
        if o.mismatches > ceiling or o.chrom != other_cut.chrom:
            continue
        d = abs(o.pos - other_cut.pos)
        if best is None or d < best[0]:
            best = (d, o)
    if best is None:
        return None
    d, ot = best
    tier = tier_down(ctx.policy.proximity_tier(d))
    if tier is Tier.LOW and d > 1_000_000:
        return None
    return Finding(
        check="XRX003", tier=tier, subjects=[owner.id, other.id],
        headline=f"{owner.id} off-target sits {fmt_distance(d)} from {other.id}'s target",
        facts=[f"{owner.id} off-target at {ot.label()} ({ot.mismatches} mismatches)",
               f"{other.id} cuts at {other_cut} — {fmt_distance(d)} away",
               "if the off-target cuts, the segment between the two is at risk",
               "one tier below PRX001 because the off-target cut is itself uncertain"],
        action=f"re-site {owner.id}, or use a high-fidelity nuclease",
        provenance=[Prov.GIVEN.value, Prov.ARITH.value],
        detail={"distance_bp": d, "offtarget": ot.label()},
    )


# --------------------------------------------------------------------------
# construct-level
# --------------------------------------------------------------------------

def _con002(ctx: CheckContext, a: Guide, b: Guide) -> Optional[Finding]:
    ctx.mark("CON002")
    sa, sb = a.norm_spacer(), b.norm_spacer()
    if not sa or sa != sb:
        return None
    return Finding(
        check="CON002", tier=ctx.policy.duplicate_tier, subjects=[a.id, b.id],
        headline=f"{a.id} & {b.id} — identical spacers",
        facts=[f"both are {sa}",
               "usually a copy-paste error in the set definition"],
        action="check the set definition before interpreting anything else",
        provenance=[Prov.ARITH.value],
    )


def _con_checks(ctx: CheckContext, conflicts: list[Conflict]) -> list[Finding]:
    if not ctx.is_array():
        return []
    ctx.mark("CON001")
    limit = int(ctx.registry.assumption("array_repeat_max", 11))
    out: list[Finding] = []
    for a, b in combinations(ctx.edit_set.guides, 2):
        sa, sb = a.norm_spacer(), b.norm_spacer()
        if not sa or not sb or sa == sb:
            continue
        lcs = longest_common_substring(sa, sb)
        if len(lcs) <= limit:
            continue
        out.append(Finding(
            check="CON001", tier=ctx.policy.array_repeat_tier, subjects=[a.id, b.id],
            headline=f"{a.id} & {b.id} — {len(lcs)} bp direct repeat in the array",
            facts=[f"shared substring: {lcs}",
                   "direct repeats in one construct recombine during cloning and "
                   "lentiviral packaging, dropping guides from the array",
                   "the repeated scaffold and promoter sequences are usually the "
                   "larger substrate; this check only compares spacers"],
            action="separate these guides into different constructs",
            provenance=[Prov.ARITH.value, Prov.ASSUMPTION.value],
            detail={"repeat": lcs},
        ))
    return out


# --------------------------------------------------------------------------
# set-level
# --------------------------------------------------------------------------

def _set_checks(ctx: CheckContext) -> list[Finding]:
    out: list[Finding] = []
    es = ctx.edit_set

    for idx, group in enumerate(es.concurrent_groups(), start=1):
        dsb = [g for g in group if ctx.makes_dsb(g)]
        n = len(dsb)
        if n < 2:
            continue
        ctx.mark("SET001")
        pairs = n * (n - 1) // 2
        tier = (Tier.HIGH if n >= ctx.policy.dsb_count_high else
                Tier.MED if n >= ctx.policy.dsb_count_warn else Tier.LOW)
        label = "" if len(es.concurrent_groups()) == 1 else f" in stage {idx}"
        facts = [
            f"{n} double-strand breaks at once{label} → {pairs} break pairs "
            f"that could be mis-joined",
            "pair count grows as n(n-1)/2, so risk outruns guide count: "
            "doubling the guides roughly quadruples the pairs",
        ]
        if n > 2:
            facts.append(f"dropping to {n - 1} breaks would leave "
                         f"{pluralise((n - 1) * (n - 2) // 2, 'pair')}")
        out.append(Finding(
            check="SET001", tier=tier,
            subjects=[g.id for g in dsb],
            headline=f"{n} concurrent double-strand breaks → {pairs} break pairs",
            facts=facts,
            action=("stage the edits, or convert some to base/prime edits"
                    if tier in (Tier.HIGH, Tier.MED) else None),
            provenance=[Prov.ARITH.value],
            detail={"breaks": n, "pairs": pairs},
        ))

    ctx.mark("SET002")
    ceiling = DELIVERY_GUIDE_CEILING.get(es.delivery.lower())
    if ceiling and len(es.guides) > ceiling and es.concurrent:
        out.append(Finding(
            check="SET002", tier=Tier.LOW,
            subjects=[g.id for g in es.guides],
            headline=f"{len(es.guides)} guides in one {es.delivery} delivery "
                     f"(advisory ceiling {ceiling})",
            facts=["nuclease becomes limiting and per-site editing drops",
                   "this ceiling is an assumption, not a measurement — titrate it"],
            provenance=[Prov.ASSUMPTION.value],
        ))

    ctx.mark("SET003")
    hdr = [g for g in es.guides if g.intent in {"hdr", "knock-in", "knockin"}]
    if len(hdr) > 1 and es.concurrent:
        out.append(Finding(
            check="SET003", tier=Tier.MED, subjects=[g.id for g in hdr],
            headline=f"{len(hdr)} simultaneous HDR events",
            facts=["repair templates and HDR machinery are shared and limiting",
                   "per-site knock-in efficiency typically falls well below the "
                   "product of the individual rates"],
            action="stage the knock-ins, and screen for both alleles explicitly",
            provenance=[Prov.ASSUMPTION.value],
        ))
    return out


def _gated_set_checks(ctx: CheckContext) -> None:
    ko = [g.gene for g in ctx.edit_set.guides
          if g.intent in {"knockout", "ko"} and g.gene]
    if ko:
        ctx.skip("SET004",
                 f"co-essentiality of {and_list(sorted(set(ko))[:4])} not checked",
                 "db:essential@depmap", subjects=[g.id for g in ctx.edit_set.guides])
