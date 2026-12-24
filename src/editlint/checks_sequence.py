"""Per-guide checks.

Most of this is what a single-guide tool already does, reimplemented here so
the set-level report is self-contained. The interesting work is in
checks_interaction.py.
"""

from __future__ import annotations

from typing import Optional

from . import editors, microhomology, scoring
from .ctx import (CheckContext, cut_site, gc_percent, hamming, longest_run,
                  revcomp)
from .model import Finding, Guide, Prov, Site, Tier, pluralise

CLONING_SITES = {"BsmBI": "CGTCTC", "BbsI": "GAAGAC"}


def run(ctx: CheckContext) -> list[Finding]:
    out: list[Finding] = []
    for g in ctx.edit_set.guides:
        out += _seq001_polyt(ctx, g)
        out += _seq002_gc(ctx, g)
        out += _seq003_homopolymer(ctx, g)
        out += _seq004_compatibility(ctx, g)
        out += _seq005_cloning(ctx, g)
        out += _seq006_hairpin(ctx, g)
        out += _chr_geometry(ctx, g)
        out += _off001_burden(ctx, g)
        out += _off002_watchlist(ctx, g)
        out += _off005_integrity(ctx, g)
        out += _off003_cfd(ctx, g)
        out += _off004_mit(ctx, g)
        out += _ont001(ctx, g)
        out += _ko001(ctx, g)
        out += _mh001(ctx, g)
        out += _mh002(ctx, g)
        _gated_guide_checks(ctx, g)
    return out


# --------------------------------------------------------------------------
# sequence hygiene
# --------------------------------------------------------------------------

def _seq001_polyt(ctx: CheckContext, g: Guide) -> list[Finding]:
    ctx.mark("SEQ001")
    sp = g.norm_spacer()
    if "TTTT" not in sp:
        return []
    pol3 = ctx.pol3_transcribed()
    if pol3 is False:
        return []
    tier = ctx.policy.polyt_tier if pol3 else Tier.LOW
    idx = sp.index("TTTT") + 1
    facts = [f"TTTT at spacer position {idx}; "
             f"RNA polymerase III terminates at this signal"]
    if pol3 is None:
        facts.append(f"delivery '{ctx.edit_set.delivery}' does not state a promoter; "
                     "this only matters if the guide is transcribed from U6/H1")
    return [Finding(
        check="SEQ001", tier=tier, subjects=[g.id],
        headline=f"{g.display} — Pol III termination signal in spacer",
        facts=facts,
        action="re-site the guide; a truncated sgRNA is not recoverable by dosing",
        provenance=[Prov.ARITH.value],
        detail={"position": idx},
    )]


def _seq002_gc(ctx: CheckContext, g: Guide) -> list[Finding]:
    ctx.mark("SEQ002")
    sp = g.norm_spacer()
    if not sp:
        return []
    lo, hi = ctx.registry.assumption("gc_window", [30, 80])
    gc = gc_percent(sp)
    if lo <= gc <= hi:
        return []
    return [Finding(
        check="SEQ002", tier=ctx.policy.gc_tier, subjects=[g.id],
        headline=f"{g.display} — GC content {gc:.0f}% (outside {lo}-{hi}%)",
        provenance=[Prov.ARITH.value, Prov.ASSUMPTION.value],
        detail={"gc": round(gc, 1)},
    )]


def _seq003_homopolymer(ctx: CheckContext, g: Guide) -> list[Finding]:
    ctx.mark("SEQ003")
    sp = g.norm_spacer()
    limit = int(ctx.registry.assumption("homopolymer_max", 4))
    base, run_len = longest_run(sp)
    if run_len <= limit:
        return []
    note = " (G-runs can form a G-quadruplex in the sgRNA)" if base == "G" else ""
    return [Finding(
        check="SEQ003", tier=ctx.policy.homopolymer_tier, subjects=[g.id],
        headline=f"{g.display} — run of {run_len} {base}{note}",
        provenance=[Prov.ARITH.value, Prov.ASSUMPTION.value],
        detail={"base": base, "run": run_len},
    )]


def _seq004_compatibility(ctx: CheckContext, g: Guide) -> list[Finding]:
    ctx.mark("SEQ004")
    ed = ctx.editor(g)
    out: list[Finding] = []
    sp = g.norm_spacer()

    if not editors.is_known(g.editor):
        out.append(Finding(
            check="SEQ004", tier=Tier.MED, subjects=[g.id],
            headline=f"{g.display} — editor '{g.editor}' not recognised",
            facts=["assumed to make a blunt double-strand break, which is the "
                   "conservative assumption for the interaction checks",
                   f"known editors: {', '.join(editors.known_names()[:6])}, ..."],
            action="name a known editor so the lesion type is right",
            provenance=[Prov.GIVEN.value],
        ))

    if sp:
        lo, hi = ed.spacer_len
        if not (lo <= len(sp) <= hi):
            out.append(Finding(
                check="SEQ004", tier=Tier.HIGH, subjects=[g.id],
                headline=f"{g.display} — spacer is {len(sp)} nt; "
                         f"{ed.name} accepts {lo}-{hi} nt",
                provenance=[Prov.ARITH.value, Prov.GIVEN.value],
            ))

    if not ed.requires_pam:
        # A PAM-independent system has nothing to validate, and asking for a
        # PAM would be the wrong question rather than a missing input.
        if g.pam:
            out.append(Finding(
                check="SEQ004", tier=Tier.MED, subjects=[g.id],
                headline=f"{g.display} — a PAM was supplied for {ed.name}, "
                         "which needs none",
                facts=[f"'{g.pam.upper()}' is not used: {ed.name} discriminates "
                       "by pairing two spacers against both strands, where Cas9 "
                       "uses a PAM plus one spacer",
                       "a stray PAM usually means the row was carried over from "
                       "a Cas9 design, so check the rest of the guide too"],
                action="drop the pam field, or confirm the editor is right",
                provenance=[Prov.GIVEN.value],
            ))
        if ed.paired_spacer:
            out.append(Finding(
                check="SEQ004", tier=Tier.LOW, subjects=[g.id],
                headline=f"{g.display} — {ed.name}'s paired-spacer guide is not "
                         "modelled in the sequence checks",
                facts=["the tigRNA carries two spacers engaging opposite "
                       "strands; GC content, homopolymers, hairpins and "
                       "cross-reactivity are computed over the whole sequence "
                       "as if it were one spacer",
                       "the interaction checks are unaffected — they work from "
                       "the cut coordinate, not the guide"],
                provenance=[Prov.ARITH.value],
            ))
    elif g.pam:
        if not editors.pam_matches(g.pam, ed.pam):
            out.append(Finding(
                check="SEQ004", tier=Tier.HIGH, subjects=[g.id],
                headline=f"{g.display} — PAM '{g.pam.upper()}' does not match "
                         f"{ed.name} ({ed.pam}, {ed.pam_side.replace('prime', chr(39))})",
                facts=["this enzyme cannot cut this site; it is not a matter of efficiency"],
                action="pick a different PAM-adjacent site, or a different ortholog",
                provenance=[Prov.ARITH.value, Prov.GIVEN.value],
            ))
    elif g.site is not None:
        ctx.skip("SEQ004", f"{g.display} — PAM not supplied, cannot be verified "
                           "against the genome", "db:genome@GRCh38", subjects=[g.id])
    return out


def _seq005_cloning(ctx: CheckContext, g: Guide) -> list[Finding]:
    if not ctx.is_cloned():
        return []
    ctx.mark("SEQ005")
    sp = g.norm_spacer()
    hits = []
    for enz, motif in CLONING_SITES.items():
        for seq, label in ((motif, "fwd"), (revcomp(motif), "rev")):
            if seq in sp:
                hits.append(f"{enz} site ({seq}, {label}) at position {sp.index(seq) + 1}")
    if not hits:
        return []
    return [Finding(
        check="SEQ005", tier=ctx.policy.cloning_site_tier, subjects=[g.id],
        headline=f"{g.display} — restriction site inside the spacer",
        facts=hits + ["the Golden Gate assembly will cut the insert"],
        action="clone this guide by a different route, or re-site it",
        provenance=[Prov.ARITH.value, Prov.ASSUMPTION.value],
    )]


def _seq006_hairpin(ctx: CheckContext, g: Guide) -> list[Finding]:
    ctx.mark("SEQ006")
    sp = g.norm_spacer()
    n = len(sp)
    if n < 16:
        return []
    found: Optional[tuple[int, int, int]] = None
    for k in range(min(10, n // 2), 5, -1):
        for i in range(0, n - k):
            for j in range(i + k + 4, n - k + 1):
                if sp[i:i + k] == revcomp(sp[j:j + k]):
                    found = (i, j, k)
                    break
            if found:
                break
        if found:
            break
    if not found:
        return []
    i, j, k = found
    seed = ctx.seed(g)
    seed_start = n - len(seed) if ctx.editor(g).pam_side == "3prime" else 0
    in_seed = (j + k > seed_start) if seed_start else (i < len(seed))
    tier = Tier.MED if in_seed else Tier.LOW
    facts = [f"{k} bp stem: {sp[i:i + k]} at position {i + 1} pairs with "
             f"{sp[j:j + k]} at position {j + 1}"]
    if in_seed:
        facts.append("the stem overlaps the PAM-proximal seed, which must pair with DNA")
    return [Finding(
        check="SEQ006", tier=tier, subjects=[g.id],
        headline=f"{g.display} — spacer can fold back on itself",
        facts=facts,
        provenance=[Prov.ARITH.value],
        detail={"stem": k, "in_seed": in_seed},
    )]


# --------------------------------------------------------------------------
# assembly geometry
# --------------------------------------------------------------------------

def _chr_geometry(ctx: CheckContext, g: Guide) -> list[Finding]:
    """CHR001 coordinate validity and CHR002 region sanity, from one 12 KB track."""
    from . import tracks as tracks_mod

    track = ctx.registry.centromere()
    if track is None:
        ctx.skip("CHR001", f"{g.display} — coordinate not validated against "
                           "the assembly", "db:centromere@GRCh38", subjects=[g.id])
        ctx.skip("CHR002", f"{g.display} — centromeric / acrocentric p-arm "
                           "location not checked", "db:centromere@GRCh38",
                 subjects=[g.id])
        return []

    site = g.cut_site or g.site
    if site is None:
        return []
    chrom, pos = site.chrom, site.pos
    ctx.mark("CHR001")

    geom = track.geometry(chrom)
    if geom is None:
        tier = Tier.HIGH if chrom in tracks_mod.PRIMARY else Tier.LOW
        return [Finding(
            check="CHR001", tier=tier, subjects=[g.id],
            headline=f"{g.display} — {chrom} is not a primary chromosome in "
                     f"{track.build}",
            facts=["geometry checks need a primary chromosome; alternative "
                   "haplotypes, patches and unplaced scaffolds are not covered",
                   "guides on those contigs are also hard to validate, because "
                   "the same locus usually appears on the primary assembly too"],
            action="confirm the contig is the one you mean to target",
            provenance=[Prov.DB.value, Prov.GIVEN.value],
        )]

    if track.out_of_bounds(chrom, pos):
        return [Finding(
            check="CHR001", tier=Tier.HIGH, subjects=[g.id],
            headline=f"{g.display} — {site} lies past the end of {chrom}",
            facts=[f"{chrom} is {geom.length:,} bp in {track.build}",
                   "this is an error in the input, not a risk in the design; "
                   "a wrong genome build is the usual cause"],
            action=f"re-check the coordinate against {track.build}",
            provenance=[Prov.DB.value, Prov.GIVEN.value],
            detail={"length": geom.length, "position": pos},
        )]

    ctx.mark("CHR002")
    arm = track.arm(chrom, pos)
    if arm == "centromere":
        return [Finding(
            check="CHR002", tier=Tier.HIGH, subjects=[g.id],
            headline=f"{g.display} — target is inside the {chrom} centromere",
            facts=[f"centromere spans {geom.cen_start:,}-{geom.cen_end:,} "
                   f"({track.build}); the target is at {pos:,}",
                   "centromeric alpha-satellite is tandem repeat, so a guide "
                   "that looks unique here is usually an artefact of an "
                   "incomplete reference",
                   "off-target prediction in this region is unreliable in a "
                   "way no specificity score reports"],
            action="re-site the guide outside the centromere",
            provenance=[Prov.DB.value],
            detail={"arm": arm, "centromere": [geom.cen_start, geom.cen_end]},
        )]

    if track.in_acrocentric_p_arm(chrom, pos):
        return [Finding(
            check="CHR002", tier=Tier.MED, subjects=[g.id],
            headline=f"{g.display} — target is on the acrocentric p-arm of {chrom}",
            facts=[f"the {chrom} centromere begins at {geom.cen_start:,} "
                   f"({track.build}), so the target at {pos:,} is on the "
                   "short arm proper",
                   "acrocentric short arms are largely rDNA and satellite "
                   "repeat, present in variable copy number between "
                   "individuals and poorly represented in the reference"],
            action="confirm this is deliberate; most targets here are mistakes",
            provenance=[Prov.DB.value],
            detail={"arm": arm},
        )]
    return []


# --------------------------------------------------------------------------
# off-targets, from the user's supplied list
# --------------------------------------------------------------------------

def _off001_burden(ctx: CheckContext, g: Guide) -> list[Finding]:
    if not g.offtargets_supplied:
        ctx.na.append(Finding(
            check="OFF001", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — no off-target list supplied",
            blocked_on="user-supplied off-target list",
            provenance=[Prov.GIVEN.value],
            detail={"how": "run Cas-OFFinder / CRISPOR and pass the rows as "
                           "guides[].offtargets, or set offtargets: [] to assert "
                           "you have checked and found none"},
        ))
        return []
    ctx.mark("OFF001")
    ceiling = ctx.policy.offtarget_mismatch_ceiling
    near = [o for o in g.offtargets if o.mismatches <= ceiling]
    if not near:
        return []
    buckets: dict[int, int] = {}
    for o in near:
        buckets[o.mismatches] = buckets.get(o.mismatches, 0) + 1
    spread = ", ".join(f"{buckets[m]} at {m} mm" for m in sorted(buckets))
    tier = (Tier.MED if len(near) >= ctx.policy.offtarget_count_warn else Tier.LOW)
    facts = [f"{pluralise(len(near), 'site')} at <={ceiling} mismatches ({spread})"]
    annotated = [o for o in near if o.gene]
    if annotated:
        facts.append("in: " + ", ".join(
            sorted({f"{o.gene}{' ' + o.region if o.region else ''}"
                    for o in annotated})[:4]))
    return [Finding(
        check="OFF001", tier=tier, subjects=[g.id],
        headline=f"{g.display} — off-target burden",
        facts=facts,
        action=("re-site the guide, or switch to a high-fidelity variant"
                if not ctx.editor(g).high_fidelity else
                "already a high-fidelity variant; consider re-siting"),
        provenance=[Prov.GIVEN.value, Prov.ARITH.value],
        detail={"buckets": buckets},
    )]


def _off002_watchlist(ctx: CheckContext, g: Guide) -> list[Finding]:
    if not g.offtargets_supplied:
        # The same silence XRX002 and XRX003 used to keep. "No off-target in a
        # protected locus" is the single most reassuring line this tool can
        # print, so it must never be implied by the absence of rows to screen.
        ctx.na.append(Finding(
            check="OFF002", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — protected loci not screened",
            blocked_on="user-supplied off-target list",
            provenance=[Prov.GIVEN.value],
            detail={"why": "the screen intersects your off-target rows with "
                           "the watchlist. With no rows there is nothing to "
                           "intersect, which is not the same as nothing being "
                           "in a protected locus.",
                    "how": "pass guides[].offtargets, or offtargets: [] to "
                           "assert a search found none"},
        ))
        return []
    ctx.mark("OFF002")
    watch = {w.upper() for w in ctx.registry.assumption("watchlist", [])}
    ceiling = ctx.policy.offtarget_mismatch_ceiling
    hits = [o for o in g.offtargets
            if o.mismatches <= ceiling and o.gene and o.gene.upper() in watch]
    if not hits:
        return []
    facts = [f"{o.label()} at {o.mismatches} mismatches" for o in hits[:4]]
    derived = [o for o in hits if o.gene_source != "user-supplied"]
    if derived:
        facts.append(f"{pluralise(len(derived), 'gene label')} above came from "
                     "db:genes@gencode, not from your off-target table")
    facts.append("watchlist is a built-in placeholder, not a curated clinical list")
    return [Finding(
        check="OFF002", tier=ctx.policy.watchlist_tier, subjects=[g.id],
        headline=f"{g.display} — off-target in a protected locus",
        facts=facts,
        action="re-site the guide; an off-target here is hard to argue away later",
        provenance=[Prov.GIVEN.value, Prov.ASSUMPTION.value],
        detail={"genes": sorted({o.gene for o in hits if o.gene})},
    )]


# --------------------------------------------------------------------------
# table-backed scores
# --------------------------------------------------------------------------

def _off_rows(ctx: CheckContext, g: Guide) -> list:
    """Off-target rows usable by a sequence-level scorer."""
    ceiling = ctx.policy.offtarget_mismatch_ceiling
    return [o for o in g.offtargets
            if o.mismatches <= ceiling and o.sequence and o.pam]


def _fitted_scores_apply(ctx: CheckContext, g: Guide,
                         check: str, what: str) -> bool:
    """Gate a fitted score on how far the editor is from SpCas9.

    A table being installed means the numbers are available, not that they
    mean anything for this editor. The scores were measured on SpCas9 with an
    NGG PAM and a 20-nt spacer; applied to a different PAM, a different
    geometry or a PAM-free system they return a float that indexes nothing.

    Everywhere else this tool reports n/a when it cannot get valid inputs, so
    it does the same here rather than emitting a number under a caveat.
    """
    verdict, reason = editors.score_applicability(ctx.editor(g))
    if verdict == "ok":
        return True
    if verdict == "extrapolated" and ctx.registry.assumption(
            "allow_extrapolated_scores", False):
        return True

    override = ("" if verdict == "refuse" else
                " Set assumptions.allow_extrapolated_scores to compute it anyway.")
    ctx.na.append(Finding(
        check=check, tier=Tier.NA, subjects=[g.id],
        headline=f"{g.display} — {what} does not apply to {ctx.editor(g).name}",
        blocked_on=f"editor {ctx.editor(g).name}",
        provenance=[Prov.TABLE.value],
        detail={"why": reason, "fit_class": ctx.editor(g).fit_class,
                "override": override.strip() or None},
    ))
    return False


def _off005_integrity(ctx: CheckContext, g: Guide) -> list[Finding]:
    if not g.offtargets_supplied:
        return []
    ctx.mark("OFF005")
    spacer = g.norm_spacer()
    bad = []
    for o in g.offtargets:
        seen = o.observed_mismatches(spacer)
        if seen is not None and seen != o.mismatches:
            bad.append(f"{o.site}: declared {o.mismatches}, sequence shows {seen}")
    if not bad:
        return []
    return [Finding(
        check="OFF005", tier=Tier.MED, subjects=[g.id],
        headline=f"{g.display} — off-target rows disagree with their sequences",
        facts=bad[:4] + ["every score computed from these rows is suspect; the "
                         "tool cannot tell which value is wrong"],
        action="re-export the off-target table from the search tool",
        provenance=[Prov.GIVEN.value, Prov.ARITH.value],
        detail={"rows": bad},
    )]


def _off003_cfd(ctx: CheckContext, g: Guide) -> list[Finding]:
    tid = "table:cfd@doench2016"
    table = ctx.registry.table(tid)
    if table is None:
        ctx.skip("OFF003", f"{g.display} — specificity not CFD-weighted",
                 tid, subjects=[g.id])
        return []
    if not _fitted_scores_apply(ctx, g, "OFF003", "CFD weighting"):
        return []
    if not g.offtargets_supplied:
        return []

    rows = _off_rows(ctx, g)
    if not rows:
        ctx.na.append(Finding(
            check="OFF003", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — CFD needs off-target sequences, not just coordinates",
            blocked_on="guides[].offtargets[].sequence",
            provenance=[Prov.GIVEN.value],
            detail={"how": "include the off-target protospacer per row, either "
                           "as a 20 nt 'sequence' plus 'pam', or as a 23-mer "
                           "'sequence' which is split automatically"},
        ))
        return []

    ctx.mark("OFF003")
    scored, problems = [], []
    for o in rows:
        value, problem = scoring.cfd(g.norm_spacer(), o.sequence, o.pam, table)
        if problem:
            problems.append(f"{o.site}: {problem}")
        else:
            scored.append((value, o))

    if not scored:
        return [Finding(
            check="OFF003", tier=Tier.LOW, subjects=[g.id],
            headline=f"{g.display} — CFD could not be computed for any off-target",
            facts=problems[:3],
            provenance=[Prov.TABLE.value],
        )]

    spec, _ = scoring.cfd_specificity([v for v, _ in scored])
    scored.sort(key=lambda pair: -pair[0])
    worst_v, worst_o = scored[0]
    tier = (Tier.MED if spec is not None and spec < ctx.policy.specificity_floor
            else Tier.LOW)
    facts = [
        f"aggregate CFD specificity {spec:.0f}/100 over "
        f"{len(scored)} scored site{'s' if len(scored) != 1 else ''} "
        f"(floor {ctx.policy.specificity_floor:.0f} under {ctx.policy.name})",
        f"highest-scoring off-target: {worst_o.label()} at CFD {worst_v:.3f}",
    ]
    if problems:
        facts.append(f"{len(problems)} row(s) could not be scored")
    facts.append("CFD was fitted for SpCas9 with NGG; for another ortholog or a "
                 "high-fidelity variant it is unvalidated")
    return [Finding(
        check="OFF003", tier=tier, subjects=[g.id],
        headline=f"{g.display} — CFD specificity {spec:.0f}/100",
        facts=facts,
        action=("re-site the guide; the weighted specificity is below the "
                "policy floor" if tier is Tier.MED else None),
        provenance=[Prov.TABLE.value, Prov.GIVEN.value],
        detail={"specificity": round(spec, 2),
                "sites": [{"site": str(o.site), "cfd": round(v, 4)}
                          for v, o in scored[:5]]},
    )]


def _off004_mit(ctx: CheckContext, g: Guide) -> list[Finding]:
    tid = "table:mit@hsu2013"
    table = ctx.registry.table(tid)
    if table is None:
        ctx.skip("OFF004", f"{g.display} — MIT specificity not scored",
                 tid, subjects=[g.id])
        return []
    if not _fitted_scores_apply(ctx, g, "OFF004", "the MIT weighting"):
        return []
    if not g.offtargets_supplied:
        return []

    rows = [o for o in g.offtargets
            if o.mismatches <= ctx.policy.offtarget_mismatch_ceiling and o.sequence]
    if not rows:
        return []       # OFF003 already reports the missing-sequence case

    ctx.mark("OFF004")
    hits = []
    for o in rows:
        value, problem = scoring.mit_hit_score(g.norm_spacer(), o.sequence, table)
        if not problem:
            hits.append(value)
    if not hits:
        return []

    spec, _ = scoring.mit_specificity(hits)
    tier = (Tier.MED if spec is not None and spec < ctx.policy.specificity_floor
            else Tier.LOW)
    return [Finding(
        check="OFF004", tier=tier, subjects=[g.id],
        headline=f"{g.display} — MIT specificity {spec:.0f}/100",
        facts=[f"over {len(hits)} scored site{'s' if len(hits) != 1 else ''}; "
               f"floor {ctx.policy.specificity_floor:.0f} under {ctx.policy.name}",
               "superseded by CFD (OFF003); reported because many published "
               "guide sets were selected with it. Where they disagree, prefer CFD"],
        provenance=[Prov.TABLE.value, Prov.GIVEN.value],
        detail={"specificity": round(spec, 2)},
    )]


def _ont001(ctx: CheckContext, g: Guide) -> list[Finding]:
    tid = "table:ontarget@doench2014"
    table = ctx.registry.table(tid)
    if table is None:
        ctx.skip("ONT001", f"{g.display} — on-target efficiency not scored",
                 tid, subjects=[g.id])
        return []
    if ctx.editor(g).lesion == "none":
        return []
    if not _fitted_scores_apply(ctx, g, "ONT001", "Rule Set 1"):
        return []

    if not g.context:
        ctx.na.append(Finding(
            check="ONT001", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — on-target score needs sequence context",
            blocked_on="db:genome@GRCh38 or guides[].context",
            provenance=[Prov.DB.value],
            detail={"how": "supply the 30-mer context (4 nt + spacer + PAM + "
                           "3 nt) as guides[].context, or install the genome"},
        ))
        return []

    ctx.mark("ONT001")
    seq30, problem = scoring.thirty_mer(g.context, g.norm_spacer())
    if problem:
        ctx.na.append(Finding(
            check="ONT001", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — on-target score not computed",
            blocked_on="guides[].context", provenance=[Prov.GIVEN.value],
            detail={"why": problem},
        ))
        return []

    score, problem = scoring.ruleset1(seq30, table)
    if problem:
        ctx.na.append(Finding(
            check="ONT001", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — on-target score not computed",
            blocked_on=tid, provenance=[Prov.TABLE.value],
            detail={"why": problem},
        ))
        return []

    tier = Tier.MED if score < ctx.policy.ontarget_floor else Tier.LOW
    return [Finding(
        check="ONT001", tier=tier, subjects=[g.id],
        headline=f"{g.display} — on-target score {score:.0f}/100 (Rule Set 1)",
        facts=[f"floor {ctx.policy.ontarget_floor:.0f} under {ctx.policy.name}",
               "predicts CUTTING, not knockout, and was fitted on one library, "
               "cell type and construct — it transfers poorly to other "
               "delivery formats"],
        action=("consider a different guide; predicted cutting is below the "
                "policy floor" if tier is Tier.MED else None),
        provenance=[Prov.TABLE.value],
        detail={"score": round(score, 1), "context_30mer": seq30},
    )]


# --------------------------------------------------------------------------
# microhomology
# --------------------------------------------------------------------------

def _context_cut(ctx: CheckContext, g: Guide) -> tuple[Optional[int], Optional[str]]:
    """Resolve the cut index inside the supplied context, or say why not."""
    ed = ctx.editor(g)
    if not g.context:
        return None, "no context sequence supplied"
    if g.context_cut_offset is not None:
        return int(g.context_cut_offset), None
    cut = microhomology.locate_cut(g.context, g.norm_spacer(), ed.cut_offset or 17)
    if cut is None:
        return None, ("the spacer is not present exactly once in the context, "
                      "so the cut index is ambiguous")
    return cut, None


def _mh001(ctx: CheckContext, g: Guide) -> list[Finding]:
    if g.intent not in {"knockout", "ko"}:
        return []
    ed = ctx.editor(g)
    if ed.lesion != "dsb":
        return []

    # MH002 is the published, weighted version of this. When its table is
    # installed it supersedes the unweighted fraction entirely — reporting
    # both would put two different pattern counts in one report, because the
    # two use different (and individually correct) deduplication criteria.
    if ctx.registry.table("table:mh_pattern@bae2014") is not None:
        return []

    if not g.context:
        ctx.na.append(Finding(
            check="MH001", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — no sequence context for microhomology",
            blocked_on="db:genome@GRCh38 or guides[].context",
            provenance=[Prov.DB.value],
            detail={"how": "supply ~80 nt of plus-strand sequence around the cut "
                           "as guides[].context, or install db:genome@GRCh38"},
        ))
        return []

    cut, problem = _context_cut(ctx, g)
    if cut is None:
        return [Finding(
            check="MH001", tier=Tier.LOW, subjects=[g.id],
            headline=f"{g.display} — cut index could not be established",
            facts=[problem or "", "no patterns were enumerated"],
            action="supply guides[].context_cut_offset explicitly",
            provenance=[Prov.GIVEN.value],
        )]

    ctx.mark("MH001")
    patterns = microhomology.enumerate_patterns(g.context, cut)
    s = microhomology.summarise(patterns)
    if not patterns:
        return [Finding(
            check="MH001", tier=Tier.LOW, subjects=[g.id],
            headline=f"{g.display} — no microhomology found near the cut",
            facts=["MMEJ-mediated deletions are unlikely to dominate here"],
            provenance=[Prov.ARITH.value],
        )]
    frac = s["fraction"] or 0.0
    return [Finding(
        check="MH001", tier=Tier.LOW, subjects=[g.id],
        headline=f"{g.display} — {s['patterns']} microhomology patterns, "
                 f"{frac * 100:.0f}% frame-shifting (unweighted)",
        facts=[f"longest microhomology {s['longest_mh']} bp; "
               f"{s['out_of_frame']} of {s['patterns']} patterns shift the frame",
               "this fraction is UNWEIGHTED and is not an outcome frequency"],
        provenance=[Prov.ARITH.value],
        detail=s,
    )]


# --------------------------------------------------------------------------
# checks that need resources we do not have
# --------------------------------------------------------------------------

def _mh002(ctx: CheckContext, g: Guide) -> list[Finding]:
    if g.intent not in {"knockout", "ko"} or ctx.editor(g).lesion != "dsb":
        return []
    tid = "table:mh_pattern@bae2014"
    table = ctx.registry.table(tid)
    if table is None:
        ctx.skip("MH002", f"{g.display} — weighted out-of-frame score not computed",
                 tid, subjects=[g.id])
        return []
    # These used to defer to MH001, which reports the same two gaps. But MH001
    # bows out above whenever THIS table is installed, so with the table
    # present each check left the other to it and the report said nothing
    # about microhomology at all. Installing a table must not remove a
    # finding.
    if not g.context:
        ctx.na.append(Finding(
            check="MH002", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — no sequence context for microhomology",
            blocked_on="db:genome@GRCh38 or guides[].context",
            provenance=[Prov.DB.value],
            detail={"how": "supply ~80 nt of plus-strand sequence around the "
                           "cut as guides[].context, or install "
                           "db:genome@GRCh38"},
        ))
        return []

    cut, problem = _context_cut(ctx, g)
    if cut is None:
        ctx.na.append(Finding(
            check="MH002", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — cut index within the context could not "
                     "be established",
            blocked_on="guides[].context_cut_offset",
            provenance=[Prov.GIVEN.value],
            detail={"why": problem or "the spacer was not found exactly once "
                                      "in the supplied context",
                    "how": "supply guides[].context_cut_offset explicitly"},
        ))
        return []

    result, problem = scoring.bae_microhomology(g.context, cut, table)
    if problem or result is None:
        ctx.na.append(Finding(
            check="MH002", tier=Tier.NA, subjects=[g.id],
            headline=f"{g.display} — weighted out-of-frame score not computed",
            blocked_on=tid, provenance=[Prov.TABLE.value],
            detail={"why": problem},
        ))
        return []

    ctx.mark("MH002")
    if result.patterns == 0:
        return [Finding(
            check="MH002", tier=Tier.LOW, subjects=[g.id],
            headline=f"{g.display} — no microhomology patterns to weight",
            provenance=[Prov.TABLE.value],
        )]

    floor = float(ctx.registry.assumption("oof_floor", 50))
    oof = result.out_of_frame
    tier = Tier.MED if oof < floor else Tier.LOW
    top = result.top[0] if result.top else None
    facts = [
        f"microhomology score {result.mh_score:.0f}; "
        f"{result.patterns} patterns after removing nested duplicates",
        f"higher favours knockout; below {floor:.0f} in-frame deletions "
        "dominate and a frameshift is less likely",
    ]
    if top:
        facts.append(f"strongest pattern: {top['mh']} ({top['mh_len']} bp "
                     f"microhomology, {top['del_len']} bp deletion, "
                     f"{top['frame']}-frame)")
    facts.append("models MMEJ only; it ignores the +1 insertions that dominate "
                 "at many sites, so a low score is not a prediction of failure")
    return [Finding(
        check="MH002", tier=tier, subjects=[g.id],
        headline=f"{g.display} — out-of-frame score {oof:.0f}/100 (weighted)",
        facts=facts,
        action=("consider a different cut site if a clean frameshift matters"
                if tier is Tier.MED else None),
        provenance=[Prov.TABLE.value, Prov.GIVEN.value],
        detail={"out_of_frame": round(oof, 1),
                "mh_score": round(result.mh_score, 1),
                "patterns": result.patterns, "top": result.top},
    )]


def _ko001(ctx: CheckContext, g: Guide) -> list[Finding]:
    """Will a frameshift at this cut actually destroy the protein?"""
    if g.intent not in {"knockout", "ko"} or not ctx.makes_dsb(g):
        return []
    index = ctx.registry.genes()
    if index is None:
        ctx.skip("KO001", f"{g.display} — cut position within the CDS not checked",
                 "db:genes@gencode", subjects=[g.id])
        return []

    cut = g.cut_site or cut_site(g, ctx.editor(g)) or g.site
    if cut is None:
        return []

    # Prefer the gene the cut actually lands in over the declared label: a
    # mismatch between the two is itself worth reporting.
    here = index.at(cut.chrom, cut.pos) or []
    coding = [x for x in here if x.protein_coding]
    target = None
    if g.gene and any(x.name == g.gene for x in coding):
        target = next(x for x in coding if x.name == g.gene)
    elif coding:
        target = coding[0]

    if target is None:
        ctx.mark("KO001")
        labelled = f" labelled {g.gene}" if g.gene else ""
        return [Finding(
            check="KO001", tier=Tier.MED, subjects=[g.id],
            headline=f"{g.display} — cut is not inside any protein-coding gene",
            facts=[f"{cut} lies in "
                   + (", ".join(f"{x.name} ({x.biotype})" for x in here[:3])
                      if here else "no annotated gene")
                   + f" ({index.release})",
                   f"the guide is marked as a knockout{labelled}, but a "
                   "frameshift outside a coding sequence will not remove a "
                   "protein"],
            action="confirm the target, or change the intent",
            provenance=[Prov.DB.value],
            detail={"genes_here": [x.name for x in here]},
        )]

    ctx.mark("KO001")
    pos = index.cds_position(target.name, cut.pos)
    if pos is None:
        return [Finding(
            check="KO001", tier=Tier.LOW, subjects=[g.id],
            headline=f"{g.display} — no canonical coding model for {target.name}",
            facts=[f"the gene is annotated protein-coding in {index.release} "
                   "but no MANE or canonical transcript was captured",
                   "the cut position within the CDS could not be established"],
            provenance=[Prov.DB.value],
        )]

    if not pos.in_cds:
        return [Finding(
            check="KO001", tier=Tier.MED, subjects=[g.id],
            headline=f"{g.display} — cut is outside the coding sequence of "
                     f"{target.name}",
            facts=[f"{cut} falls in an intron or UTR of {pos.transcript}"
                   + (" (MANE Select)" if pos.mane else " (Ensembl canonical)"),
                   f"the CDS is {pos.cds_length:,} bp over "
                   f"{pluralise(pos.n_exons, 'exon')}",
                   "an indel here is unlikely to disrupt the protein unless it "
                   "breaks a splice site, which this check does not test",
                   "if you are disrupting a regulatory element rather than the "
                   "protein, set intent to 'enhancer' and this check will not "
                   "apply"],
            action="move the cut into an early coding exon, or correct the intent",
            provenance=[Prov.DB.value],
            detail={"in_cds": False, "transcript": pos.transcript},
        )]

    frac = pos.fraction or 0.0
    facts = [
        f"cut at {frac * 100:.0f}% through the {pos.cds_length:,} bp CDS of "
        f"{pos.transcript}" + (" (MANE Select)" if pos.mane else ""),
        f"exon {pos.exon_index} of {pos.n_exons}, {pos.exon_length:,} bp",
    ]
    tier = Tier.LOW
    action = None

    if frac > 0.80:
        tier = Tier.MED
        facts.append("a frameshift this late leaves most of the protein "
                     "intact, and truncations near the C-terminus are "
                     "frequently still functional")
        action = "move the cut into an earlier exon"
    elif frac < 0.05:
        facts.append("very close to the start codon; re-initiation at a "
                     "downstream ATG can rescue expression, which this check "
                     "does not model")

    if pos.exon_is_frame_preserving:
        facts.append(f"exon {pos.exon_index} is {pos.exon_length:,} bp, a "
                     "multiple of three — skipping it would preserve the frame "
                     "downstream, a documented escape from knockout")
        if tier is Tier.LOW:
            tier = Tier.MED
            action = action or "prefer an exon whose length is not a multiple of three"

    facts.append("does not model nonsense-mediated decay escape, alternative "
                 "transcripts, or whether a truncated protein retains function")

    return [Finding(
        check="KO001", tier=tier, subjects=[g.id],
        headline=f"{g.display} — cut at {frac * 100:.0f}% of the "
                 f"{target.name} CDS",
        facts=facts, action=action,
        provenance=[Prov.DB.value],
        detail={"fraction": round(frac, 3), "cds_length": pos.cds_length,
                "exon": pos.exon_index, "exon_length": pos.exon_length,
                "transcript": pos.transcript, "mane": pos.mane},
    )]


def _gated_guide_checks(ctx: CheckContext, g: Guide) -> None:
    cell = ctx.edit_set.cell_line or "cell line"
    ctx.skip("CTX001", f"{g.display} — chromatin accessibility in {cell} not checked",
             "db:atac@cell-line", subjects=[g.id])
    ctx.skip("CTX002", f"{g.display} — locus copy number in {cell} not checked",
             "db:karyotype@cellosaurus", subjects=[g.id])
