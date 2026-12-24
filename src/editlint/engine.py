"""Parsing and orchestration."""

from __future__ import annotations

from typing import Any, Optional

from . import (checks_interaction, checks_sequence, editors,
               policy as policy_mod, registry as registry_mod)
from .checks_interaction import Conflict
from .ctx import CheckContext, cut_site
from .model import (EditSet, Finding, Guide, LintReport, OffTarget, Scope,
                    Site, Tier)
from .resources import Registry
from .staging import StagingPlan, plan as plan_stages

VALID_INTENTS = {"knockout", "ko", "hdr", "knock-in", "knockin", "base-edit",
                 "prime-edit", "tag", "crispri", "crispra", "unspecified",
                 # Disrupting a regulatory element is a different design from
                 # knocking out a protein, and the checks that ask "would a
                 # frameshift here destroy the gene product" do not apply.
                 # The BCL11A erythroid enhancer is the canonical example.
                 "enhancer", "regulatory"}


class EditSetError(ValueError):
    """Raised with an actionable message; surfaced verbatim to the agent."""


# --------------------------------------------------------------------------
# parsing
# --------------------------------------------------------------------------

def _as_site(raw: Any, field: str) -> Optional[Site]:
    if raw is None or raw == "":
        return None
    if isinstance(raw, str):
        return Site.parse(raw)
    if isinstance(raw, dict):
        chrom = raw.get("chrom") or raw.get("chr")
        pos = raw.get("pos") or raw.get("position") or raw.get("start")
        if chrom is None or pos is None:
            raise EditSetError(f"{field}: need 'chrom' and 'pos'")
        return Site(str(chrom), int(pos), raw.get("strand"))
    raise EditSetError(f"{field}: expected 'chr7:5530601:+' or an object")


def _parse_offtarget(raw: Any, gid: str, i: int) -> OffTarget:
    where = f"guides[{gid}].offtargets[{i}]"
    if isinstance(raw, str):
        # compact form: "chr17:7676154:- 3mm TP53 intron 2"
        parts = raw.split()
        site = Site.parse(parts[0])
        mm = 0
        rest: list[str] = []
        for p in parts[1:]:
            low = p.lower()
            if low.endswith("mm") and low[:-2].isdigit():
                mm = int(low[:-2])
            else:
                rest.append(p)
        return OffTarget(site.chrom, site.pos, site.strand, mm,
                         gene=rest[0] if rest else None,
                         region=" ".join(rest[1:]) or None)
    if not isinstance(raw, dict):
        raise EditSetError(f"{where}: expected an object or a compact string")

    site = _as_site(raw.get("site"), where) if raw.get("site") else None
    chrom = raw.get("chrom") or raw.get("chr") or (site.chrom if site else None)
    pos = raw.get("pos") or raw.get("position") or (site.pos if site else None)
    if chrom is None or pos is None:
        raise EditSetError(f"{where}: need a 'site' or 'chrom'+'pos'")
    mm = raw.get("mismatches", raw.get("mm", raw.get("n_mismatches", 0)))

    # Off-target sequences are reported either as a bare 20 nt protospacer or
    # as a 23-mer with the PAM appended. Split the latter rather than feeding
    # a 23-mer to a scorer that expects 20.
    seq = (raw.get("sequence") or "").upper() or None
    pam = (raw.get("pam") or "").upper() or None
    if seq and pam is None and len(seq) == 23:
        seq, pam = seq[:20], seq[20:]

    return OffTarget(
        chrom=str(chrom), pos=int(pos),
        strand=raw.get("strand") or (site.strand if site else None),
        mismatches=int(mm), sequence=seq, pam=pam,
        gene=raw.get("gene"), region=raw.get("region"),
        cfd=raw.get("cfd"), source=raw.get("source", "user-supplied"),
    )


def parse_guide(raw: Any, index: int) -> Guide:
    if isinstance(raw, str):
        raw = {"spacer": raw}
    if not isinstance(raw, dict):
        raise EditSetError(f"guides[{index}]: expected an object or a spacer string")

    gid = str(raw.get("id") or raw.get("name") or f"g{index + 1}")
    intent = str(raw.get("intent", "knockout")).lower()
    if intent not in VALID_INTENTS:
        raise EditSetError(
            f"guides[{gid}].intent: {intent!r} is not one of "
            f"{', '.join(sorted(VALID_INTENTS))}"
        )

    g = Guide(
        id=gid,
        spacer=str(raw.get("spacer") or raw.get("sequence") or ""),
        pam=str(raw.get("pam") or ""),
        editor=str(raw.get("editor") or raw.get("nuclease") or "SpCas9"),
        site=_as_site(raw.get("site") or raw.get("target"), f"guides[{gid}].site"),
        cut_site=_as_site(raw.get("cut_site"), f"guides[{gid}].cut_site"),
        gene=raw.get("gene"),
        intent=intent,
        context=(raw.get("context") or "").upper() or None,
        context_cut_offset=raw.get("context_cut_offset"),
        notes=raw.get("notes"),
    )
    if "offtargets" in raw and raw["offtargets"] is not None:
        g.offtargets_supplied = True
        g.offtargets = [_parse_offtarget(o, gid, i)
                        for i, o in enumerate(raw["offtargets"] or [])]
    if not g.spacer and g.site is None:
        raise EditSetError(
            f"guides[{gid}]: needs at least a spacer or a site. With neither "
            "there is nothing to check."
        )
    return g


def parse_edit_set(raw: dict[str, Any]) -> EditSet:
    if not isinstance(raw, dict):
        raise EditSetError("edit_set must be an object")
    body = raw.get("edit_set") if isinstance(raw.get("edit_set"), dict) else raw
    guides_raw = raw.get("guides") or body.get("guides")
    if not guides_raw:
        raise EditSetError("edit_set.guides is required and must be non-empty")
    if not isinstance(guides_raw, list):
        raise EditSetError("edit_set.guides must be a list")

    guides = [parse_guide(g, i) for i, g in enumerate(guides_raw)]
    seen: set[str] = set()
    for g in guides:
        if g.id in seen:
            raise EditSetError(f"duplicate guide id {g.id!r}")
        seen.add(g.id)

    stages = body.get("stages")
    if isinstance(stages, dict):
        stages = {str(k): int(v) for k, v in stages.items()}
    elif isinstance(stages, list):
        stages = {gid: i for i, grp in enumerate(stages) for gid in grp}
    else:
        stages = None

    es = EditSet(
        guides=guides,
        name=body.get("name"),
        genome=str(body.get("genome") or "unspecified"),
        cell_line=body.get("cell_line") or body.get("cells"),
        delivery=str(body.get("delivery") or "unspecified").lower(),
        promoter=body.get("promoter"),
        concurrent=bool(body.get("concurrent", stages is None)),
        policy=str(body.get("policy") or "cell-line-ko"),
        stages=stages,
        notes=body.get("notes"),
    )
    policy_mod.get(es.policy)  # validate early, with a clear error
    return es


# --------------------------------------------------------------------------
# linting
# --------------------------------------------------------------------------

def _annotate_offtargets(es: EditSet, reg: Registry) -> int:
    """Fill in gene labels for off-target rows given as bare coordinates.

    Most people paste coordinates out of Cas-OFFinder without annotation, so
    the protected-locus screen would otherwise only catch off-targets they had
    already looked up — exactly the ones they already knew about. Rows
    annotated here are marked with their source, because a label this tool
    derived is a different claim from one the user supplied.
    """
    index = reg.genes()
    if index is None:
        return 0
    filled = 0
    for g in es.guides:
        for o in g.offtargets:
            if o.gene:
                continue
            hits = index.at(o.chrom, o.pos)
            if hits is None:
                continue
            # Prefer a gene whose CODING extent contains the site. A GENCODE
            # record inflated by a read-through transcript can cover hundreds
            # of kilobases, so record overlap alone would attribute a site to
            # a gene whose protein is nowhere near it.
            coding = [x for x in hits if x.protein_coding]
            inside_cds = [x for x in coding
                          if (ext := index.coding_extent(x.name))
                          and ext[0] <= o.pos <= ext[1]]
            pick = (inside_cds[0] if inside_cds else
                    coding[0] if coding else
                    hits[0] if hits else None)
            if pick is None:
                o.region = o.region or "intergenic"
                continue
            o.gene = pick.name
            o.gene_source = "db:genes@gencode"
            if not pick.protein_coding and not o.region:
                o.region = pick.biotype
            filled += 1
    return filled


def lint(es: EditSet, registry: Optional[Registry] = None,
         policy_name: Optional[str] = None
         ) -> tuple[LintReport, list[Conflict]]:
    reg = registry or Registry.load()
    pol = policy_mod.get(policy_name or es.policy)
    _annotate_offtargets(es, reg)
    ctx = CheckContext(edit_set=es, policy=pol, registry=reg)

    findings = checks_sequence.run(ctx)
    inter, conflicts = checks_interaction.run(ctx)
    findings += inter

    # A guide with nothing against it earns an explicit clean line. Set-level
    # findings are excluded from "flagged": every guide is a subject of the
    # break-pair arithmetic, which would otherwise suppress every clean line
    # in the report and lose a signal the reader wants.
    flagged: set[str] = set()
    for f in findings:
        if f.tier is Tier.OK:
            continue
        check = registry_mod.BY_ID.get(f.check)
        if check is not None and check.scope is Scope.SET:
            continue
        flagged.update(f.subjects)
    for g in es.guides:
        if g.id not in flagged:
            findings.append(Finding(
                check="-", tier=Tier.OK, subjects=[g.id],
                headline=f"{g.display} — no flags",
            ))

    findings.sort(key=lambda f: f.sort_key())
    ctx.na.sort(key=lambda f: (f.blocked_on or "", f.check))

    counts = {t.value: 0 for t in Tier}
    for f in findings:
        counts[f.tier.value] += 1
    counts[Tier.NA.value] = len(ctx.na)

    blocking = sum(1 for f in findings if pol.is_blocking(f.tier))
    warnings = sum(1 for f in findings
                   if f.tier in (Tier.HIGH, Tier.MED) and not pol.is_blocking(f.tier))

    if blocking:
        verdict = f"{blocking} blocking"
        if warnings:
            verdict += f", {warnings} warning" + ("s" if warnings != 1 else "")
    elif warnings:
        verdict = f"no blocking issues, {warnings} warning" + \
                  ("s" if warnings != 1 else "")
    else:
        verdict = "no blocking issues from the checks that ran"

    report = LintReport(
        edit_set=es, findings=findings, unavailable=ctx.na, counts=counts,
        verdict=verdict, blocking=blocking, policy_name=pol.name,
        ran_checks=sorted(ctx.ran),
    )
    return report, conflicts


# --------------------------------------------------------------------------
# staging
# --------------------------------------------------------------------------

def stage(es: EditSet, conflicts: list[Conflict],
          include: tuple[Tier, ...] = (Tier.HIGH,)) -> StagingPlan:
    edges, labels = [], {}
    for c in conflicts:
        if c.tier not in include:
            continue
        edges.append((c.a, c.b))
        labels[(c.a, c.b)] = f"{c.check} {c.a}-{c.b} ({c.reason})"
    return plan_stages([g.id for g in es.guides], edges, labels)


def cut_of(es: EditSet, gid: str) -> Optional[Site]:
    g = es.guide(gid)
    return cut_site(g, editors.get(g.editor))
