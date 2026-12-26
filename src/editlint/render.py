"""Render a report as text for a language model to read and reason about.

Design constraints, in priority order:

1. Severity first. The most serious finding is the first thing read.
2. Facts before advice. Every recommendation is preceded by the numbers that
   motivate it, so the reader can disagree with the conclusion.
3. Numbers carry units and separators. "41.5 kb" and "chr7:5,530,601" are
   read correctly; "41518" invites the reader to do arithmetic on it, and a
   language model doing arithmetic on coordinates is a liability.
4. What was NOT checked is part of the report, not an appendix. The footer is
   load-bearing: it is what stops "no flags" being read as "safe".
5. Terse. The reader may re-read this several times in a conversation.
"""

from __future__ import annotations

import textwrap
from typing import Iterable, Optional

from .model import TIER_RANK, Finding, LintReport, Tier, pluralise
from .registry import BY_ID
from .resources import Registry
from .staging import StagingPlan

GLYPH_UNICODE = {
    Tier.HIGH: "⛔",            # no-entry
    Tier.MED: "⚠️",       # warning
    Tier.LOW: "○ ",            # hollow circle + pad to 2 cols
    Tier.OK: "✅",              # check mark
    Tier.NA: "∅ ",             # empty set + pad
}

GLYPH_ASCII = {
    Tier.HIGH: "[!!]", Tier.MED: "[! ]", Tier.LOW: "[~ ]",
    Tier.OK: "[ok]", Tier.NA: "[--]",
}

TIER_WORD = {Tier.HIGH: "HIGH", Tier.MED: "MED", Tier.LOW: "LOW",
             Tier.OK: "OK", Tier.NA: "n/a"}

# A set of n guides yields O(n^2) pairwise findings. Measured, with guides
# packed into one locus: 25 guides give 628 findings and a 0.27 MB report, 100
# give 10,012 and 4.65 MB, 300 give 90,027 and 44.9 MB. Tiling screens really
# do use hundreds of guides, so this is reachable by ordinary use and not only
# by abuse, and over MCP a 45 MB string displaces the very conversation it was
# meant to inform. Past a few hundred findings the report has stopped being
# readable anyway, so the cap costs the reader nothing they would have used.
MAX_FINDINGS = 200


def _wrap(text: str, width: int, indent: str) -> list[str]:
    return textwrap.wrap(text, width=width, initial_indent=indent,
                         subsequent_indent=indent) or [indent + text]


def _headline(text: str, width: int) -> list[str]:
    """A headline line, with continuations hanging-indented under the glyph."""
    return textwrap.wrap(text, width=width, subsequent_indent="   ") or [text]


def _cap(items: list[Finding],
         budget: Optional[int]) -> tuple[list[Finding], int]:
    """Keep the `budget` most severe findings. Returns (kept, dropped).

    The sort is by tier alone and `sorted` is stable, so findings keep the
    order the engine emitted them in within a tier, and a HIGH is never
    dropped in favour of a LOW that happened to be generated first.
    """
    if budget is None or len(items) <= budget:
        return items, 0
    ordered = sorted(items, key=lambda f: TIER_RANK[f.tier])
    return ordered[:budget], len(items) - budget


def render(report: LintReport, registry: Optional[Registry] = None,
           width: int = 68, glyphs: str = "unicode",
           show_low: bool = True, plan: Optional[StagingPlan] = None,
           max_findings: Optional[int] = MAX_FINDINGS) -> str:
    g = GLYPH_ASCII if glyphs == "ascii" else GLYPH_UNICODE
    es = report.edit_set
    lines: list[str] = []

    # ---- header --------------------------------------------------------
    head = f"MULTIPLEX EDIT SET — {pluralise(len(es.guides), 'guide')}"
    if es.genome and es.genome != "unspecified":
        head += f", {es.genome}"
    if es.cell_line:
        head += f", {es.cell_line}"
    lines.append(head)
    if es.name:
        lines.append(es.name)

    meta = [f"{report.policy_name} policy"]
    if es.delivery != "unspecified":
        meta.append(es.delivery.upper() if len(es.delivery) <= 4 else es.delivery)
    groups = es.concurrent_groups()
    meta.append("all concurrent" if len(groups) == 1 else f"{len(groups)} stages")
    meta.append(f"set {es.fingerprint()}")
    lines.append(" · ".join(meta))

    # ---- findings with detail -------------------------------------------
    tiers = (Tier.HIGH, Tier.MED) + ((Tier.LOW,) if show_low else ())
    blocks = [f for f in report.findings if f.tier in tiers and not f.compact]
    compact = [f for f in report.findings if f.tier in tiers and f.compact]
    clean = [f for f in report.findings if f.tier is Tier.OK]

    # Detailed blocks get first call on the budget: they are the findings that
    # carry facts and a recommendation. Whatever is left goes to the one-liners.
    blocks, dropped_blocks = _cap(blocks, max_findings)
    left = None if max_findings is None else max(0, max_findings - len(blocks))
    brief, dropped_brief = _cap(compact + clean, left)

    for f in blocks:
        lines.append("")
        lines += _headline(f"{g[f.tier]} {TIER_WORD[f.tier]} — {f.headline}", width)
        for fact in f.facts:
            lines += _wrap(fact, width, "   ")
        if f.action:
            lines += _wrap(f"→ {f.action}", width, "   ")

    if brief:
        lines.append("")
    for f in brief:
        lines += _headline(f"{g[f.tier]} {f.headline}", width)

    # Constraint 4 at the top of this file: truncating in silence would make
    # "no flag above" a lie, which is the one thing this renderer must not do.
    # The engine computes OVERALL over every finding, so the counts stay true;
    # only the detail is withheld.
    dropped = dropped_blocks + dropped_brief
    if dropped:
        lines.append("")
        lines += _wrap(
            f"+ {dropped:,} further findings not shown - the report is capped "
            f"at {max_findings:,}. The counts in OVERALL below include them; "
            f"only their detail is withheld. Lint a smaller set, or raise "
            f"max_findings, to read them.", width, "")

    # ---- staging plan ---------------------------------------------------
    if plan is not None and plan.n_stages > 1:
        lines.append("")
        lines.append(f"STAGING — {plan.n_stages} stages resolve the blocking conflicts")
        for i, stage_ids in enumerate(plan.stages, start=1):
            lines += _wrap(f"stage {i}: {', '.join(stage_ids)}", width, "   ")
        if plan.remaining:
            lines += _wrap("unresolved: " + "; ".join(plan.remaining), width, "   ")

    # ---- verdict --------------------------------------------------------
    lines.append("")
    verdict = f"OVERALL — {report.verdict}"
    if report.unavailable:
        distinct = len({f.check for f in report.unavailable})
        verdict += f" · {pluralise(distinct, 'check')} could not run"
    lines.append(verdict)

    # ---- what was not checked -------------------------------------------
    if report.unavailable:
        lines += _not_checked(report.unavailable, registry, width)

    return "\n".join(lines)


def _not_checked(na: Iterable[Finding], registry: Optional[Registry],
                 width: int) -> list[str]:
    grouped: dict[str, list[Finding]] = {}
    for f in na:
        grouped.setdefault(f.blocked_on or "unknown", []).append(f)

    lines = ["NOT CHECKED — absence of a flag below is not evidence:"]
    for blocker, items in sorted(grouped.items(), key=lambda kv: -len(kv[1])):
        purpose = ""
        if registry is not None:
            purpose = registry.purpose(blocker.split(",")[0].strip())
        if not purpose or purpose == blocker:
            purpose = items[0].detail.get("purpose") or ""
            if isinstance(purpose, list):
                purpose = purpose[0] if purpose else ""
        checks = sorted({f.check for f in items})
        if not purpose:
            # Fall back to the checks' own titles. When several checks share a
            # blocker, naming only the first would mislabel the others.
            titles = [BY_ID[c].title.lower() for c in checks if c in BY_ID]
            purpose = " / ".join(titles[:2])
            if len(titles) > 2:
                purpose += f" (+{len(titles) - 2} more)"
        subjects = sorted({s for f in items for s in f.subjects})
        who = (f" for {len(subjects)} guides" if len(subjects) > 2
               else f" for {', '.join(subjects)}" if subjects else "")
        body = f"{blocker} — {purpose or 'required resource missing'}" \
               f" [{'/'.join(checks)}{who}]"
        lines += _wrap(body, width, "   ")

        # A check refused on its own grounds carries an explanation, and the
        # explanation is the point: "not applicable to this editor" is not
        # self-evident the way "table not installed" is.
        why = items[0].detail.get("why")
        if why:
            lines += _wrap(str(why), width, "      ")
        override = items[0].detail.get("override")
        if override:
            lines += _wrap(str(override), width, "      ")
    return lines


# --------------------------------------------------------------------------
# explain_check
# --------------------------------------------------------------------------

def render_check(check_id: str, width: int = 72) -> str:
    c = BY_ID[check_id.upper()]
    out = [f"{c.id} — {c.title}  ({c.scope.value}-level)", ""]

    def block(label: str, body: str) -> None:
        out.append(label)
        out.extend(_wrap(body, width, "   "))
        out.append("")

    block("ASKS", c.question)
    block("METHOD", c.method)
    block("THRESHOLDS", c.thresholds)
    block("DOES NOT TELL YOU", c.limits)
    out.append("PROVENANCE")
    out.extend(_wrap(", ".join(p.value for p in c.provenance), width, "   "))
    if c.requires:
        out.extend(_wrap("requires: " + ", ".join(c.requires), width, "   "))
    if c.citations:
        out.append("")
        out.append("SOURCES")
        for cite in c.citations:
            out.extend(_wrap(cite, width, "   "))
    return "\n".join(out).rstrip()


# --------------------------------------------------------------------------
# resources
# --------------------------------------------------------------------------

def render_resources(registry: Registry, width: int = 72) -> str:
    rows = registry.resource_rows()
    on = [r for r in rows if r["installed"]]
    off = [r for r in rows if not r["installed"]]
    lines = [f"RESOURCES — {len(on)} installed, {len(off)} missing", ""]
    if on:
        lines.append("INSTALLED")
        for r in on:
            suffix = f" ({r['rows']} rows)" if r.get("rows") else ""
            lines.extend(_wrap(f"{r['id']}{suffix} — {r['purpose']}", width, "   "))
            loaded = registry.tables.get(r["id"]) or registry.tracks.get(r["id"])
            prov = (loaded.provenance if loaded else {}) or {}
            if prov.get("values_from"):
                lines.extend(_wrap(f"values from {prov['values_from']}", width, "      "))
            if prov.get("cross_validated"):
                lines.extend(_wrap(f"cross-checked: {prov['cross_validated']}",
                                   width, "      "))
        lines.append("")

    if registry.verification_problems:
        lines.append("FAILED VERIFICATION (treated exactly like missing)")
        for rid, problem in sorted(registry.verification_problems.items()):
            lines.extend(_wrap(f"{rid} — {problem}", width, "   "))
        lines.append("")

    lines.append("MISSING (the checks below report n/a, never a guess)")
    for r in off:
        if r["id"] in registry.verification_problems:
            continue
        lines.extend(_wrap(f"{r['id']} — {r['purpose']}", width, "   "))
        lines.extend(_wrap(f"install: {r['install']}", width, "      "))
    if registry.source:
        lines += ["", f"manifest: {registry.source}"]
    return "\n".join(lines)


def render_plan(plan: StagingPlan, width: int = 68) -> str:
    lines = [f"STAGING PLAN — {plan.n_stages} "
             f"stage{'s' if plan.n_stages != 1 else ''}", ""]
    for i, ids in enumerate(plan.stages, start=1):
        lines.extend(_wrap(f"stage {i}: {', '.join(ids)}", width, "   "))
    lines.append("")
    lines.extend(_wrap(f"method: {plan.method}", width, ""))
    if plan.resolved:
        lines.append("")
        lines.append("resolved by staging:")
        for r in plan.resolved:
            lines.extend(_wrap(r, width, "   "))
    if plan.remaining:
        lines.append("")
        lines.append("NOT resolved by staging:")
        for r in plan.remaining:
            lines.extend(_wrap(r, width, "   "))
    if plan.n_stages > 1:
        lines.append("")
        lines.extend(_wrap(
            f"cost: {plan.n_stages} rounds of delivery, selection and expansion "
            "instead of one. Each round adds culture time and clonal "
            "bottlenecking; staging trades throughput for genome integrity.",
            width, ""))
    return "\n".join(lines)
