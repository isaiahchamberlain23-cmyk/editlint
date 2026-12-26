"""MCP server. A thin adapter over the engine — no logic lives here.

Six tools, shaped around what an agent actually needs at each moment in a
conversation:

    lint_edit_set         the main pass; returns the report as text
    explain_check         why a finding fired, with method and citation
    plan_staging          turn conflicts into a delivery schedule
    propose_alternatives  candidate replacement guides in a locus
    list_resources        what is installed, so provenance is inspectable
    list_checks           the index of everything that could be checked

Run with:  python -m editlint.server
"""

from __future__ import annotations

import json
from typing import Any, Optional

try:
    from mcp.server.fastmcp import FastMCP
except ModuleNotFoundError as exc:          # pragma: no cover - install-path only
    # `mcp` is an extra, not a dependency: it carries ~30 transitive packages
    # that the CLI and the engine have no use for. Say so plainly rather than
    # letting a bare ModuleNotFoundError imply the install is broken.
    raise ModuleNotFoundError(
        "editlint's MCP server needs the 'mcp' extra, which is not installed. "
        "Install it with:  pip install 'editlint[mcp]'\n"
        "The CLI (`editlint lint`) and the library need no dependencies and "
        "work without it."
    ) from exc

from . import engine
from .alternatives import render as render_candidates, scan
from .model import Site, Tier
from .registry import all_checks, get as get_check
from .render import (MAX_FINDINGS, render as render_report, render_check,
                     render_plan, render_resources)
from .resources import Registry

INSTRUCTIONS = """
editlint checks a SET of genome-editing guides for the failure modes
that only exist because the guides are delivered together: concurrent
double-strand break pairs, shared off-target loci, guide cross-reactivity,
construct recombination, and the combinatorial growth of break pairs.

It is deterministic. Every number is arithmetic on the submitted input, a
lookup in a cited table, or a stated assumption, and each one is tagged with
which. It is a layer ON TOP of per-guide tools such as CRISPOR or
Cas-OFFinder, not a replacement: supply their off-target output and this tool
analyses the interactions they cannot see.

Reading the output:
  - "no flags" means the checks that RAN found nothing. It does not mean safe.
  - The NOT CHECKED footer is part of the report. Quote it when summarising.
  - Severity tiers are an ordering, not probabilities. Do not convert them.
  - Quote the tool's numbers verbatim. Do not recompute distances yourself.
  - Call explain_check before explaining why a finding matters.
""".strip()

mcp = FastMCP("editlint", instructions=INSTRUCTIONS)

_REGISTRY: Optional[Registry] = None


def _registry() -> Registry:
    global _REGISTRY
    if _REGISTRY is None:
        _REGISTRY = Registry.load()
    return _REGISTRY


def _invalid(exc: Exception) -> str:
    return (f"EDIT SET NOT VALID — {exc}\n\n"
            "Fix the edit set and call again. The minimum useful guide is "
            "{\"id\": \"g1\", \"spacer\": \"...\", \"site\": \"chr7:5530601:+\"}; "
            "without coordinates the interaction checks cannot run at all.")


# --------------------------------------------------------------------------

@mcp.tool()
def lint_edit_set(
    edit_set: dict[str, Any],
    policy: Optional[str] = None,
    detail: str = "text",
    include_low: bool = True,
    width: int = 68,
) -> str:
    """Check a multiplex edit set and return the findings as a report.

    This is the main entry point. Run it before discussing a guide set.

    edit_set: an object with `guides` (a list) and optionally `genome`,
      `cell_line`, `delivery` (rnp | plasmid | plasmid-array | lentiviral |
      lentiviral-array | aav | mrna), `promoter`, `concurrent`, `policy`,
      `stages`. Each guide takes `id`, `spacer`, `pam`, `editor`, `site`
      ("chr7:5530601:+", the LEFTMOST coordinate of the protospacer),
      `gene`, `intent` (knockout | hdr | base-edit | prime-edit | tag |
      crispri), `context` (plus-strand sequence around the cut, for
      microhomology), and `offtargets` (rows from Cas-OFFinder / CRISPOR;
      an empty list asserts you searched and found none, which is different
      from omitting the key).
    policy: research-screen | cell-line-ko | therapeutic. Overrides the set's
      own policy. Changes thresholds only, never the measurements.
    detail: "text" (default, for reading), "json" (structured findings), or
      "both".
    include_low: keep LOW-severity findings. Set false for a short report.
    """
    try:
        es = engine.parse_edit_set(edit_set)
    except (engine.EditSetError, ValueError) as exc:
        return _invalid(exc)

    reg = _registry()
    report, conflicts = engine.lint(es, reg, policy)
    plan = engine.stage(es, conflicts)

    text = render_report(report, reg, width=width, show_low=include_low,
                         plan=plan if plan.n_stages > 1 else None)
    # The JSON paths need the same cap as the text one. Without it, a `detail`
    # of "json" or "both" hands back every finding - the 45 MB case this cap
    # exists to prevent, reachable by setting one argument.
    if detail == "json":
        return json.dumps(report.to_dict(MAX_FINDINGS), indent=2)
    if detail == "both":
        return text + "\n\n--- structured ---\n" + json.dumps(
            report.to_dict(MAX_FINDINGS))
    return text


@mcp.tool()
def explain_check(check_id: str) -> str:
    """Explain one check: what it asks, how it is computed, its thresholds,
    what it does NOT establish, and its sources.

    Call this before telling a researcher why a finding matters, rather than
    reconstructing the reasoning. The "DOES NOT TELL YOU" section is the part
    to carry into any summary.

    check_id: e.g. PRX001, TRN001, XRX002, SEQ001, MH001, SET001.
    """
    try:
        get_check(check_id)
    except KeyError as exc:
        return str(exc)
    return render_check(check_id)


@mcp.tool()
def plan_staging(
    edit_set: dict[str, Any],
    policy: Optional[str] = None,
    include: str = "blocking",
) -> str:
    """Partition an edit set into delivery stages that avoid its conflicts.

    Builds the interference graph (guides as vertices, conflicts as edges) and
    solves for the fewest stages by exact vertex colouring. Use this when a
    lint run reports proximity or translocation findings and the researcher
    asks what to do about them.

    include: "blocking" (conflicts the policy treats as blocking) or "all"
      (also separate MED-severity conflicts, giving more stages).
    """
    try:
        es = engine.parse_edit_set(edit_set)
    except (engine.EditSetError, ValueError) as exc:
        return _invalid(exc)

    _, conflicts = engine.lint(es, _registry(), policy)
    tiers = (Tier.HIGH, Tier.MED) if include == "all" else (Tier.HIGH,)
    plan = engine.stage(es, conflicts, include=tiers)
    out = render_plan(plan)
    if plan.n_stages == 1:
        out += ("\n\nNo staging is needed for the conflicts considered. This "
                "says nothing about the findings that staging cannot fix, "
                "such as off-targets or sequence problems.")
    return out


@mcp.tool()
def propose_alternatives(
    locus_sequence: str,
    editor: str = "SpCas9",
    chrom: Optional[str] = None,
    locus_start: Optional[int] = None,
    avoid_sites: Optional[list[str]] = None,
    max_candidates: int = 8,
) -> str:
    """Find candidate replacement guides in a stretch of sequence.

    Scans both strands for PAM-adjacent protospacers, applies the
    arithmetic-only hygiene checks, and ranks candidates by distance from the
    sites you want to move away from.

    Every candidate comes back flagged as needing a genome-wide off-target
    search. A ranked list looks authoritative; this one has not been checked
    for specificity and must not be presented as if it had.

    locus_sequence: plus-strand sequence to search.
    locus_start: genomic coordinate of the first base of locus_sequence.
      Required if you pass avoid_sites.
    avoid_sites: coordinates the new cut should move away from, as
      "chr11:5268517" - typically the cut sites of conflicting guides.
    """
    avoid: dict[str, int] = {}
    if avoid_sites:
        if locus_start is None:
            return ("locus_start is required when avoid_sites is given: "
                    "without it there is no way to map a genomic coordinate "
                    "onto an offset in locus_sequence.")
        for raw in avoid_sites:
            try:
                site = Site.parse(raw)
            except ValueError as exc:
                return str(exc)
            if chrom and site.chrom != chrom:
                continue
            avoid[str(site)] = site.pos - locus_start

    candidates, notes = scan(locus_sequence, editor, avoid or None,
                             max_candidates)
    out = render_candidates(candidates, notes, avoid)
    if locus_start is not None and chrom:
        out += "\n\ngenomic cut sites:"
        for i, c in enumerate(candidates, start=1):
            out += f"\n   {i}. {chrom}:{locus_start + c.cut_offset:,}"
    return out


@mcp.tool()
def list_resources() -> str:
    """List the coefficient tables and genome resources, and which are installed.

    Use this when a report says a check could not run, or when a researcher
    asks how much of the analysis is actually grounded. Checks whose resources
    are missing report n/a; they never fall back to a guess.
    """
    return render_resources(_registry())


@mcp.tool()
def list_checks() -> str:
    """List every check with its id, scope and title.

    Use it to see what this tool does and does not look at before telling a
    researcher their set is clean.
    """
    lines = ["CHECKS", ""]
    for scope in ("guide", "pair", "set"):
        group = [c for c in all_checks() if c.scope.value == scope]
        lines.append(f"{scope.upper()}-LEVEL ({len(group)})")
        for c in group:
            lines.append(f"   {c.id}  {c.title}")
        lines.append("")
    lines.append("explain_check(<id>) gives the method, thresholds, limits "
                 "and sources for any of these.")
    return "\n".join(lines)


def main() -> None:
    mcp.run()


if __name__ == "__main__":
    main()
