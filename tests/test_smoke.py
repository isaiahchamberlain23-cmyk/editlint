"""Smoke tests. Focused on the arithmetic that findings depend on, and on the
provenance gating, which is the property most likely to rot silently.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from editlint import engine, microhomology, staging
from editlint.ctx import longest_common_substring, revcomp
from editlint.editors import get as get_editor, pam_matches
from editlint.model import Site, Tier
from editlint.registry import BY_ID, all_checks
from editlint.render import render, render_check
from editlint.resources import Registry

ROOT = Path(__file__).resolve().parents[1]
DEMO = json.loads((ROOT / "examples" / "demo_set.json").read_text(encoding="utf-8"))


# --------------------------------------------------------------------------
# geometry
# --------------------------------------------------------------------------

def test_site_parsing_strips_separators():
    s = Site.parse("chr7:5,530,601:+")
    assert (s.chrom, s.pos, s.strand) == ("chr7", 5530601, "+")
    assert str(s) == "chr7:5,530,601:+"


def test_bare_chromosome_is_normalised():
    assert Site.parse("7:100").chrom == "chr7"
    assert Site.parse("X:100").chrom == "chrX"


def test_cut_site_is_mirrored_on_the_minus_strand():
    from editlint.ctx import cut_site
    from editlint.model import Guide

    ed = get_editor("SpCas9")
    plus = Guide(id="p", spacer="A" * 20, site=Site("chr1", 1000, "+"))
    minus = Guide(id="m", spacer="A" * 20, site=Site("chr1", 1000, "-"))
    assert cut_site(plus, ed).pos == 1017
    assert cut_site(minus, ed).pos == 1003


def test_base_editors_have_no_cut_site():
    from editlint.ctx import cut_site
    from editlint.model import Guide

    g = Guide(id="b", spacer="A" * 20, editor="ABE8e", site=Site("chr1", 1000, "+"))
    assert cut_site(g, get_editor("ABE8e")) is None


def test_pam_iupac():
    assert pam_matches("AGG", "NGG")
    assert not pam_matches("AGA", "NGG")
    assert pam_matches("TTTA", "TTTV")
    assert not pam_matches("TTTT", "TTTV")


# --------------------------------------------------------------------------
# string arithmetic
# --------------------------------------------------------------------------

def test_revcomp():
    assert revcomp("ACGTN") == "NACGT"


def test_longest_common_substring():
    assert longest_common_substring("AACCGGTT", "TTCCGGAA") == "CCGG"
    assert longest_common_substring("AAA", "TTT") == ""


# --------------------------------------------------------------------------
# microhomology
# --------------------------------------------------------------------------

def test_microhomology_enumeration_finds_a_planted_repeat():
    # ACGTACGT flanking a 10 bp spacer: the repeat should be found
    ctx = "TTTTTTTTTTACGTACGTCCCCCCCCCCACGTACGTTTTTTTTTTT"
    cut = len(ctx) // 2
    pats = microhomology.enumerate_patterns(ctx, cut, min_mh=4)
    assert pats, "a planted 8 bp direct repeat should yield patterns"
    assert max(p.mh_len for p in pats) >= 4
    for p in pats:
        assert p.mh_len <= p.del_len, "microhomology cannot exceed the deletion"


def test_microhomology_products_are_deduplicated():
    ctx = "AAAAAAAAAAGGGGGGGGGGAAAAAAAAAA"
    pats = microhomology.enumerate_patterns(ctx, 15, min_mh=2)
    products = {ctx[:p.left] + ctx[p.right:] for p in pats}
    assert len(products) == len(pats)


def test_locate_cut_finds_a_unique_spacer():
    spacer = "GACCTAGCAGTTCAGCATGA"
    single = "TTTT" + spacer + "TTTT"
    assert microhomology.locate_cut(single, spacer, 17) == 4 + 17


def test_locate_cut_refuses_when_the_spacer_occurs_twice():
    spacer = "GACCTAGCAGTTCAGCATGA"
    doubled = "TTTT" + spacer + "TTTT" + spacer + "TTTT"
    assert microhomology.locate_cut(doubled, spacer, 17) is None


def test_locate_cut_refuses_a_palindromic_spacer():
    # ACGT is its own reverse complement, so the orientation of the match -
    # and therefore which end the cut falls on - is genuinely undecidable.
    # Refusing is correct; guessing would silently shift every pattern.
    spacer = "ACGTACGTACGTACGTACGT"
    assert revcomp(spacer) == spacer
    assert microhomology.locate_cut("TTTT" + spacer + "TTTT", spacer, 17) is None


# --------------------------------------------------------------------------
# staging
# --------------------------------------------------------------------------

def test_staging_of_a_triangle_needs_three_stages():
    plan = staging.plan(["a", "b", "c"],
                        [("a", "b"), ("b", "c"), ("a", "c")])
    assert plan.n_stages == 3
    assert plan.exact


def test_staging_of_a_path_needs_two_stages():
    plan = staging.plan(["a", "b", "c"], [("a", "b"), ("b", "c")])
    assert plan.n_stages == 2
    assert sorted(len(s) for s in plan.stages) == [1, 2]


def test_no_conflicts_is_one_stage():
    plan = staging.plan(["a", "b", "c"], [])
    assert plan.n_stages == 1
    assert plan.stages[0] == ["a", "b", "c"]


def test_every_stage_is_conflict_free():
    edges = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a"), ("a", "c")]
    plan = staging.plan(list("abcd"), edges)
    for stage in plan.stages:
        for x, y in edges:
            assert not (x in stage and y in stage)


# --------------------------------------------------------------------------
# end to end
# --------------------------------------------------------------------------

def test_demo_set_lints_and_finds_the_proximity_pair():
    es = engine.parse_edit_set(DEMO)
    report, conflicts = engine.lint(es, Registry.load())
    prox = [f for f in report.findings if f.check == "PRX001"]
    assert len(prox) == 1
    assert prox[0].tier is Tier.HIGH
    assert prox[0].detail["distance_bp"] == 41517
    assert any("41.5 kb" in fact for fact in prox[0].facts)


def test_demo_set_reports_what_it_could_not_check():
    es = engine.parse_edit_set(DEMO)
    report, _ = engine.lint(es, Registry.load())
    assert report.unavailable, "nothing is installed, so checks must report n/a"
    blockers = {f.blocked_on for f in report.unavailable}
    assert any("db:atac" in (b or "") for b in blockers)
    text = render(report, Registry.load())
    assert "NOT CHECKED" in text
    assert "absence of a flag" in text


def test_omitted_offtarget_list_is_not_treated_as_empty():
    es = engine.parse_edit_set(DEMO)
    report, _ = engine.lint(es, Registry.load())
    na = [f for f in report.unavailable if f.check == "OFF001"]
    # g2 and g4 omit the key; g1 and g3 supply it (g3 supplies an empty list)
    assert {s for f in na for s in f.subjects} == {"g2", "g4"}


def test_every_check_an_omitted_list_blocks_is_named():
    """OFF001 is not the only casualty of a missing list.

    The protected-locus screen and the two cross-guide comparisons used to
    return early without marking themselves, so they were absent from the
    findings and from the footer at the same time. To a reader that reads as
    "screened, found nothing" rather than "not screened", which is the one
    thing this footer exists to prevent.

    OFF005 is deliberately not in this list. It asks whether a supplied row's
    mismatch count matches its own sequence - a question about the input, not
    about the genome - so with no rows there is no unanswered question.
    """
    es = engine.parse_edit_set(DEMO)
    report, _ = engine.lint(es, Registry.load())
    for check in ("OFF002", "XRX002", "XRX003"):
        na = [f for f in report.unavailable if f.check == check]
        assert na, f"{check} could not run for every pair and must say so"
        assert {s for f in na for s in f.subjects} == {"g2", "g4"}
    text = render(report, Registry.load())
    for check in ("OFF002", "XRX002", "XRX003"):
        assert check in text, f"{check} is missing from the rendered footer"


def test_no_phantom_gap_when_every_guide_supplies_rows():
    """The reverse error: the footer must not list a comparison that ran."""
    es = json.loads(json.dumps(DEMO))
    for g in es["guides"]:
        g.setdefault("offtargets", [])
    report, _ = engine.lint(engine.parse_edit_set(es), Registry.load())
    assert not [f for f in report.unavailable
                if f.check in ("OFF002", "XRX002", "XRX003")]


def test_adjacency_gap_is_not_claimed_where_the_check_cannot_apply():
    """XRX003 measures an off-target against another guide's break, so it
    needs a break at both ends. Two base editors make none, so a missing list
    blocks nothing and saying otherwise would pad the footer with a gap the
    reader cannot close."""
    es = json.loads(json.dumps(DEMO))
    for g in es["guides"]:
        g["editor"] = "BE4max"
        g.pop("offtargets", None)
    report, _ = engine.lint(engine.parse_edit_set(es), Registry.load())
    assert not [f for f in report.unavailable if f.check == "XRX003"]
    assert [f for f in report.unavailable if f.check == "XRX002"],         "a shared off-target locus is still shared without a double-strand break"


def test_therapeutic_policy_escalates_without_changing_the_measurement():
    es = engine.parse_edit_set(DEMO)
    base, _ = engine.lint(es, Registry.load(), "cell-line-ko")
    strict, _ = engine.lint(es, Registry.load(), "therapeutic")
    assert strict.blocking > base.blocking

    def distance(r):
        return [f.detail["distance_bp"] for f in r.findings if f.check == "PRX001"]

    assert distance(base) == distance(strict), "thresholds move, facts do not"


def test_base_editors_do_not_trigger_the_proximity_check():
    mutated = json.loads(json.dumps(DEMO))
    for g in mutated["guides"]:
        g["editor"] = "ABE8e"
    report, _ = engine.lint(engine.parse_edit_set(mutated), Registry.load())
    assert not [f for f in report.findings if f.check in ("PRX001", "TRN001")]


def test_staging_resolves_the_blocking_conflict():
    es = engine.parse_edit_set(DEMO)
    _, conflicts = engine.lint(es, Registry.load())
    plan = engine.stage(es, conflicts)
    assert plan.n_stages == 2
    assert not plan.remaining


def test_duplicate_guide_ids_are_rejected():
    bad = {"guides": [{"id": "g1", "spacer": "A" * 20},
                      {"id": "g1", "spacer": "C" * 20}]}
    with pytest.raises(engine.EditSetError, match="duplicate guide id"):
        engine.parse_edit_set(bad)


def test_guide_with_neither_spacer_nor_site_is_rejected():
    with pytest.raises(engine.EditSetError, match="needs at least"):
        engine.parse_edit_set({"guides": [{"id": "g1", "gene": "HBB"}]})


def test_unknown_policy_is_rejected_at_parse_time():
    with pytest.raises(ValueError, match="unknown policy"):
        engine.parse_edit_set({"guides": [{"spacer": "A" * 20}],
                               "policy": "aggressive"})


# --------------------------------------------------------------------------
# registry integrity
# --------------------------------------------------------------------------

def test_every_check_states_its_limits_and_renders():
    for c in all_checks():
        assert c.limits.strip(), f"{c.id} must state what it does not establish"
        assert c.method.strip()
        assert "DOES NOT TELL YOU" in render_check(c.id)


def test_emitted_checks_exist_in_the_registry():
    es = engine.parse_edit_set(DEMO)
    report, _ = engine.lint(es, Registry.load())
    for f in report.findings + report.unavailable:
        assert f.check == "-" or f.check in BY_ID, f"{f.check} is not registered"


def test_everything_the_manifest_claims_actually_verifies():
    """The manifest is a claim; this is the check that it is also true.

    Stronger than asserting nothing is installed: it allows tables to be
    fetched while still failing if the manifest ever claims one that does not
    load, does not match its declared shape, or does not match its checksum.
    """
    reg = Registry.load()
    assert not reg.verification_problems, (
        f"manifest claims resources that fail verification: "
        f"{reg.verification_problems}"
    )
    for rid, res in reg.resources.items():
        if res.installed and rid.startswith("table:"):
            assert reg.table(rid) is not None, f"{rid} installed but not loaded"


def test_every_installed_resource_is_backed_by_a_verified_artefact():
    """Nothing may be marked installed on the strength of the flag alone.

    Assumptions are their own evidence — they are values, not files. Every
    other installed resource must have a loaded, verified table or track
    behind it.
    """
    reg = Registry.load()
    for rid, res in reg.resources.items():
        if not res.installed or res.kind == "assumption":
            continue
        backed = reg.tables.get(rid) or reg.tracks.get(rid)
        assert backed is not None and backed.ok, (
            f"{rid} is marked installed with no verified artefact behind it"
        )


def test_no_rearrangement_rate_is_assumed():
    reg = Registry.load()
    assert reg.assumption("rates", {}).get("per_pair_rearrangement") is None
