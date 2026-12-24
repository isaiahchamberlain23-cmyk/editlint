"""Tests for cross-platform behaviour: which checks transfer, and which refuse.

The property being protected is that a fitted score is emitted only where its
weights index something real. CFD, MIT and Rule Set 1 were measured on SpCas9
with a 3' NGG PAM over a single 20-nt spacer; their penalties are keyed by
position on that axis. Applied to a different PAM, a different geometry, or a
PAM-free system they still return a float, and that float is a category error
rather than an approximation.

The complement matters as much: the interaction checks must keep working for
any platform, because they operate on cut coordinates and do not care what
made the break. That is the whole architectural claim of this tool, so it is
tested on a non-Cas editor explicitly.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from editlint import editors, engine
from editlint.editors import Editor, score_applicability
from editlint.model import Tier
from editlint.resources import Registry

ROOT = Path(__file__).resolve().parents[1]
DEMO = json.loads((ROOT / "examples" / "demo_set.json").read_text(encoding="utf-8"))

installed = Registry.load()
needs_cfd = pytest.mark.skipif(
    installed.table("table:cfd@doench2016") is None,
    reason="tables not fetched; run scripts/fetch_tables.py --accept-licenses",
)
needs_index = pytest.mark.skipif(
    installed.genes() is None,
    reason="gene index not fetched; run scripts/fetch_tables.py "
           "--accept-licenses --only genes",
)

FITTED = ("OFF003", "OFF004", "ONT001")


def _with_editor(name: str, **guide_overrides) -> dict:
    es = json.loads(json.dumps(DEMO))
    for g in es["guides"]:
        g["editor"] = name
        g.update(guide_overrides)
    return es


def _lint(es: dict):
    return engine.lint(engine.parse_edit_set(es), Registry.load())


# --------------------------------------------------------------------------
# the applicability decision
# --------------------------------------------------------------------------

def test_spcas9_is_the_reference_platform():
    verdict, _ = score_applicability(editors.get("SpCas9"))
    assert verdict == "ok"


@pytest.mark.parametrize("name", ["SpCas9-HF1", "eSpCas9", "HiFi-Cas9",
                                  "Cas9-D10A", "BE4max", "ABE8e", "PE2",
                                  "PE3", "dCas9"])
def test_spcas9_derived_editors_still_score(name):
    """Same PAM, same spacer length, same position axis. The weights index the
    right bases even though the lesion or the payload differs."""
    verdict, reason = score_applicability(editors.get(name))
    assert verdict == "ok"
    assert "NGG" in reason and "20-nt" in reason


@pytest.mark.parametrize("name,motif", [("SaCas9", "NNGRRT"),
                                        ("AsCas12a", "TTTV"),
                                        ("LbCas12a", "TTTV")])
def test_different_pam_or_geometry_refuses(name, motif):
    verdict, reason = score_applicability(editors.get(name))
    assert verdict == "refuse"
    assert motif in reason
    assert "do not correspond" in reason


@pytest.mark.parametrize("name", ["TasR", "TasH", "Tas-Nop", "TIGR-Tas"])
def test_pam_free_systems_refuse_with_the_mechanism_stated(name):
    verdict, reason = score_applicability(editors.get(name))
    assert verdict == "refuse"
    assert "PAM-independent" in reason
    assert "two spacers" in reason
    assert "category error" in reason


def test_an_ortholog_sharing_the_grammar_is_extrapolated_not_refused():
    """Reserved for a future NGG ortholog: same axis, different protein."""
    hypothetical = Editor("SpCas9-NG-like", "dsb", "NGG", "3prime",
                          (17, 24), 20, 17, fit_class="ortholog")
    verdict, reason = score_applicability(hypothetical)
    assert verdict == "extrapolated"
    assert "not measured for it" in reason


def test_extrapolated_scores_are_off_by_default():
    assert Registry.load().assumption("allow_extrapolated_scores") is False


def test_an_unknown_editor_refuses_to_score_but_is_assumed_to_cut():
    """The conservative choice runs opposite ways for the two check families.

    Not knowing the targeting grammar is a reason to refuse a score. Not
    knowing the lesion is a reason to assume the worst, which is a break.
    """
    unknown = editors.get("some-new-nuclease-2027")
    assert unknown is editors.UNKNOWN
    assert unknown.lesion == "dsb"
    verdict, reason = score_applicability(unknown)
    assert verdict == "refuse"
    assert "conservative choice runs the other way" in reason


# --------------------------------------------------------------------------
# end to end: what the report does
# --------------------------------------------------------------------------

@needs_cfd
def test_spcas9_set_still_gets_its_scores():
    report, _ = _lint(DEMO)
    emitted = {f.check for f in report.findings}
    assert "OFF003" in emitted and "OFF004" in emitted


@needs_cfd
@pytest.mark.parametrize("name", ["SaCas9", "AsCas12a", "TasR"])
def test_incompatible_editors_emit_no_fitted_score(name):
    report, _ = _lint(_with_editor(name))
    emitted = {f.check for f in report.findings}
    assert not (emitted & set(FITTED)), f"{name} produced a fitted score"

    refused = {f.check for f in report.unavailable
               if (f.blocked_on or "").startswith("editor ")}
    assert set(FITTED) <= refused, f"{name} did not report all three as n/a"


@needs_cfd
def test_the_refusal_explains_itself_in_the_report():
    """"Not applicable to this editor" is not self-evident the way "table not
    installed" is, so the reason has to reach the rendered footer."""
    from editlint.render import render

    report, _ = _lint(_with_editor("TasR", cut_site="chr11:5227000"))
    text = render(report, Registry.load())
    assert "editor TasR" in text
    assert "PAM-independent" in text


@needs_cfd
def test_high_fidelity_variants_keep_their_scores():
    report, _ = _lint(_with_editor("HiFi-Cas9"))
    emitted = {f.check for f in report.findings}
    assert "OFF003" in emitted, (
        "refusing CFD for an engineered SpCas9 variant would discard real "
        "signal: the PAM and the position axis are unchanged"
    )


# --------------------------------------------------------------------------
# the interaction layer is platform-independent
# --------------------------------------------------------------------------

AGNOSTIC = {"PRX001", "PRX003", "TRN001", "SET001", "CHR001", "KO001", "CON002"}


@needs_cfd
def test_interaction_checks_run_for_a_non_cas_editor():
    """The architectural claim: these work from the cut coordinate, so they do
    not care which protein made the break."""
    es = _with_editor("TasR")
    es["guides"][0]["cut_site"] = "chr11:5227000"
    es["guides"][1]["cut_site"] = "chr11:5268517"
    report, _ = _lint(es)
    ran = set(report.ran_checks)
    assert AGNOSTIC <= ran, f"missing: {sorted(AGNOSTIC - ran)}"

    prx = next(f for f in report.findings if f.check == "PRX001")
    assert prx.detail["distance_bp"] == 41_517
    assert prx.detail["cuts"] == ["chr11:5,227,000", "chr11:5,268,517"]


def test_explicit_cut_sites_bypass_editor_geometry_entirely():
    """A supplied cut_site must be used verbatim, with no offset applied."""
    es = _with_editor("TasR")
    es["guides"][0]["cut_site"] = "chr11:5227000"
    parsed = engine.parse_edit_set(es)
    assert engine.cut_of(parsed, "g1").pos == 5_227_000


def test_unmodelled_cut_geometry_points_at_cut_site_not_site():
    """Coordinates present but no modelled offset is a different problem from
    no coordinates, and the fix is a different field."""
    report, _ = _lint(_with_editor("TasR"))
    na = [f for f in report.unavailable
          if f.check == "PRX001" and f.blocked_on == "guides[].cut_site"]
    assert na, "should name cut_site as the fix"
    assert "not modelled" in na[0].headline
    assert "staggered" in na[0].detail["why"]
    assert not [f for f in report.unavailable
                if f.check == "PRX001" and f.blocked_on == "guides[].site"]


@needs_cfd
def test_coordinate_based_offtarget_checks_survive_the_refusal():
    """Refusing CFD must not blind the off-target analysis: the watchlist and
    the locus comparisons are arithmetic on supplied coordinates."""
    es = _with_editor("TasR")
    es["guides"][0]["cut_site"] = "chr11:5227000"
    es["guides"][1]["cut_site"] = "chr11:5268517"
    report, _ = _lint(es)
    emitted = {f.check for f in report.findings}
    assert "OFF002" in emitted, "the protected-locus screen should still run"
    assert "OFF001" in emitted, "mismatch counting should still run"


# --------------------------------------------------------------------------
# the cross-guide comparisons, which are the reason this layer exists
# --------------------------------------------------------------------------

def _tas_pair(s1_rows=None, s3_rows=None) -> dict:
    """Two TasR guides with explicit cut sites, so only the rows vary.

    `cut_site` rather than `site`: TIGR-Tas leaves 8-nt 3' overhangs, so the
    offset from the guide is not established and the tool refuses to invent
    one.
    """
    es = {
        "genome": "GRCh38", "cell_line": "HUDEP-2", "delivery": "rnp",
        "policy": "cell-line-ko", "concurrent": True,
        "guides": [
            {"id": "s1", "gene": "HBB", "editor": "TasR",
             "spacer": "GACCTAGCAGTTCAGCATGAAGGCCATTAGCGTTGA",
             "cut_site": "chr11:5227000", "intent": "knockout"},
            {"id": "s3", "gene": "BCL11A +58 enhancer", "editor": "TasR",
             "spacer": "CAGTCCAGTAGCTGACATCATTGACCAGTCATCGAC",
             "cut_site": "chr2:60495000", "intent": "enhancer"},
        ],
    }
    for guide, rows in zip(es["guides"], (s1_rows, s3_rows)):
        if rows is not None:
            guide["offtargets"] = rows
    return es


def test_shared_offtarget_locus_is_found_on_a_pam_free_platform():
    """Two guides whose off-targets collide make a break pair at a locus
    nobody is assaying. Finding it is coordinate arithmetic, so the platform
    is irrelevant - which is the architectural claim under test."""
    report, _ = _lint(_tas_pair([{"site": "chr8:127000000:+", "mismatches": 3}],
                                [{"site": "chr8:127000040:-", "mismatches": 3}]))
    hit = [f for f in report.findings if f.check == "XRX002"]
    assert hit, "a locus shared by two guides is what this layer adds"
    assert hit[0].tier is Tier.HIGH
    assert hit[0].subjects == ["s1", "s3"]
    assert hit[0].detail["pos"] == 127_000_000


def test_shared_locus_needs_both_lists_not_one():
    """An omitted list is not an empty one. With rows for a single guide there
    is nothing to compare, so the check must stay silent rather than report
    that no locus was shared."""
    report, _ = _lint(_tas_pair([{"site": "chr8:127000000:+", "mismatches": 3}]))
    assert not [f for f in report.findings if f.check == "XRX002"]


def test_offtarget_within_deletion_range_of_another_guides_target():
    """s1's off-target sits on s3's chromosome, 45 kb from where s3 cuts: if
    it cuts, that is a break pair with s3's on-target break. One tier below
    the PRX001 band for the same distance, because the off-target cut is
    itself uncertain."""
    report, _ = _lint(_tas_pair([{"site": "chr2:60450000:+", "mismatches": 3}]))
    hit = [f for f in report.findings if f.check == "XRX003"]
    assert hit, "an off-target near another target is the second comparison"
    assert hit[0].detail["distance_bp"] == 45_000
    assert hit[0].tier is Tier.MED


@needs_index
def test_the_shipped_tas_example_exercises_both_halves_of_the_claim():
    """examples/tas_set.json is documentation - it is the set the review
    report quotes. If its rows stop firing the coordinate checks, or the
    fitted scores start appearing for TasR, the documentation has gone
    stale."""
    es = json.loads((ROOT / "examples" / "tas_set.json").read_text(encoding="utf-8"))
    report, _ = _lint(es)
    emitted = {f.check for f in report.findings}
    assert {"OFF001", "OFF002", "XRX002", "XRX003"} <= emitted
    assert not set(FITTED) & emitted
    assert set(FITTED) <= {f.check for f in report.unavailable}


# --------------------------------------------------------------------------
# PAM-free guide handling
# --------------------------------------------------------------------------

def test_requires_pam_reflects_the_system():
    assert editors.get("SpCas9").requires_pam
    assert not editors.get("TasR").requires_pam


def test_pam_matching_against_an_empty_motif_is_false():
    assert not editors.pam_matches("AGG", "")


def test_supplying_a_pam_for_a_pam_free_editor_is_flagged():
    """Usually a row carried over from a Cas9 design."""
    report, _ = _lint(_with_editor("TasR", pam="AGG", cut_site="chr11:5227000"))
    found = [f for f in report.findings
             if f.check == "SEQ004" and "needs none" in f.headline]
    assert found and found[0].tier is Tier.MED


def test_omitting_a_pam_for_a_pam_free_editor_is_not_a_gap():
    es = _with_editor("TasR", cut_site="chr11:5227000")
    for g in es["guides"]:
        g.pop("pam", None)
    report, _ = _lint(es)
    assert not [f for f in report.unavailable
                if f.check == "SEQ004" and "PAM" in f.headline]


def test_paired_spacer_architecture_is_disclosed():
    report, _ = _lint(_with_editor("TasR", cut_site="chr11:5227000"))
    found = [f for f in report.findings
             if f.check == "SEQ004" and "paired-spacer" in f.headline]
    assert found
    assert any("one spacer" in fact for fact in found[0].facts)
    assert any("interaction checks are unaffected" in fact
               for fact in found[0].facts)


def test_a_cas9_length_spacer_is_flagged_against_a_tigrna():
    report, _ = _lint(_with_editor("TasR", cut_site="chr11:5227000"))
    found = [f for f in report.findings
             if f.check == "SEQ004" and "accepts 30-45 nt" in f.headline]
    assert found and found[0].tier is Tier.HIGH


def test_tas_nop_makes_no_lesion_so_no_rearrangement_checks():
    es = _with_editor("Tas-Nop")
    report, _ = _lint(es)
    assert not [f for f in report.findings
                if f.check in ("PRX001", "PRX002", "PRX003", "TRN001")]
