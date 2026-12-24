"""Tests for the coefficient tables, their verification, and the scorers.

Two things are being protected here.

The first is that the scorers are right. The CFD tests pin exact table values
rather than asserting ranges, because the easiest way to get CFD wrong is to
build the lookup key backwards — which produces plausible numbers that are
wrong for every mismatch.

The second is that verification actually gates. A table that is missing,
truncated, out of range or checksum-mismatched must be treated exactly like
one that was never installed. The manifest is a claim, and these tests are
what stop the claim being taken on trust.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from editlint import engine, scoring
from editlint import tables as tables_mod
from editlint.model import Tier
from editlint.resources import Registry

ROOT = Path(__file__).resolve().parents[1]
DEMO = json.loads((ROOT / "examples" / "demo_set.json").read_text(encoding="utf-8"))
GUIDE = "GACCTAGCAGTTCAGCATGA"

installed = Registry.load()
needs_tables = pytest.mark.skipif(
    installed.table("table:cfd@doench2016") is None,
    reason="tables not fetched; run scripts/fetch_tables.py --accept-licenses",
)


# --------------------------------------------------------------------------
# verification gates
# --------------------------------------------------------------------------

def _manifest(tmp_path: Path, table_id: str, entry: dict) -> Registry:
    path = tmp_path / "resources.json"
    path.write_text(json.dumps({"resources": {table_id: entry}}), encoding="utf-8")
    return Registry.load(path)


def test_claimed_but_absent_table_is_not_available(tmp_path):
    reg = _manifest(tmp_path, "table:cfd@doench2016",
                    {"installed": True, "path": str(tmp_path / "nope.json")})
    assert not reg.have("table:cfd@doench2016")
    assert reg.table("table:cfd@doench2016") is None
    assert "file not found" in reg.verification_problems["table:cfd@doench2016"]


def test_truncated_table_is_rejected(tmp_path):
    bad = tmp_path / "cfd.json"
    bad.write_text(json.dumps({"mismatch": {"TA12": 0.8}, "pam": {"GG": 1.0}}),
                   encoding="utf-8")
    reg = _manifest(tmp_path, "table:cfd@doench2016",
                    {"installed": True, "path": str(bad)})
    assert not reg.have("table:cfd@doench2016")
    assert "rows" in reg.verification_problems["table:cfd@doench2016"]


def test_checksum_mismatch_is_rejected(tmp_path):
    src = installed.resources["table:cfd@doench2016"].path
    if not src:
        pytest.skip("tables not fetched")
    copy = tmp_path / "cfd.json"
    copy.write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")
    reg = _manifest(tmp_path, "table:cfd@doench2016",
                    {"installed": True, "path": str(copy), "sha256": "0" * 64})
    assert not reg.have("table:cfd@doench2016")
    assert "checksum" in reg.verification_problems["table:cfd@doench2016"]


def test_out_of_range_value_is_rejected(tmp_path):
    bad = tmp_path / "mit.json"
    weights = [0.0] * 19 + [42.0]          # a probability-like weight of 42
    bad.write_text(json.dumps({"weights": weights}), encoding="utf-8")
    reg = _manifest(tmp_path, "table:mit@hsu2013",
                    {"installed": True, "path": str(bad)})
    assert not reg.have("table:mit@hsu2013")
    assert "outside" in reg.verification_problems["table:mit@hsu2013"]


def test_matching_bases_are_rejected_from_the_mismatch_table(tmp_path):
    mismatch = {f"TA{i}": 0.5 for i in range(1, 240)}
    mismatch["AA7"] = 0.5                  # a "mismatch" of A against A
    bad = tmp_path / "cfd.json"
    bad.write_text(json.dumps({"mismatch": mismatch, "pam": {"GG": 1.0}}),
                   encoding="utf-8")
    loaded = tables_mod.load(tables_mod.SPECS["table:cfd@doench2016"], bad)
    assert not loaded.ok


def test_scorers_refuse_an_unavailable_table():
    unloaded = tables_mod.LoadedTable(
        spec=tables_mod.SPECS["table:cfd@doench2016"], ok=False,
        problem="not installed")
    value, problem = scoring.cfd(GUIDE, GUIDE, "AGG", unloaded)
    assert value is None and "unavailable" in problem


# --------------------------------------------------------------------------
# CFD
# --------------------------------------------------------------------------

@needs_tables
def test_all_four_tables_verify():
    for tid in ("table:cfd@doench2016", "table:mit@hsu2013",
                "table:ontarget@doench2014", "table:mh_pattern@bae2014"):
        assert installed.table(tid) is not None, f"{tid} did not verify"


@needs_tables
def test_cfd_table_has_the_published_shape():
    t = installed.table("table:cfd@doench2016")
    assert len(t.section("mismatch")) == 240      # 12 substitutions x 20 positions
    assert len(t.section("pam")) == 16            # 4 x 4 dinucleotides


@needs_tables
def test_perfect_match_scores_the_pam_alone():
    t = installed.table("table:cfd@doench2016")
    value, problem = scoring.cfd(GUIDE, GUIDE, "AGG", t)
    assert problem is None
    assert value == pytest.approx(t.section("pam")["GG"])


@needs_tables
def test_single_mismatch_uses_the_expected_table_entry():
    """Guards the key construction, which is the easiest thing to get wrong.

    A guide T against an off-target A at position 12 must look up 'TA12'. If
    the key were built from the complement, or with the two bases swapped, the
    score would still be a number in range — just the wrong one.
    """
    t = installed.table("table:cfd@doench2016")
    off = GUIDE[:11] + "A" + GUIDE[12:]
    assert GUIDE[11] == "T" and off[11] == "A"
    value, problem = scoring.cfd(GUIDE, off, "AGG", t)
    assert problem is None
    assert value == pytest.approx(t.section("mismatch")["TA12"])


@needs_tables
def test_cfd_is_not_symmetric_in_its_arguments():
    t = installed.table("table:cfd@doench2016")
    off = GUIDE[:11] + "A" + GUIDE[12:]
    forward, _ = scoring.cfd(GUIDE, off, "AGG", t)
    backward, _ = scoring.cfd(off, GUIDE, "AGG", t)
    assert forward != backward, (
        "CFD must depend on which sequence is the guide; if this passes "
        "symmetric, the lookup key is being built wrongly"
    )


@needs_tables
def test_cfd_stays_in_range_and_falls_with_mismatches():
    t = installed.table("table:cfd@doench2016")
    previous = 1.01
    for n in range(0, 5):
        off = "".join("A" if i < n and GUIDE[i] != "A" else GUIDE[i]
                      for i in range(20))
        value, problem = scoring.cfd(GUIDE, off, "AGG", t)
        assert problem is None
        assert 0.0 <= value <= 1.0
        assert value <= previous + 1e-12
        previous = value


@needs_tables
def test_cfd_refuses_wrong_length_input():
    t = installed.table("table:cfd@doench2016")
    value, problem = scoring.cfd(GUIDE[:19], GUIDE[:19], "AGG", t)
    assert value is None and "20-mer" in problem


@needs_tables
def test_cfd_specificity_falls_as_offtargets_accumulate():
    high, _ = scoring.cfd_specificity([0.01])
    low, _ = scoring.cfd_specificity([0.9, 0.8, 0.7])
    assert 0 < low < high <= 100


# --------------------------------------------------------------------------
# MIT
# --------------------------------------------------------------------------

@needs_tables
def test_mit_perfect_match_is_100():
    t = installed.table("table:mit@hsu2013")
    value, problem = scoring.mit_hit_score(GUIDE, GUIDE, t)
    assert problem is None and value == pytest.approx(100.0)


@needs_tables
def test_mit_weights_are_zero_at_the_pam_distal_end():
    """The published vector has no weight at positions 1, 2, 4, 5 and 8."""
    t = installed.table("table:mit@hsu2013")
    w = t.section("weights")
    assert len(w) == 20
    assert w[0] == w[1] == 0.0
    assert w[-1] > 0.5, "PAM-proximal positions must carry the most weight"


@needs_tables
def test_mit_refuses_to_pad_a_short_guide():
    t = installed.table("table:mit@hsu2013")
    value, problem = scoring.mit_hit_score(GUIDE[:18], GUIDE[:18], t)
    assert value is None and "invent" in problem


# --------------------------------------------------------------------------
# Rule Set 1
# --------------------------------------------------------------------------

@needs_tables
def test_ruleset1_is_stable_for_a_known_30mer():
    t = installed.table("table:ontarget@doench2014")
    value, problem = scoring.ruleset1("GCTAGACCTAGCAGTTCAGCATGAAGGCCT", t)
    assert problem is None
    assert value == pytest.approx(12.0690843, abs=1e-5)


@needs_tables
def test_ruleset1_refuses_a_wrong_length_context():
    t = installed.table("table:ontarget@doench2014")
    value, problem = scoring.ruleset1("ACGT" * 6, t)
    assert value is None and "30-mer" in problem


def test_thirty_mer_refuses_ambiguous_or_short_context():
    doubled = "TTTT" + GUIDE + "TTTT" + GUIDE + "TTTT"
    seq, problem = scoring.thirty_mer(doubled, GUIDE)
    assert seq is None and "occurs 2 times" in problem

    tight = "AC" + GUIDE + "AGGCCT"
    seq, problem = scoring.thirty_mer(tight, GUIDE)
    assert seq is None and "too short" in problem


def test_thirty_mer_extracts_the_expected_window():
    ctx = "AAAACCCC" + GUIDE + "AGGTTT"
    seq, problem = scoring.thirty_mer(ctx, GUIDE)
    assert problem is None
    assert len(seq) == 30
    assert seq[4:24] == GUIDE


# --------------------------------------------------------------------------
# Bae microhomology
# --------------------------------------------------------------------------

@needs_tables
def test_bae_components_sum_to_the_microhomology_score():
    t = installed.table("table:mh_pattern@bae2014")
    ctx = DEMO["guides"][0]["context"]
    result, problem = scoring.bae_microhomology(ctx, 47, t)
    assert problem is None
    assert result.in_frame_sum + result.out_of_frame_sum == pytest.approx(
        result.mh_score)
    assert 0.0 <= result.out_of_frame <= 100.0
    assert result.patterns > 0


@needs_tables
def test_bae_pattern_score_matches_the_published_formula():
    """Each pattern scores scale x decay(deletion length) x GC-weighted length.

    Checked against the formula rather than a pinned number, so the constants
    and their application are both exercised.
    """
    import math

    t = installed.table("table:mh_pattern@bae2014")
    lw = t.data["length_weight"]
    gcw = t.data["gc_weight"]
    scale = t.data["scale"]

    result, problem = scoring.bae_microhomology(DEMO["guides"][0]["context"], 47, t)
    assert problem is None
    for pattern in result.all_scored[:10]:
        mh = pattern["mh"]
        gc = mh.count("G") + mh.count("C")
        decay = round(1.0 / math.exp(pattern["del_len"] / lw), 3)
        expected = scale * decay * ((len(mh) - gc) + gc * gcw)
        assert pattern["score"] == pytest.approx(expected, abs=0.01)


@needs_tables
def test_bae_weighting_prefers_short_deletions():
    """For a fixed microhomology length the score must fall as the deletion
    grows. Compared within one enumeration, because comparing two different
    sequences also changes how many patterns exist and the score is a sum."""
    t = installed.table("table:mh_pattern@bae2014")
    result, _ = scoring.bae_microhomology(DEMO["guides"][0]["context"], 47, t)

    # Group by the formula's GC-weighted length term, so the only thing
    # varying within a group is the deletion length.
    gcw = t.data["gc_weight"]
    groups: dict[float, list[tuple[int, float]]] = {}
    for p in result.all_scored:
        gc = p["mh"].count("G") + p["mh"].count("C")
        term = (p["mh_len"] - gc) + gc * gcw
        groups.setdefault(term, []).append((p["del_len"], p["score"]))

    compared = 0
    for term, rows in groups.items():
        ordered = sorted(rows)
        for (d1, s1), (d2, s2) in zip(ordered, ordered[1:]):
            if d2 > d1:
                assert s2 <= s1, (
                    f"length term {term}: deletion {d2} scored {s2} > "
                    f"deletion {d1} scored {s1}")
                compared += 1
    assert compared, "no comparable pattern pairs found to test the decay"


@needs_tables
def test_bae_refuses_a_cut_outside_the_sequence():
    t = installed.table("table:mh_pattern@bae2014")
    result, problem = scoring.bae_microhomology("ACGTACGTAC", 99, t)
    assert result is None and "outside" in problem


# --------------------------------------------------------------------------
# integration into the report
# --------------------------------------------------------------------------

@needs_tables
def test_table_backed_checks_appear_in_the_report():
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    emitted = {f.check for f in report.findings}
    for check in ("OFF003", "OFF004", "ONT001", "MH002"):
        assert check in emitted, f"{check} did not run with its table installed"


@needs_tables
def test_mh002_supersedes_mh001():
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    emitted = {f.check for f in report.findings}
    assert "MH002" in emitted
    assert "MH001" not in emitted, (
        "both microhomology checks reported; they deduplicate patterns "
        "differently, so one report would carry two pattern counts"
    )


@needs_tables
def test_scores_are_reported_with_their_limits():
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    ont = next(f for f in report.findings if f.check == "ONT001")
    assert any("not knockout" in fact for fact in ont.facts)
    cfd = next(f for f in report.findings if f.check == "OFF003")
    assert any("unvalidated" in fact for fact in cfd.facts)


@needs_tables   # the point is table-present / input-absent. With no table
                # installed, OFF003 correctly blames the table, and the
                # blocked_on assertion below would be checking the wrong gap.
def test_missing_offtarget_sequences_are_reported_separately_from_the_table():
    """A table that is present but input that is not is a different problem,
    and the report must not conflate them."""
    trimmed = json.loads(json.dumps(DEMO))
    for row in trimmed["guides"][0]["offtargets"]:
        row.pop("sequence", None)
        row.pop("pam", None)
    report, _ = engine.lint(engine.parse_edit_set(trimmed), Registry.load())
    na = [f for f in report.unavailable if f.check == "OFF003"]
    assert na, "OFF003 should report n/a when no off-target sequences are given"
    assert any("sequence" in (f.blocked_on or "") for f in na)


def test_off005_catches_a_mismatch_count_that_disagrees():
    edited = json.loads(json.dumps(DEMO))
    edited["guides"][0]["offtargets"][0]["mismatches"] = 1   # sequence shows 3
    report, _ = engine.lint(engine.parse_edit_set(edited), Registry.load())
    found = [f for f in report.findings if f.check == "OFF005"]
    assert found and found[0].tier is Tier.MED
    assert "declared 1" in " ".join(found[0].facts)


def test_demo_offtarget_rows_are_internally_consistent():
    """The bundled example must not ship rows that contradict themselves."""
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    assert not [f for f in report.findings if f.check == "OFF005"]


def test_a_23mer_offtarget_sequence_is_split_into_spacer_and_pam():
    edited = json.loads(json.dumps(DEMO))
    row = edited["guides"][0]["offtargets"][0]
    row["sequence"] = row["sequence"] + row.pop("pam")
    es = engine.parse_edit_set(edited)
    ot = es.guide("g1").offtargets[0]
    assert len(ot.sequence) == 20 and ot.pam == "AGG"
