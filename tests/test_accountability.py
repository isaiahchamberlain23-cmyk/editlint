"""Every check must say what it did.

A check may legitimately stay silent when it does not apply: a centromere
check has nothing to say about a base editor, and an array-repeat check has
nothing to say about a construct that is not an array. What it must never do
is stay silent because it could not run. The first is "not applicable", the
second is "unexamined", and the entire value of the NOT CHECKED footer rests
on the reader being able to tell them apart.

This module is the audit that enforces the distinction. It lints one edit set
per shape and asserts that every registered check turns up in `ran_checks` or
in `unavailable` for at least one of them — anything accounted for nowhere is
either a gap in this matrix or a check that cannot report. Three bugs were
found this way, each pinned by a test below:

  ONT001  computed a Rule Set 1 score and never marked itself, so a check
          that had produced a number was counted as not having run.
  PRX002  marked itself only when it found a centromere between two cuts,
          which made "no centromere crossing" indistinguishable from "never
          examined".
  MH002   deferred the missing-context and unlocatable-cut cases to MH001,
          which bows out whenever MH002's own table is installed. With that
          table present neither reported, and the report said nothing about
          microhomology at all. Installing a table must not remove a finding.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from editlint import engine
from editlint.registry import all_checks
from editlint.resources import Registry

ROOT = Path(__file__).resolve().parents[1]
DEMO = json.loads((ROOT / "examples" / "demo_set.json").read_text(encoding="utf-8"))
TAS = json.loads((ROOT / "examples" / "tas_set.json").read_text(encoding="utf-8"))

MH_TABLE = "table:mh_pattern@bae2014"

installed = Registry.load()
needs_mh = pytest.mark.skipif(
    installed.table(MH_TABLE) is None,
    reason="microhomology table not fetched",
)
needs_ontarget = pytest.mark.skipif(
    installed.table("table:ontarget@doench2014") is None,
    reason="on-target table not fetched",
)
needs_track = pytest.mark.skipif(
    installed.centromere() is None,
    reason="centromere track not fetched",
)

# 80 nt of plus-strand context that does NOT contain the demo spacers, so the
# cut index cannot be located. That is the case MH002 used to swallow.
CONTEXT_WITHOUT_THE_SPACER = (
    "TTACGCGTATTGCCAGTCAAGGCTTAACGGTCCATTAGGCACGTTAACCGGTTAAGGCCAT"
    "TACGGACCGTTAAGCCTTAG"
)


def _clone(d: dict) -> dict:
    return json.loads(json.dumps(d))


def _shapes() -> dict[str, dict]:
    """One edit set per shape a real request takes."""
    shapes = {"demo": _clone(DEMO), "tas": _clone(TAS)}

    array = _clone(DEMO)
    array["delivery"] = "plasmid-array"
    shapes["array_delivery"] = array

    nicking = _clone(DEMO)
    for g in nicking["guides"]:
        g["editor"] = "BE4max"
    shapes["base_editors"] = nicking

    lone = _clone(DEMO)
    lone["guides"] = lone["guides"][:1]
    shapes["single_guide"] = lone

    staged = _clone(DEMO)
    staged["concurrent"] = False
    staged["stages"] = [[g["id"]] for g in staged["guides"]]
    shapes["fully_staged"] = staged

    unlocatable = _clone(DEMO)
    for g in unlocatable["guides"]:
        g["context"] = CONTEXT_WITHOUT_THE_SPACER
    shapes["context_without_spacer"] = unlocatable
    return shapes


def _accounted(es: dict, reg: Registry) -> set[str]:
    report, _ = engine.lint(engine.parse_edit_set(es), reg)
    return set(report.ran_checks) | {f.check for f in report.unavailable}


def _permitted_silence(reg: Registry) -> dict[str, str]:
    """Checks allowed to report nothing, and why.

    Derived from what is installed rather than hardcoded, because the one
    entry here exists *because* a table is present. Keep it that way: a
    hardcoded allowlist is how a real hole gets waved through.
    """
    out: dict[str, str] = {}
    if reg.table(MH_TABLE) is not None:
        out["MH001"] = ("superseded by MH002 whenever its table is installed; "
                        "the two use different deduplication criteria, so "
                        "reporting both would put two contradictory pattern "
                        "counts in one report")
    return out


# --------------------------------------------------------------------------
# the invariant
# --------------------------------------------------------------------------

def test_every_check_accounts_for_itself_somewhere():
    reg = Registry.load()
    accounted: set[str] = set()
    for es in _shapes().values():
        accounted |= _accounted(es, reg)

    silent = {c.id for c in all_checks()} - accounted
    permitted = _permitted_silence(reg)
    unexplained = silent - set(permitted)
    assert not unexplained, (
        "these checks reported neither that they ran nor that they could "
        f"not: {sorted(unexplained)}. Either add the shape that exercises "
        "them, or make them report."
    )


@needs_mh
def test_the_one_permitted_silence_is_a_supersession_not_a_hole():
    """MH001 is silent here only because MH002's table is installed. Remove
    the table and it must report, which is what makes the allowlist entry a
    statement about precedence rather than an excuse."""
    reg = Registry.load()
    assert "MH001" in _permitted_silence(reg)

    without = Registry.load()
    without.tables.pop(MH_TABLE, None)
    assert without.table(MH_TABLE) is None
    accounted: set[str] = set()
    for es in _shapes().values():
        accounted |= _accounted(es, without)
    assert "MH001" in accounted, (
        "with no weighted table to defer to, the unweighted fraction is the "
        "only answer available and must be reported or refused"
    )


# --------------------------------------------------------------------------
# the three bugs the audit found
# --------------------------------------------------------------------------

@needs_ontarget
def test_a_check_that_produced_a_score_counts_as_having_run():
    """ONT001 emitted `g1 — on-target score 12/100` while ran_checks omitted
    it, so the report both showed the number and implied the check had not
    run."""
    reg = Registry.load()
    report, _ = engine.lint(engine.parse_edit_set(DEMO), reg)
    scored = [f for f in report.findings if f.check == "ONT001"]
    assert scored, "the demo set's first guide carries context and scores"
    assert "ONT001" in report.ran_checks


@needs_track
def test_looking_for_a_centromere_and_finding_none_counts_as_having_run():
    """The demo set's two chr11 cuts are 41.5 kb apart in the beta-globin
    cluster, nowhere near the centromere. PRX002 examined them and found
    nothing, which is a result."""
    reg = Registry.load()
    report, _ = engine.lint(engine.parse_edit_set(DEMO), reg)
    assert not [f for f in report.findings if f.check == "PRX002"]
    assert "PRX002" in report.ran_checks


@needs_mh
def test_microhomology_reports_its_own_missing_context():
    """Both guides have an intent of knockout and no context. MH001 bows out
    because the weighted table is installed, so MH002 owns the gap."""
    es = _clone(DEMO)
    for g in es["guides"]:
        g.pop("context", None)
    report, _ = engine.lint(engine.parse_edit_set(es), Registry.load())
    na = [f for f in report.unavailable if f.check == "MH002"]
    assert na, "a knockout guide with no context leaves out-of-frame unscored"
    assert any("context" in (f.blocked_on or "") for f in na)


@needs_mh
def test_microhomology_reports_an_unlocatable_cut_index():
    """Context supplied but the spacer is not in it, so there is no cut index
    to enumerate patterns around. Previously silent from both MH checks."""
    report, _ = engine.lint(
        engine.parse_edit_set(_shapes()["context_without_spacer"]),
        Registry.load())
    na = [f for f in report.unavailable if f.check == "MH002"]
    assert na, "an unlocatable cut index must be reported, not swallowed"
    assert any(f.blocked_on == "guides[].context_cut_offset" for f in na)
    assert any(f.detail.get("why") for f in na), "say what went wrong"
