"""A bounded report must still be an honest one.

A set of n guides yields O(n^2) pairwise findings. Measured before the cap
existed: 25 guides gave 628 findings, 100 gave 10,012, and 300 gave 90,027 —
a 44.5 MB text report and a 69 MB JSON one. Tiling screens really do use
hundreds of guides, so this was reachable by ordinary use rather than only by
abuse, and over MCP a 45 MB string displaces the conversation it was meant to
inform.

Capping is easy. Capping without lying is the part these tests pin:

  * OVERALL is computed by the engine over every finding, so the counts must
    stay complete even when the detail is withheld. A cap that silently
    shrank the totals would turn this linter into the thing its own docstring
    calls worse than no linter.
  * The shortfall is stated in the report, because "no flag above" has to
    keep meaning "no flag", not "no room".
  * Severity decides what survives. Dropping a HIGH to make room for a LOW
    the engine happened to emit first would be worse than not capping at all.
  * not_checked entries are redundant — 1,802 of them at 300 guides covering
    only 8 distinct checks — so a plain slice could keep 200 copies of two
    checks and hide the other six. The NOT CHECKED footer is load-bearing;
    capping it has to stay representative.
"""

from __future__ import annotations

import json
import random

from editlint import engine
from editlint.alternatives import scan
from editlint.model import TIER_RANK, Tier
from editlint.render import MAX_FINDINGS, render
from editlint.resources import Registry

REG = Registry.load()


def _set(n: int) -> dict:
    """n guides packed close together on one chromosome.

    Proximity is what makes the pairwise checks fire, so this is the shape
    that produces the finding explosion. Spacers are random but seeded, so a
    failure here is reproducible.
    """
    rnd = random.Random(7)
    return {
        "genome": "GRCh38",
        "guides": [
            {
                "id": f"g{i:03d}",
                "spacer": "".join(rnd.choice("ACGT") for _ in range(20)),
                "pam": "AGG",
                "site": f"chr1:{1_000_000 + i * 300}:+",
            }
            for i in range(n)
        ],
    }


def _lint(n: int):
    es = engine.parse_edit_set(_set(n))
    report, _ = engine.lint(es, REG, None)
    return report


def test_the_cap_bounds_the_report_and_the_uncapped_path_still_exists():
    report = _lint(30)
    budget = 20
    assert len(report.findings) > budget, "test set is too small to cap"

    capped = render(report, REG, max_findings=budget)
    uncapped = render(report, REG, max_findings=None)
    assert len(capped) < len(uncapped)

    # A caller who genuinely wants everything can still ask for it: the cap is
    # a default, not a ceiling. Tests, exports and files are not contexts.
    assert uncapped.count("\n") > capped.count("\n")


def test_the_cap_states_what_it_withheld():
    report = _lint(30)
    budget = 20
    capped = render(report, REG, max_findings=budget)

    shortfall = len(report.findings) - budget
    assert "further findings not shown" in capped
    assert f"{shortfall:,}" in capped


def test_the_totals_describe_the_whole_set_even_when_the_detail_does_not():
    """The engine computes the verdict; the renderer only prints it.

    If capping ever moved into the engine, this is the test that would catch
    it: the headline numbers must keep counting findings the reader cannot
    see, or "2 blocking" starts meaning "2 blocking that fit".
    """
    report = _lint(30)
    capped = render(report, REG, max_findings=5)
    uncapped = render(report, REG, max_findings=None)

    assert report.verdict in capped
    assert report.verdict in uncapped


def test_severity_decides_what_survives_the_cap():
    report = _lint(30)
    ranks = {TIER_RANK[f.tier] for f in report.findings}
    assert len(ranks) > 1, "test set has only one severity; cannot order it"

    kept = render(report, REG, max_findings=3, show_low=True)
    worst = min(ranks)
    # Whatever else is dropped, the most severe tier present must be rendered.
    worst_tier = next(t for t, r in TIER_RANK.items() if r == worst)
    headline = next(f.headline for f in report.findings if f.tier is worst_tier)
    assert headline.split()[0] in kept


def test_the_json_path_is_capped_too():
    """detail="json" and "both" bypassed the renderer entirely.

    Capping only the text would have left the 45 MB case reachable by setting
    one argument, which is not a fix.
    """
    report = _lint(30)
    budget = 10

    doc = report.to_dict(budget)
    assert len(doc["findings"]) == budget
    assert doc["findings_omitted"] == len(report.findings) - budget
    assert doc["verdict"] == report.verdict

    full = report.to_dict()
    assert len(full["findings"]) == len(report.findings)
    assert full["findings_omitted"] == 0


def test_capping_not_checked_keeps_every_distinct_check_represented():
    report = _lint(30)
    pairs = {(f.check, f.blocked_on) for f in report.unavailable}
    checks = {f.check for f in report.unavailable}
    if len(report.unavailable) <= len(pairs):
        return  # nothing redundant to drop on this build

    # A budget large enough for one of each pair must show every check. The
    # entries are many times more numerous than the pairs, so a plain slice
    # would have no such guarantee.
    doc = report.to_dict(len(pairs))
    assert {f["check"] for f in doc["not_checked"]} == checks
    assert doc["not_checked_omitted"] == len(report.unavailable) - len(pairs)


def test_the_scan_does_not_claim_a_resource_state_it_cannot_observe():
    """scan() is handed no Registry, so it cannot know what is installed.

    It used to append "(table:ontarget@doench2014 not installed)" no matter
    what, which was false whenever the table was present — and pointed the
    reader at an install that would not change this output either way, since
    the scan never calls the scoring path at all.
    """
    _, notes = scan("ACGTTGCATTGCAAGCT" * 6)
    joined = " ".join(notes)

    assert "not installed" not in joined
    # The true half of the old sentence is still reported.
    assert "not scored" in joined


def test_the_default_cap_is_finite():
    """The MCP server relies on the default, not on callers passing one."""
    assert isinstance(MAX_FINDINGS, int)
    assert MAX_FINDINGS > 0
