"""Severity policies.

Same facts, different gates. A guide pair 40 kb apart is a curiosity in a
pooled screen and a stop-the-line issue in a therapeutic program. Separating
the measurement from the threshold means the arithmetic never has to be
re-argued, only the policy does.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .model import Tier


@dataclass(frozen=True)
class Policy:
    name: str
    description: str

    # tiers that count as blocking in the verdict line
    blocking: tuple[Tier, ...] = (Tier.HIGH,)

    # same-chromosome DSB pair distance thresholds, in bp, ascending.
    # (threshold, tier) - the first threshold the distance falls under wins.
    proximity_bands: tuple[tuple[int, Tier], ...] = (
        (1_000, Tier.HIGH),
        (100_000, Tier.HIGH),
        (5_000_000, Tier.MED),
        (10**12, Tier.LOW),
    )

    # cross-chromosome concurrent DSB pairs
    translocation_tier: Tier = Tier.LOW
    # concurrent DSB count above which the set-level combinatorics flag fires
    dsb_count_warn: int = 4
    dsb_count_high: int = 8

    # off-target screen
    offtarget_mismatch_ceiling: int = 3
    offtarget_count_warn: int = 3
    watchlist_tier: Tier = Tier.MED
    exonic_offtarget_tier: Tier = Tier.MED

    # Score floors, all 0-100. These are conventional cut-offs, not fitted
    # decision boundaries; the scores themselves are always reported so the
    # reader can disagree with the threshold.
    specificity_floor: float = 50.0      # CFD / MIT aggregate specificity
    ontarget_floor: float = 40.0         # Rule Set 1

    # single-guide sequence hygiene
    polyt_tier: Tier = Tier.HIGH         # kills Pol III transcription outright
    gc_tier: Tier = Tier.LOW
    homopolymer_tier: Tier = Tier.LOW
    cloning_site_tier: Tier = Tier.MED

    # guide-guide
    crossreact_tier: Tier = Tier.MED
    duplicate_tier: Tier = Tier.HIGH
    array_repeat_tier: Tier = Tier.MED
    shared_offtarget_tier: Tier = Tier.HIGH

    overrides: dict = field(default_factory=dict)

    def tier_for(self, check: str, default: Tier) -> Tier:
        raw = self.overrides.get(check)
        return Tier(raw) if raw else default

    def is_blocking(self, tier: Tier) -> bool:
        return tier in self.blocking

    def proximity_tier(self, distance_bp: int) -> Tier:
        for threshold, tier in self.proximity_bands:
            if distance_bp <= threshold:
                return tier
        return Tier.LOW


RESEARCH_SCREEN = Policy(
    name="research-screen",
    description="Pooled or arrayed screening in an immortalised line. Tolerant of "
                "rearrangement risk; intolerant of anything that breaks the "
                "library or confounds the readout.",
    blocking=(Tier.HIGH,),
    proximity_bands=((1_000, Tier.HIGH), (50_000, Tier.MED),
                     (5_000_000, Tier.LOW), (10**12, Tier.LOW)),
    translocation_tier=Tier.LOW,
    dsb_count_warn=6,
    dsb_count_high=12,
    watchlist_tier=Tier.LOW,
    exonic_offtarget_tier=Tier.MED,
    specificity_floor=30.0,
    ontarget_floor=50.0,          # a weak guide is a dropout in a screen
)

CELL_LINE_KO = Policy(
    name="cell-line-ko",
    description="Making a clonal knockout or knock-in line. Default profile. "
                "Cares about getting a clean, genotypable allele.",
)

THERAPEUTIC = Policy(
    name="therapeutic",
    description="Ex vivo or in vivo therapeutic editing. Every structural variant "
                "is a liability; MED findings block.",
    blocking=(Tier.HIGH, Tier.MED),
    proximity_bands=((1_000, Tier.HIGH), (1_000_000, Tier.HIGH),
                     (50_000_000, Tier.HIGH), (10**12, Tier.MED)),
    translocation_tier=Tier.HIGH,
    dsb_count_warn=2,
    dsb_count_high=3,
    offtarget_mismatch_ceiling=4,
    offtarget_count_warn=1,
    watchlist_tier=Tier.HIGH,
    exonic_offtarget_tier=Tier.HIGH,
    crossreact_tier=Tier.HIGH,
    specificity_floor=80.0,
    ontarget_floor=40.0,
)

POLICIES = {p.name: p for p in (RESEARCH_SCREEN, CELL_LINE_KO, THERAPEUTIC)}


def get(name: str | None) -> Policy:
    if not name:
        return CELL_LINE_KO
    try:
        return POLICIES[name.strip().lower()]
    except KeyError:
        raise ValueError(
            f"unknown policy {name!r}; choose one of {', '.join(sorted(POLICIES))}"
        ) from None
