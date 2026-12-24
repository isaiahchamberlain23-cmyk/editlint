"""Scoring procedures that consume the coefficient tables.

These are original implementations written from the published method
descriptions, cited per function. The numeric tables they read are obtained
separately by `scripts/fetch_tables.py`; see data/tables/README.md.

Every function returns `(value, problem)`. A problem is a human-readable
string explaining why no value could be computed — missing table, wrong
sequence length, unusable input. Nothing here falls back to a default, because
a plausible number with no basis is the failure mode this project exists to
avoid.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional

from .ctx import revcomp
from .tables import LoadedTable

Result = tuple[Optional[float], Optional[str]]


def _clean(seq: str) -> str:
    return "".join(c for c in (seq or "").upper() if c in "ACGT")


# --------------------------------------------------------------------------
# CFD — Doench et al. 2016, Nat Biotechnol 34:184-191
# --------------------------------------------------------------------------

def cfd(guide: str, offtarget: str, pam: str, table: LoadedTable) -> Result:
    """Cutting Frequency Determination score for one off-target.

    The product of a per-position, per-substitution penalty for each mismatch
    between the guide and the off-target protospacer, times a penalty for the
    off-target's PAM.

    Table keys are `<guide base><off-target base><1-based position>`, both
    bases as DNA. Note the direction: the penalty is indexed by what the guide
    carries and what the off-target carries at that position, so the key is not
    symmetric and swapping the two arguments gives a different, wrong answer.

    `pam` is the off-target's PAM; only its last two bases are scored, since
    the N of NGG carries no information.
    """
    if not table.ok:
        return None, f"table:cfd@doench2016 unavailable ({table.problem})"
    g, o = _clean(guide), _clean(offtarget)
    if len(g) != 20 or len(o) != 20:
        return None, (f"CFD is defined for 20-mers; got guide {len(g)} nt and "
                      f"off-target {len(o)} nt")
    p = _clean(pam)
    if len(p) < 2:
        return None, "off-target PAM not supplied (need at least 2 bases)"
    p = p[-2:]

    mm = table.section("mismatch")
    pam_tab = table.section("pam")
    if p not in pam_tab:
        return None, f"no PAM penalty for {p!r}"

    score = 1.0
    for i, (gb, ob) in enumerate(zip(g, o), start=1):
        if gb == ob:
            continue
        key = f"{gb}{ob}{i}"
        if key not in mm:
            return None, f"no mismatch penalty for {key!r}"
        score *= mm[key]
    return score * pam_tab[p], None


def cfd_specificity(scores: list[float]) -> Result:
    """Aggregate per-site CFD scores into a guide-level specificity, 0-100.

    Same shape as the MIT aggregation: specificity falls as summed off-target
    activity rises. 100 means no off-target activity among the sites supplied
    — which is a statement about the list you supplied, not about the genome.
    """
    if not scores:
        return None, "no off-target CFD scores to aggregate"
    return 100.0 / (1.0 + sum(scores)), None


# --------------------------------------------------------------------------
# MIT / Hsu — Hsu et al. 2013, Nat Biotechnol 31:827-832
# --------------------------------------------------------------------------

def mit_hit_score(guide: str, offtarget: str, table: LoadedTable) -> Result:
    """Per-site MIT score, as a percentage.

    Three multiplied terms: the product of positional weights for each
    mismatched position, a term penalising mismatches that are spread out
    rather than clustered, and a term falling with the square of the mismatch
    count.
    """
    if not table.ok:
        return None, f"table:mit@hsu2013 unavailable ({table.problem})"
    g, o = _clean(guide), _clean(offtarget)
    if len(g) != len(o):
        return None, f"length mismatch: {len(g)} vs {len(o)}"
    if len(g) > 20:
        g, o = g[-20:], o[-20:]
    if len(g) < 20:
        return None, (f"MIT score is defined over 20 positions; got {len(g)} nt. "
                      "Padding a shorter guide would invent positional weights.")

    weights = table.section("weights")
    positions = [i for i in range(20) if g[i] != o[i]]

    term1 = 1.0
    for i in positions:
        term1 *= 1.0 - weights[i]

    if len(positions) < 2:
        term2 = 1.0
    else:
        gaps = [b - a for a, b in zip(positions, positions[1:])]
        mean_gap = sum(gaps) / len(gaps)
        max_dist = 19.0
        term2 = 1.0 / (((max_dist - mean_gap) / max_dist) * 4.0 + 1.0)

    term3 = 1.0 if not positions else 1.0 / (len(positions) ** 2)
    return term1 * term2 * term3 * 100.0, None


def mit_specificity(hit_scores: list[float]) -> Result:
    """Guide-level MIT specificity score, 0-100."""
    if not hit_scores:
        return None, "no off-target hit scores to aggregate"
    return 10000.0 / (100.0 + sum(hit_scores)), None


# --------------------------------------------------------------------------
# Rule Set 1 — Doench et al. 2014, Nat Biotechnol 32:1262-1267
# --------------------------------------------------------------------------

def ruleset1(thirty_mer: str, table: LoadedTable) -> Result:
    """On-target efficiency from a 30-mer context.

    A linear model — intercept, a GC-content term, and position-specific
    single- and dinucleotide weights — passed through a logistic. This is the
    clearest example of a published predictor that needs no inference engine:
    it is a dot product.

    The 30-mer is 4 nt upstream + 20 nt protospacer + 3 nt PAM + 3 nt
    downstream. Term positions are 0-based indices into that 30-mer.
    """
    if not table.ok:
        return None, f"table:ontarget@doench2014 unavailable ({table.problem})"
    seq = _clean(thirty_mer)
    if len(seq) != 30:
        return None, (f"Rule Set 1 needs a 30-mer (4 + 20 + 3 + 3); got {len(seq)} nt")

    score = float(table.data["intercept"])
    guide = seq[4:24]
    gc = guide.count("G") + guide.count("C")
    weight = table.data["gc_low"] if gc <= 10 else table.data["gc_high"]
    score += abs(10 - gc) * float(weight)

    for pos, motif, w in table.section("terms"):
        if seq[pos:pos + len(motif)] == motif:
            score += float(w)

    return 100.0 / (1.0 + math.exp(-score)), None


def thirty_mer(context: str, spacer: str) -> tuple[Optional[str], Optional[str]]:
    """Extract the Rule Set 1 30-mer context around a spacer.

    Refuses rather than guesses when the spacer is absent, occurs more than
    once, or the context has too little flanking sequence — an off-by-n 30-mer
    produces a confident, wrong score.
    """
    ctx, sp = _clean(context), _clean(spacer)
    if not ctx or not sp:
        return None, "no context sequence supplied"
    if len(sp) != 20:
        return None, f"Rule Set 1 assumes a 20 nt spacer; got {len(sp)} nt"

    hits = []
    for strand, work in (("+", ctx), ("-", revcomp(ctx))):
        start = work.find(sp)
        while start != -1:
            hits.append((strand, work, start))
            start = work.find(sp, start + 1)
    if not hits:
        return None, "spacer not found in the supplied context"
    if len(hits) > 1:
        return None, (f"spacer occurs {len(hits)} times in the context; the "
                      "30-mer would be ambiguous")

    _, work, pos = hits[0]
    if pos < 4 or pos + 26 > len(work):
        need_up, need_down = 4 - min(pos, 4), max(0, pos + 26 - len(work))
        return None, (f"context too short for a 30-mer: need {need_up} more nt "
                      f"upstream and {need_down} more downstream of the spacer")
    return work[pos - 4:pos + 26], None


# --------------------------------------------------------------------------
# Microhomology / out-of-frame — Bae et al. 2014, Nat Methods 11:705-706
# --------------------------------------------------------------------------

MAX_PATTERNS = 6000


@dataclass
class BaeResult:
    mh_score: float
    out_of_frame: float            # percentage, 0-100
    in_frame_sum: float
    out_of_frame_sum: float
    patterns: int
    top: list[dict] = field(default_factory=list)
    all_scored: list[dict] = field(default_factory=list)


def bae_microhomology(seq: str, cut: int,
                      table: LoadedTable) -> tuple[Optional[BaeResult], Optional[str]]:
    """Microhomology score and out-of-frame score for a cut site.

    Each microhomology pattern is assigned a pattern score that decays
    exponentially with deletion length and rises with microhomology length,
    counting G and C doubly. The microhomology score is the sum over patterns;
    the out-of-frame score is the share of that sum contributed by
    frame-shifting deletions.

    Patterns nested inside a longer pattern at the same relative offsets are
    the same repair event seen twice and are counted once, which is why the
    enumeration runs longest-microhomology-first.
    """
    if not table.ok:
        return None, f"table:mh_pattern@bae2014 unavailable ({table.problem})"
    s = _clean(seq)
    if not s:
        return None, "no sequence supplied"
    left = int(cut)
    if not 2 < left < len(s):
        return None, (f"cut index {left} is outside the usable range of a "
                      f"{len(s)} nt sequence")

    length_weight = float(table.data["length_weight"])
    gc_weight = float(table.data["gc_weight"])
    scale = float(table.data["scale"])
    right = len(s) - left

    found: list[tuple[str, int, int, int, int, int]] = []
    for k in range(left - 1, 1, -1):               # longest microhomology first
        for j in range(left, left + right - k + 1):
            for i in range(0, left - k + 1):
                if s[i:i + k] == s[j:j + k]:
                    found.append((s[i:i + k], i, i + k, j, j + k, j - i))
        if len(found) > MAX_PATTERNS:
            return None, (f"more than {MAX_PATTERNS} microhomology patterns; "
                          "the sequence is probably repetitive, and the score "
                          "would not be meaningful")
    if not found:
        return BaeResult(0.0, 0.0, 0.0, 0.0, 0), None

    in_frame = out_frame = 0.0
    kept: list[dict] = []
    for idx, (mh, l_start, l_end, r_start, r_end, length) in enumerate(found):
        nested = False
        for mh2, ls2, le2, rs2, re2, _ in found[:idx]:
            if (l_start >= ls2 and l_end <= le2 and r_start >= rs2 and r_end <= re2
                    and (l_start - ls2) == (r_start - rs2)
                    and (l_end - le2) == (r_end - re2)):
                nested = True
                break
        if nested:
            continue

        length_factor = round(1.0 / math.exp(length / length_weight), 3)
        gc = mh.count("G") + mh.count("C")
        score = scale * length_factor * ((len(mh) - gc) + gc * gc_weight)
        if length % 3 == 0:
            in_frame += score
        else:
            out_frame += score
        kept.append({"mh": mh, "mh_len": len(mh), "del_len": length,
                     "score": round(score, 2),
                     "frame": "in" if length % 3 == 0 else "out"})

    total = in_frame + out_frame
    if total <= 0:
        return BaeResult(0.0, 0.0, 0.0, 0.0, len(kept)), None
    kept.sort(key=lambda p: -p["score"])
    return BaeResult(
        mh_score=total,
        out_of_frame=100.0 * out_frame / total,
        in_frame_sum=in_frame,
        out_of_frame_sum=out_frame,
        patterns=len(kept),
        top=kept[:3],
        all_scored=kept,
    ), None
