"""Editor geometry and lesion type.

The important column here is `lesion`. Whether two nearby edits can delete the
intervening segment depends on whether each edit makes a double-strand break.
Nuclease + nuclease is the dangerous combination; base and prime editors nick
at most, which is why "switch to a base editor" is a real mitigation and not
hand-waving. Encoding that in a table means the check and its recommendation
come from the same model.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Optional

Lesion = Literal["dsb", "nick", "none"]

# How close an editor is to the platform the published scoring models were
# fitted on, which is SpCas9 with an NGG PAM and a single 20-nt spacer.
#
#   reference     SpCas9 itself
#   variant       engineered SpCas9, or an editor built on its targeting
#                 grammar: same PAM, same spacer length, same position axis
#   ortholog      a different protein using the same grammar (3' NGG, 20 nt)
#   incompatible  a different PAM or a different geometry, so the fitted
#                 weights have no corresponding positions
#   pam_free      specificity comes from paired spacers rather than a PAM
#                 plus one spacer; there is no single position axis at all
#   unknown       targeting grammar not known
FitClass = Literal["reference", "variant", "ortholog", "incompatible",
                   "pam_free", "unknown"]


@dataclass(frozen=True)
class Editor:
    name: str
    lesion: Lesion
    pam: str                      # IUPAC; "" means the system needs no PAM
    pam_side: Literal["3prime", "5prime", "none"]
    spacer_len: tuple[int, int]   # inclusive range
    spacer_default: int
    cut_offset: Optional[int]     # from protospacer 5' end; None if not modelled
    high_fidelity: bool = False
    staggered: bool = False
    window: Optional[tuple[int, int]] = None   # base-editing window, 1-based in spacer
    fit_class: FitClass = "unknown"
    paired_spacer: bool = False   # guide pairs both strands via tandem spacers
    note: str = ""

    @property
    def requires_pam(self) -> bool:
        return bool(self.pam)


_E: dict[str, Editor] = {}


def _reg(e: Editor, *aliases: str) -> None:
    _E[e.name.lower()] = e
    for a in aliases:
        _E[a.lower()] = e


# --- nucleases: make double-strand breaks -------------------------------------
_reg(Editor("SpCas9", "dsb", "NGG", "3prime", (17, 24), 20, 17,
            fit_class="reference",
            note="blunt cut 3 bp 5' of the PAM; the platform the published "
                 "scoring models were fitted on"),
     "cas9", "spcas9-wt", "wt-cas9")
_reg(Editor("SpCas9-HF1", "dsb", "NGG", "3prime", (17, 24), 20, 17,
            high_fidelity=True, fit_class="variant",
            note="engineered high-fidelity variant; fewer mismatch-tolerant off-targets"),
     "hf1", "spcas9-hf")
_reg(Editor("eSpCas9", "dsb", "NGG", "3prime", (17, 24), 20, 17,
            high_fidelity=True, fit_class="variant",
            note="1.1 variant; reduced non-specific DNA contact"), "espcas9-1.1")
_reg(Editor("HiFi-Cas9", "dsb", "NGG", "3prime", (17, 24), 20, 17,
            high_fidelity=True, fit_class="variant",
            note="R691A; commonly used as RNP"), "hifi", "cas9-hifi")
_reg(Editor("SaCas9", "dsb", "NNGRRT", "3prime", (20, 24), 21, 18,
            fit_class="incompatible",
            note="smaller ortholog, AAV-compatible; a different PAM, so the "
                 "SpCas9 position weights do not correspond"), "sacas9-kkh")
_reg(Editor("AsCas12a", "dsb", "TTTV", "5prime", (20, 24), 23, 18,
            staggered=True, fit_class="incompatible",
            note="staggered cut leaving 5' overhangs; 5' PAM and a 23-nt spacer"),
     "cas12a", "cpf1", "ascpf1")
_reg(Editor("LbCas12a", "dsb", "TTTV", "5prime", (20, 24), 23, 18,
            staggered=True, fit_class="incompatible",
            note="staggered cut; tolerant of crRNA arrays"), "lbcpf1")

# --- nickases and editors: no double-strand break ------------------------------
# These are built on SpCas9's targeting grammar, so the fitted position weights
# still index the right thing even though the lesion differs.
_reg(Editor("Cas9-D10A", "nick", "NGG", "3prime", (17, 24), 20, 17,
            fit_class="variant",
            note="single nick on the target strand"), "nickase", "cas9n", "d10a")
_reg(Editor("BE4max", "nick", "NGG", "3prime", (17, 24), 20, None,
            window=(4, 8), fit_class="variant",
            note="C>T cytosine base editor; nicks the non-edited strand"),
     "cbe", "be4", "be4max-nrch")
_reg(Editor("ABE8e", "nick", "NGG", "3prime", (17, 24), 20, None,
            window=(4, 8), fit_class="variant",
            note="A>G adenine base editor; nicks the non-edited strand"),
     "abe", "abe8", "abe8e-ngg")
_reg(Editor("PE2", "nick", "NGG", "3prime", (17, 24), 20, None,
            fit_class="variant",
            note="prime editor, single nick; no DSB"), "pe", "prime-editor")
_reg(Editor("PE3", "nick", "NGG", "3prime", (17, 24), 20, None,
            fit_class="variant",
            note="prime editor plus a second nick on the opposite strand"), "pe3b")
_reg(Editor("dCas9", "none", "NGG", "3prime", (17, 24), 20, None,
            fit_class="variant",
            note="catalytically dead; CRISPRi/a, no lesion"),
     "crispri", "crispra", "dcas9-krab")

# --- TIGR-Tas: PAM-independent, paired-spacer targeting ------------------------
# Cas9 requires a PAM as a licence to cut, which is also how it avoids cutting
# its own array. TIGR-Tas gets that self/non-self discrimination from requiring
# TWO correct spacer pairings instead, each engaging one strand. So the PAM is
# not merely a coordinate anchor for the fitted scores - it is part of the
# specificity budget, and Tas partitions that budget differently. Hence
# fit_class "pam_free": there is no position axis for those weights to index.
#
# The cut offset is deliberately None. Cleavage is reported to leave 8-nt 3'
# overhangs, so the break is a short range rather than a point, and the
# published descriptions available here do not pin its position relative to
# the spacers precisely enough to compute a cut coordinate. Supply `cut_site`
# per guide instead; the tool says so rather than guessing an offset.
_TAS_NOTE = ("TIGR array processed to a ~36-nt tigRNA with tandem spacers that "
             "pair both strands; no PAM. Cleavage leaves 8-nt 3' overhangs, so "
             "the cut is a range: supply cut_site rather than relying on a "
             "computed offset. The dual-spacer architecture is not modelled, so "
             "the sequence-level checks treat the guide as one sequence.")

_reg(Editor("TasR", "dsb", "", "none", (30, 45), 36, None, staggered=True,
            fit_class="pam_free", paired_spacer=True,
            note="Tas with a RuvC nuclease domain. " + _TAS_NOTE), "tas-r")
_reg(Editor("TasH", "dsb", "", "none", (30, 45), 36, None, staggered=True,
            fit_class="pam_free", paired_spacer=True,
            note="Tas with an HNH nuclease domain. " + _TAS_NOTE), "tas-h")
_reg(Editor("Tas-Nop", "none", "", "none", (30, 45), 36, None,
            fit_class="pam_free", paired_spacer=True,
            note="Nop domain only, no nuclease domain: binds without cutting. "
                 + _TAS_NOTE), "tas-nop", "nop")
_reg(Editor("TIGR-Tas", "dsb", "", "none", (30, 45), 36, None, staggered=True,
            fit_class="pam_free", paired_spacer=True,
            note="unspecified Tas: assumed to cut, which is the conservative "
                 "choice. Name TasR, TasH or Tas-Nop to be exact. " + _TAS_NOTE),
     "tas", "tigr", "tigrtas")


# An unrecognised editor is assumed to make a blunt DSB, because that is the
# conservative assumption for the rearrangement checks. Note that the
# conservative choice runs the OTHER way for the fitted scores: not knowing the
# targeting grammar is a reason to refuse to score, not to score anyway.
UNKNOWN = Editor("unknown", "dsb", "NNN", "3prime", (17, 24), 20, 17,
                 fit_class="unknown",
                 note="editor not recognised; assumed to make a blunt DSB, "
                      "which is the conservative assumption")


def get(name: Optional[str]) -> Editor:
    if not name:
        return _E["spcas9"]
    return _E.get(name.strip().lower(), UNKNOWN)


def is_known(name: Optional[str]) -> bool:
    return bool(name) and name.strip().lower() in _E


def known_names() -> list[str]:
    seen, out = set(), []
    for e in _E.values():
        if e.name not in seen:
            seen.add(e.name)
            out.append(e.name)
    return out


# --- IUPAC PAM matching --------------------------------------------------------

_IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


def pam_matches(pam: str, pattern: str) -> bool:
    pam = pam.strip().upper()
    pattern = pattern.strip().upper()
    if not pattern:
        return False                  # a PAM-free system has nothing to match
    if len(pam) != len(pattern):
        return False
    return all(p in _IUPAC.get(q, "") for p, q in zip(pam, pattern))


# --- applicability of the fitted scoring models --------------------------------

Verdict = Literal["ok", "extrapolated", "refuse"]


def score_applicability(ed: Editor) -> tuple[Verdict, str]:
    """Can CFD / MIT / Rule Set 1 be applied to this editor, and what to say.

    The three published models were fitted by measuring SpCas9 activity against
    thousands of mismatched guides. Their weights are indexed by position
    relative to a 3' NGG PAM over a single 20-nt spacer. How far an editor
    departs from that decides whether the weights index anything at all.

    Returns (verdict, reason). The reason is rendered in the report, so it has
    to explain the refusal rather than merely assert it.
    """
    if ed.fit_class == "reference":
        return "ok", ""
    if ed.fit_class == "variant":
        return "ok", (
            f"{ed.name} shares SpCas9's NGG PAM and 20-nt geometry, so the "
            "position weights still index the right bases; its own mismatch "
            "tolerance differs from wild-type, which the score does not capture"
        )
    if ed.fit_class == "ortholog":
        return "extrapolated", (
            f"{ed.name} uses the same targeting grammar as SpCas9 but is a "
            "different protein; the weights are extrapolated to it, not "
            "measured for it"
        )
    if ed.fit_class == "incompatible":
        side = "3'" if ed.pam_side == "3prime" else "5'"
        return "refuse", (
            f"{ed.name} uses a {ed.pam} PAM on the {side} side with a "
            f"{ed.spacer_default}-nt spacer. The fitted weights are indexed by "
            "position relative to a 3' NGG PAM over 20 nt, so the positions do "
            "not correspond"
        )
    if ed.fit_class == "pam_free":
        return "refuse", (
            f"{ed.name} is PAM-independent: specificity comes from two spacers "
            "pairing both strands rather than a PAM plus one spacer. There is "
            "no single position axis for the fitted weights to index, and no "
            "PAM term to apply. A score here would be a category error, not an "
            "approximation"
        )
    return "refuse", (
        f"the editor '{ed.name}' is not recognised, so its targeting grammar is "
        "unknown. Not knowing it is a reason to refuse to score — note that the "
        "conservative choice runs the other way for the lesion checks, where an "
        "unknown editor is assumed to cut"
    )


# --- lesion interaction --------------------------------------------------------

def pair_lesion(a: Editor, b: Editor) -> tuple[str, str]:
    """Classify a pair of lesions, and say what it means for rearrangement.

    Returns (class, explanation). The class drives severity escalation in the
    proximity and translocation checks.
    """
    kinds = {a.lesion, b.lesion}
    if kinds == {"dsb"}:
        return "dsb-dsb", "two concurrent double-strand breaks"
    if kinds == {"dsb", "nick"}:
        return "dsb-nick", "one double-strand break and one nick"
    if kinds == {"nick"}:
        return "nick-nick", "two nicks, no double-strand break"
    if "none" in kinds and kinds <= {"none", "nick"}:
        return "no-dsb", "no double-strand break from either editor"
    return "no-dsb", "no double-strand break from either editor"
