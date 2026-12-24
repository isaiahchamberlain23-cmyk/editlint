"""Check registry: what each check asks, how it computes it, and what it cannot tell you.

`limits` is not decoration. It is the field that stops a language model from
upgrading a heuristic ordering into a probability when it summarises the report.
Every check must state what it does NOT establish.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from .model import Prov, Scope


@dataclass(frozen=True)
class Check:
    id: str
    title: str
    scope: Scope
    question: str
    method: str
    thresholds: str
    limits: str
    provenance: tuple[Prov, ...]
    requires: tuple[str, ...] = ()
    citations: tuple[str, ...] = ()

    def to_dict(self) -> dict:
        return {
            "id": self.id,
            "title": self.title,
            "scope": self.scope.value,
            "question": self.question,
            "method": self.method,
            "thresholds": self.thresholds,
            "limits": self.limits,
            "provenance": [p.value for p in self.provenance],
            "requires": list(self.requires),
            "citations": list(self.citations),
        }


_CHECKS: list[Check] = [

    # ---------------- single guide, sequence only ----------------------
    Check(
        "SEQ001", "Pol III termination signal in spacer", Scope.GUIDE,
        "Does the spacer contain a run of four or more T residues?",
        "Substring search for 'TTTT' in the spacer, 5'->3'. Fires only when the "
        "guide is transcribed from a Pol III promoter (U6, H1), which is "
        "inferred from the delivery method or set explicitly.",
        "Any TTTT occurrence. There is no gradation; the polymerase terminates.",
        "Says nothing about guides delivered as synthetic RNA or RNP, where "
        "there is no Pol III transcription step. Does not detect weaker "
        "termination from TTT followed by a T-rich context.",
        (Prov.ARITH,),
        citations=("Nielsen et al. 2013, RNA Biol 10:1-7 (Pol III termination)",),
    ),
    Check(
        "SEQ002", "Spacer GC content", Scope.GUIDE,
        "Is GC content inside the range associated with reliable activity?",
        "GC fraction over the spacer, as a percentage.",
        "Flags below 30% or above 80% (configurable: assumptions.gc_window).",
        "A weak, population-level correlation. Many guides outside this window "
        "cut efficiently and many inside it do not. Not a substitute for a "
        "trained on-target model.",
        (Prov.ARITH, Prov.ASSUMPTION),
    ),
    Check(
        "SEQ003", "Homopolymer run", Scope.GUIDE,
        "Does the spacer contain a long single-base run?",
        "Longest run of an identical base in the spacer.",
        "Flags runs longer than 4 (configurable). Runs of G are the most "
        "consequential because of G-quadruplex formation in the sgRNA.",
        "Correlational. Does not model secondary structure directly.",
        (Prov.ARITH, Prov.ASSUMPTION),
    ),
    Check(
        "SEQ004", "Spacer length and PAM compatibility", Scope.GUIDE,
        "Do the spacer length and PAM match the declared editor?",
        "Spacer length against the editor's accepted range; PAM against the "
        "editor's IUPAC motif, on the correct side of the protospacer.",
        "Hard compatibility, not a preference. A PAM mismatch means the "
        "declared enzyme cannot cut the declared site at all.",
        "Only checks the PAM you supplied. It cannot verify that the PAM you "
        "supplied is what is actually in the genome at that coordinate - that "
        "needs db:genome.",
        (Prov.ARITH, Prov.GIVEN),
    ),
    Check(
        "SEQ005", "Cloning restriction site in spacer", Scope.GUIDE,
        "Would the spacer be cut by the enzyme used to clone it?",
        "Search for BsmBI (CGTCTC) and BbsI (GAAGAC) recognition sites and "
        "their reverse complements. Fires only for plasmid or lentiviral "
        "delivery, where Golden Gate cloning is the normal route.",
        "Any occurrence. The construct will not assemble correctly.",
        "Assumes BsmBI/BbsI. If you clone by a different route this is noise; "
        "if you use a different enzyme this check will miss it.",
        (Prov.ARITH, Prov.ASSUMPTION),
    ),
    Check(
        "SEQ006", "sgRNA self-complementarity", Scope.GUIDE,
        "Can the spacer fold back on itself and occlude the seed region?",
        "Scan for the longest reverse-complement match between any two "
        "non-overlapping windows of the spacer, requiring a stem of 6 or more "
        "with a loop of 4 or more.",
        "Flags a stem of 6+. Stems overlapping the PAM-proximal seed are "
        "escalated, because that is the region that must pair with DNA.",
        "A crude proxy for RNA folding. It is not a free-energy calculation "
        "and does not consider the scaffold, which dominates real folding.",
        (Prov.ARITH,),
    ),

    # ---------------- single guide, needs resources --------------------
    Check(
        "ONT001", "On-target cleavage efficiency", Scope.GUIDE,
        "How efficiently is this spacer likely to be cut?",
        "Linear model: intercept plus per-position single- and dinucleotide "
        "weights over the 30-mer context (4 nt + spacer + PAM + 3 nt), passed "
        "through a logistic. Pure arithmetic once the weight table is "
        "installed — it is a dot product, not an inference engine. The 30-mer "
        "comes from guides[].context, or from db:genome@GRCh38 when installed.",
        "Score 0-100 against the policy's on-target floor (40 by default). "
        "The score is always reported, so the threshold can be disagreed with.",
        "Trained on a specific library, cell type and construct. Transfers "
        "poorly to other delivery formats. Predicts CUTTING, not knockout. "
        "The 30-mer window is anchored on a 3' NGG PAM, so like CFD this runs "
        "only for SpCas9 and editors sharing its grammar.",
        (Prov.TABLE,),
        requires=("table:ontarget@doench2014",),
        citations=("Doench et al. 2014, Nat Biotechnol 32:1262-1267",),
    ),
    Check(
        "OFF001", "Off-target burden", Scope.GUIDE,
        "How many predicted off-target sites does this guide have, and how close?",
        "Tabulates the user-supplied off-target list by mismatch count. This "
        "tool does not enumerate off-targets; it consumes the output of a "
        "genome-wide search tool.",
        "Flags when the count at or below the mismatch ceiling (default 3) "
        "exceeds the policy's tolerance.",
        "Entirely dependent on the completeness of the list you supplied. An "
        "empty list is not evidence of a specific guide. Mismatch count is a "
        "poor predictor on its own, which is what CFD weighting addresses.",
        (Prov.GIVEN, Prov.ARITH),
        citations=("Bae et al. 2014, Bioinformatics 30:1473-1475 (Cas-OFFinder)",),
    ),
    Check(
        "OFF002", "Off-target in a protected locus", Scope.GUIDE,
        "Does any off-target land in a gene you would not want edited?",
        "Intersects supplied off-target annotations with a watchlist of "
        "tumour suppressors and oncogenes.",
        "Any off-target at or below the mismatch ceiling in a watchlist gene.",
        "The built-in watchlist is a demonstration placeholder, not a curated "
        "clinical list. Relies on the gene annotation in your supplied rows.",
        (Prov.GIVEN, Prov.ASSUMPTION),
        requires=("assumption:watchlist",),
    ),
    Check(
        "OFF003", "CFD-weighted specificity", Scope.GUIDE,
        "What is the aggregate specificity once mismatches are weighted by position?",
        "Product of per-position, per-substitution penalties for each "
        "mismatch between the guide and the off-target protospacer, times a "
        "PAM penalty; aggregated across sites as 100/(1+sum). Needs each "
        "off-target's SEQUENCE, not just its coordinates.",
        "Score 0-100 against the policy's specificity floor (50 by default).",
        "CFD was fitted for SpCas9 with NGG, so it only runs for SpCas9 and "
        "editors built on its targeting grammar. For a different PAM "
        "(SaCas9), a different geometry (Cas12a) or a PAM-free system "
        "(TIGR-Tas) the check reports n/a and explains why, because the "
        "position weights would index nothing. Even where it does run, an "
        "engineered high-fidelity variant has its own mismatch tolerance that "
        "the score does not capture.",
        (Prov.TABLE,),
        requires=("table:cfd@doench2016",),
        citations=("Doench et al. 2016, Nat Biotechnol 34:184-191",),
    ),
    Check(
        "OFF004", "MIT aggregate specificity", Scope.GUIDE,
        "What is the aggregate specificity under the older MIT weighting?",
        "Per-site score from three multiplied terms — the product of "
        "positional weights at mismatched positions, a penalty for mismatches "
        "spread out rather than clustered, and an inverse-square term in the "
        "mismatch count — aggregated as 100/(100+sum).",
        "Score 0-100; the policy's specificity floor applies.",
        "Largely superseded by CFD, which is better calibrated. Reported "
        "because many published guide sets were selected with it, so "
        "reproducing a historical selection sometimes needs it. Where the two "
        "disagree, prefer CFD. Gated on the editor exactly as CFD is: the "
        "positional weights assume a 3' NGG PAM over 20 nt.",
        (Prov.TABLE,),
        requires=("table:mit@hsu2013",),
        citations=("Hsu et al. 2013, Nat Biotechnol 31:827-832",),
    ),
    Check(
        "OFF005", "Declared mismatch count disagrees with the sequence", Scope.GUIDE,
        "Does each off-target row's stated mismatch count match its sequence?",
        "Counts positions where the supplied off-target protospacer differs "
        "from the guide spacer, and compares that with the declared count.",
        "Any disagreement. This is a data-integrity check, not a biological one.",
        "Only checks rows that supply a sequence of the same length as the "
        "spacer. It cannot tell which of the two values is wrong.",
        (Prov.GIVEN, Prov.ARITH),
    ),
    Check(
        "MH001", "Microhomology at the cut site", Scope.GUIDE,
        "What deletions does microhomology-mediated end joining favour here?",
        "Enumerates every pair of identical sequence blocks flanking the cut "
        "within a window, giving the microhomology length and the deletion "
        "length each pattern would produce. Deterministic enumeration.",
        "Reports the unweighted fraction of enumerated patterns that are "
        "frame-shifting. Informational by default.",
        "UNWEIGHTED. Longer microhomologies and shorter deletions dominate in "
        "reality, so this fraction is not an outcome frequency. The weighted "
        "score is MH002 and needs its table. When that table is installed "
        "MH002 supersedes this check and this one does not run, because the "
        "two deduplicate patterns by different criteria and reporting both "
        "would put two different pattern counts in one report.",
        (Prov.ARITH, Prov.GIVEN),
        citations=("Bae et al. 2014, Nat Methods 11:705-706",),
    ),
    Check(
        "MH002", "Weighted out-of-frame score", Scope.GUIDE,
        "What fraction of predicted MMEJ repair products are frame-shifting?",
        "Pattern scores weighted by microhomology length, GC content and "
        "deletion length, summed over out-of-frame patterns.",
        "Score 0-100; higher favours knockout.",
        "Models MMEJ only. It ignores NHEJ insertions and the +1 insertions "
        "that dominate at many sites.",
        (Prov.TABLE,),
        requires=("table:mh_pattern@bae2014",),
        citations=("Bae et al. 2014, Nat Methods 11:705-706",),
    ),
    Check(
        "CTX001", "Chromatin accessibility at target", Scope.GUIDE,
        "Is the target site in open chromatin in this cell type?",
        "Intersects the cut site with an ATAC-seq or DNase peak set for the "
        "stated cell line.",
        "Outside any peak is flagged; peak signal strength is reported when "
        "available.",
        "Accessibility is measured in a bulk population and in the unedited "
        "state. It is a real but moderate effect for Cas9, and a larger one "
        "for dCas9-based CRISPRi/a.",
        (Prov.DB,),
        requires=("db:atac@cell-line",),
    ),
    Check(
        "CTX002", "Locus copy number in this cell line", Scope.GUIDE,
        "How many copies of this locus are there to edit?",
        "Looks up the copy number at the target in a per-cell-line CNV table.",
        "Flags copy number above 2, and flags any guide on a chromosome absent "
        "from the line's karyotype.",
        "Does not detect subclonal heterogeneity in your particular stock, "
        "which can differ substantially from the reference karyotype.",
        (Prov.DB,),
        requires=("db:karyotype@cellosaurus",),
    ),
    Check(
        "KO001", "Cut position within the coding sequence", Scope.GUIDE,
        "Will a frameshift here actually destroy the protein?",
        "Locates the cut within the CDS of one canonical transcript per gene, "
        "preferring MANE Select, and reports the fraction of coding sequence "
        "upstream. Also checks whether the containing exon's length is a "
        "multiple of three, since such an exon can be skipped without "
        "shifting the frame downstream.",
        "MED for a cut in the last 20% of the CDS, for a cut outside the CDS "
        "on a guide marked as a knockout, and for a cut in a frame-preserving "
        "exon. Cuts very close to the start codon are noted, because "
        "re-initiation at a downstream ATG can rescue expression.",
        "One transcript per gene, so it says nothing about isoforms that use "
        "different exons. Does not model nonsense-mediated decay escape, "
        "splice-site disruption, or whether a truncated protein retains "
        "function — which is the question you actually care about.",
        (Prov.DB,),
        requires=("db:genes@gencode",),
        citations=("GENCODE basic annotation; MANE Select transcripts",),
    ),

    # ---------------- pairwise: the point of the tool -------------------
    Check(
        "PRX001", "Same-chromosome DSB proximity", Scope.PAIR,
        "Can two concurrent breaks on one chromosome delete or invert the "
        "segment between them?",
        "Distance between the two computed cut sites, combined with the lesion "
        "type of each editor. Two double-strand breaks on one chromosome are "
        "repaired as a pair far more often than independently; the intervening "
        "segment is lost or inverted. Nicks do not drive this.",
        "Policy distance bands. Default cell-line-ko: <=1 kb and <=100 kb are "
        "HIGH, <=5 Mb MED, beyond that LOW. The therapeutic profile escalates "
        "all same-chromosome pairs.",
        "The distance bands are a severity ORDERING grounded in published "
        "observations, not a fitted probability. The tool deliberately does "
        "not convert a distance into an expected deletion frequency. Opposite "
        "versus same orientation changes the inversion/deletion balance but "
        "not the overall risk.",
        (Prov.ARITH, Prov.ASSUMPTION),
        citations=(
            "Kosicki et al. 2018, Nat Biotechnol 36:765-771 (large deletions)",
            "Canver et al. 2014, J Biol Chem 289:21312 (paired-cut deletion)",
        ),
    ),
    Check(
        "PRX002", "Break pair spans a centromere", Scope.PAIR,
        "Would repair of this pair produce an acentric or dicentric chromosome?",
        "Tests whether the interval between the two cut sites overlaps the "
        "centromere, taken as the span of the two cytogenetic acen bands. "
        "Deleting across a centromere removes the kinetochore from one "
        "product, so the outcome is not a shorter chromosome but a fragment "
        "with no way to segregate, and an inversion across it can give a "
        "dicentric.",
        "Any centromere-spanning pair of double-strand breaks is HIGH "
        "regardless of distance, and escalates PRX001 for the same pair. "
        "This is categorical, not graded.",
        "A geometric test on band boundaries, which are cytogenetic estimates "
        "rather than base-precise. It does not estimate the rate of "
        "missegregation, chromosome loss or micronucleus formation that "
        "follows, and it says nothing about whether the cells survive it.",
        (Prov.DB,),
        requires=("db:centromere@GRCh38",),
        citations=("UCSC hg38 cytoBand track",),
    ),
    Check(
        "CHR001", "Target coordinate not valid in this assembly", Scope.GUIDE,
        "Does the stated coordinate exist in the declared genome build?",
        "Compares the chromosome name and position against chromosome lengths "
        "derived from the cytoBand track, whose lengths also identify the "
        "assembly.",
        "An unknown primary chromosome, or a position past the end of one, is "
        "HIGH: it is an error in the input rather than a risk in the design.",
        "It cannot detect a coordinate that is wrong but still in range, which "
        "is what most build mix-ups look like. A GRCh37 coordinate usually "
        "lands somewhere valid in GRCh38, just not where you meant. Only the "
        "out-of-range cases are catchable this way.",
        (Prov.DB, Prov.GIVEN),
        requires=("db:centromere@GRCh38",),
    ),
    Check(
        "CHR002", "Target in centromeric or acrocentric p-arm sequence", Scope.GUIDE,
        "Is the target inside a region where guides do not behave sensibly?",
        "Locates the target relative to the centromere span and, for the "
        "acrocentric chromosomes 13, 14, 15, 21 and 22, relative to the short "
        "p-arm.",
        "A target inside the centromere is HIGH; one on an acrocentric p-arm "
        "is MED.",
        "Says nothing about the guide's own quality. Flags a region, not a "
        "sequence: centromeric alpha-satellite and acrocentric p-arms are "
        "tandem repeat, so a 'unique' guide there is usually an artefact of "
        "an incomplete reference, and off-target prediction in those regions "
        "is unreliable in a way no score reports.",
        (Prov.DB,),
        requires=("db:centromere@GRCh38",),
    ),
    Check(
        "PRX003", "Genes in the intervening segment", Scope.PAIR,
        "What would be lost if the segment between the breaks is deleted?",
        "Separates two outcomes that are usually conflated: genes lying "
        "ENTIRELY between the cuts, which a deletion removes outright, and "
        "genes spanning a breakpoint, which are truncated instead. Both are "
        "reported, with protein-coding genes counted separately.",
        "MED when any protein-coding gene would be lost entirely, HIGH at "
        "three or more. Informational when only non-coding genes are affected.",
        "Counts annotated genes in one release. Regulatory elements, "
        "enhancers and TAD boundaries in the interval are NOT counted and can "
        "matter as much as the genes. Whether any gene is essential needs "
        "db:essential@depmap, which is separate.",
        (Prov.DB,),
        requires=("db:genes@gencode",),
        citations=("GENCODE basic annotation, primary assembly",),
    ),
    # Reported as one aggregate finding over the whole set rather than one per
    # pair: a 6-guide set has 15 cross-chromosome pairs and fifteen near-identical
    # findings would bury everything else.
    Check(
        "TRN001", "Cross-chromosome break pairs", Scope.SET,
        "Can these two breaks join to form a translocation?",
        "Counts concurrent double-strand break pairs on different chromosomes. "
        "Any two simultaneous DSBs in a nucleus can be joined reciprocally.",
        "Policy-set. Informational for screens; HIGH for therapeutic work, "
        "where translocations are a release-criterion issue.",
        "Reports pair COUNTS, which are exact. It does not estimate a "
        "translocation frequency - that requires a per-pair rate you must "
        "supply and defend. Detection in practice needs a targeted assay.",
        (Prov.ARITH,),
        citations=("Stadtmauer et al. 2020, Science 367:eaba7365 "
                   "(translocations in multiplex-edited human T cells)",),
    ),
    Check(
        "XRX001", "Spacer cross-reactivity", Scope.PAIR,
        "Could one guide cut the other guide's target site?",
        "Hamming distance between the two spacers overall and across the "
        "PAM-proximal seed region (default 12 nt), after orientation "
        "normalisation.",
        "Flags an identical seed, or a total Hamming distance at or below the "
        "mismatch ceiling.",
        "Sequence similarity only. Whether cross-cutting actually occurs also "
        "depends on the PAM at the other site, which needs db:genome.",
        (Prov.ARITH,),
    ),
    Check(
        "XRX002", "Shared off-target locus", Scope.PAIR,
        "Do two guides both have an off-target at the same place?",
        "Clusters supplied off-target coordinates across guides and reports "
        "loci hit by more than one guide within a window (default 100 bp).",
        "Any shared locus is HIGH. Two guides cutting one unintended locus "
        "produce a concurrent break pair exactly where nobody is looking.",
        "Only as good as the supplied off-target lists, and only finds shared "
        "loci among the sites those lists contain.",
        (Prov.GIVEN, Prov.ARITH),
    ),
    Check(
        "XRX003", "Off-target adjacent to another guide's target", Scope.PAIR,
        "Is one guide's off-target close enough to another guide's on-target "
        "to delete the segment between them?",
        "Applies the PRX001 distance test between guide A's off-target sites "
        "and guide B's on-target cut site.",
        "Same distance bands as PRX001, one tier lower, because the off-target "
        "cut is itself uncertain.",
        "Inherits every limitation of PRX001 and of the supplied off-target "
        "list. A genuine blind spot of per-guide tools, which never compare "
        "one guide's off-targets against another guide's on-target.",
        (Prov.GIVEN, Prov.ARITH),
    ),

    # ---------------- construct-level -----------------------------------
    Check(
        "CON001", "Direct repeats between spacers in an array", Scope.PAIR,
        "Will the multi-guide construct recombine during cloning or packaging?",
        "Longest common substring between each spacer pair. Fires only for "
        "array delivery, where the spacers sit in one construct.",
        "Flags a shared substring longer than 11 nt (configurable).",
        "Only compares spacers. The repeated scaffold and promoter sequences "
        "in a real array are usually the larger recombination substrate; "
        "assessing those needs the full construct sequence.",
        (Prov.ARITH, Prov.ASSUMPTION),
    ),
    Check(
        "CON002", "Duplicate spacers", Scope.PAIR,
        "Are two guides in this set the same guide?",
        "Exact match of normalised spacer sequences.",
        "Any duplicate is HIGH: usually a copy-paste error in the set "
        "definition rather than an intended design.",
        "None. This is an exact string comparison.",
        (Prov.ARITH,),
    ),

    # ---------------- set-level -----------------------------------------
    Check(
        "SET001", "Concurrent break-pair combinatorics", Scope.SET,
        "How many break pairs does this set create at once?",
        "n double-strand breaks delivered together create n(n-1)/2 pairs that "
        "could be mis-joined. Exact arithmetic, and the reason multiplex risk "
        "grows faster than guide count.",
        "Policy thresholds on the DSB count. Default warns above 4 breaks.",
        "A count, not a rate. It is the denominator of the problem, not a "
        "prediction about any particular pair.",
        (Prov.ARITH,),
    ),
    Check(
        "SET002", "Nuclease load per delivery", Scope.SET,
        "Are there enough guides to dilute the nuclease below working levels?",
        "Guide count against a per-delivery-format ceiling.",
        "Advisory above the configured ceiling for the delivery method.",
        "An assumption, not a measurement. Real stoichiometry depends on dose, "
        "format and cell type, and is best determined empirically.",
        (Prov.ASSUMPTION,),
    ),
    Check(
        "SET003", "Competing repair templates", Scope.SET,
        "Do multiple HDR events in one cell compete for the same machinery?",
        "Counts guides with HDR intent in the same concurrent group.",
        "Advisory above one HDR event per delivery.",
        "Qualitative. The tool has no model of template concentration or "
        "cell-cycle synchronisation.",
        (Prov.ASSUMPTION,),
    ),
    Check(
        "SET004", "Co-essential knockout", Scope.SET,
        "Will the edited population survive long enough to be recovered?",
        "Intersects the targeted gene set with a common-essential gene list "
        "and reports combinations that remove a whole essential complex or "
        "both members of a buffering paralog pair.",
        "Any essential gene in a knockout set is flagged.",
        "Essentiality is cell-type dependent; a DepMap common-essential call "
        "is a starting point, not a verdict for your line.",
        (Prov.DB,),
        requires=("db:essential@depmap",),
    ),
]

BY_ID = {c.id: c for c in _CHECKS}


def get(check_id: str) -> Check:
    key = check_id.strip().upper()
    if key not in BY_ID:
        raise KeyError(
            f"unknown check {check_id!r}; known checks: {', '.join(sorted(BY_ID))}"
        )
    return BY_ID[key]


def all_checks() -> list[Check]:
    return list(_CHECKS)


def by_scope(scope: Scope) -> list[Check]:
    return [c for c in _CHECKS if c.scope is scope]
