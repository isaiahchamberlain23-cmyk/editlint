# Interpreting the findings

One section per finding family: the mechanism, what the number does and does
not support, and the specific overstatement to avoid. Call `explain_check` for
the authoritative version — this is the companion guidance on how to *talk*
about it.

---

## PRX — two breaks on one chromosome

**Mechanism.** Two double-strand breaks on the same chromosome at the same time
are frequently resolved as a pair rather than independently. The intervening
segment is deleted, or inverted and re-ligated. This is the basis of deliberate
paired-cut deletion strategies, which is the clearest evidence that it happens
readily: people rely on it when they want it.

**What the number supports.** The distance is exact. The severity band is an
ordering grounded in published observations.

**Do not say.** "There is an X% chance of losing the intervening segment."
There is no calibrated rate here and the tool will not supply one. Also do not
describe the interval's gene content unless `db:genes@gencode` is installed and
the report states it — you will be approximately right from memory, which is
worse than silent, because the user cannot tell which claim came from where.

**The fix to offer.** Staging, or converting one edit to a base or prime
editor. The second works because the mechanism needs two DSBs; a nick does not
drive it. This is a mechanistic fix, not a mitigation, and worth saying so.

### PRX003 — what is actually in the segment

**Two different outcomes, and the report separates them.** Genes lying
*entirely* between the cuts are removed outright by a deletion. Genes *spanning
a breakpoint* are truncated instead. Carry that distinction through — "three
genes would be lost and HBB would be truncated" is a much more useful sentence
than "five genes affected".

**Name the genes.** This is the one finding where the specific identities carry
most of the information, and the tool supplies them. Quote them rather than
summarising to a count.

**Essentiality is a separate resource.** The finding says so explicitly when
`db:essential@depmap` is absent. Do not supply your own impression of whether
a gene is essential — name it as unchecked.

**What is not counted.** Regulatory elements, enhancers and TAD boundaries in
the interval. Deleting a segment with no genes in it can still be consequential
if it carries an enhancer, and the check does not look.

### PRX002 — straddling a centromere

**This is a different failure, not a worse one.** Say so plainly. Deleting
between two ordinary cuts gives a shorter chromosome. Deleting across a
centromere removes the kinetochore from one product: an acentric fragment with
no way to segregate, lost at the next division. An inversion across it can give
a dicentric, which breaks in mitosis and seeds further rearrangement.

**Distance is beside the point here,** which is why PRX002 escalates PRX001
past its distance band. If a user argues that 10 Mb is a long way apart, the
answer is that the geometry matters more than the gap.

**Do not quantify the consequence.** The check is geometric. It does not
estimate chromosome loss, micronucleus formation, or whether the cells survive.
Band boundaries are cytogenetic estimates rather than base-precise, so a cut
landing within a few kilobases of one is genuinely uncertain — say that rather
than treating the boundary as exact.

---

## KO001 — will a frameshift here destroy the protein?

**Mechanism.** A knockout works by frameshifting the coding sequence. Where in
the CDS the cut falls decides whether that produces a null allele or a
shortened protein that still works.

**The three cases worth explaining differently.**

A cut in the **last 20% of the CDS** leaves most of the protein intact.
Truncations near the C-terminus are frequently still functional, so this is a
design problem, not a minor note.

A cut **outside the CDS** on a guide marked as a knockout usually means the
coordinate or the intent is wrong. Raise it as a question about the design, not
a risk.

A cut in a **frame-preserving exon** — one whose length is a multiple of three
— can be escaped by skipping that exon entirely, which is a documented route to
a shortened but functional product. This one surprises people, so it is worth
spelling out rather than just quoting the flag.

**Say which transcript.** The check uses one canonical transcript per gene,
preferring MANE Select, and names it. It therefore says nothing about isoforms
using different exons. If the user cares about a specific isoform, this check
has not answered their question.

**Do not promise a null allele.** The check does not model nonsense-mediated
decay escape, splice-site disruption, or whether a truncated protein retains
function — which is the thing they actually want to know. A good KO001 result
means the cut is well placed, not that the knockout will work.

---

## CHR — assembly geometry

Both of these come from the 12 KB centromere track and both are cheap to act
on, so raise them early rather than burying them.

**CHR001 is an input error, not a design risk.** A coordinate past the end of
a chromosome means something is wrong upstream — usually the wrong genome
build. Lead with it and stop interpreting the rest until it is resolved; every
distance in the report depends on those coordinates being right.

Be careful about the inverse claim: the check only catches out-of-range
coordinates. A GRCh37 coordinate normally lands somewhere perfectly valid in
GRCh38, just not where the user meant. **Passing CHR001 is not evidence that
the build is right.** If a user seems unsure which build their coordinates are
in, say that this check cannot settle it.

A non-primary contig (an alt haplotype, patch or unplaced scaffold) is reported
at LOW rather than as an error. It is usually worth asking about, because the
same locus normally also appears on the primary assembly.

**CHR002 flags a region, not a sequence.** Centromeric alpha-satellite and
acrocentric p-arms are tandem repeat. A guide that looks unique there is
usually an artefact of an incomplete reference, and — this is the part worth
volunteering — **off-target prediction in those regions is unreliable in a way
no specificity score reports**. A clean CFD score for a centromeric guide is
not reassurance; it reflects a reference that does not represent the region.

For an acrocentric p-arm target (chr13, 14, 15, 21, 22), ask whether it is
deliberate. Those arms are largely rDNA and satellite, vary in copy number
between individuals, and are poorly represented in the reference. Most targets
there are mistakes, but someone working on rDNA may mean it.

---

## TRN — breaks on different chromosomes

**Mechanism.** Any two simultaneous double-strand breaks in a nucleus can be
joined reciprocally, producing a translocation. Measured in multiplex-edited
human T cells, where it is a release-criterion concern rather than a
theoretical one.

**What the number supports.** The pair count, exactly. Nothing else.

**Do not say.** Anything resembling a frequency. The report states that pair
counts are exact and no rate is assumed; carry that framing through. If the
user wants a number, the honest answer is that it depends on their editor,
dose, cell type and assay, and that the tool refuses to invent it.

**Worth volunteering.** Translocations are not detected by the amplicon
sequencing most people run to confirm their edits. If the population will be
expanded or used therapeutically, a targeted assay is a separate decision.

---

## SET001 — break-pair combinatorics

**Mechanism.** n concurrent breaks give n(n-1)/2 pairs. Exact arithmetic, and
the most under-appreciated fact in multiplex design: going from 3 guides to 6
takes you from 3 pairs to 15.

**Use it as framing, not alarm.** It is the denominator of the problem. It
tells the user why dropping one guide or splitting a delivery helps more than
they expect, which is a useful and actionable thing to know.

---

## XRX — the guides interfere with each other

**XRX001, cross-reactivity.** Two spacers similar enough that each may cut the
other's site. Sequence similarity is exact; whether cross-cutting occurs also
needs a usable PAM at the other site, which needs the genome. Say both parts.

**XRX002, shared off-target locus.** Two guides with a predicted off-target in
the same place. This is a concurrent break pair at a locus nobody is assaying,
which is why it is treated as high severity on a sequence-level signal.

**XRX003, off-target beside another target.** One guide's off-target within
deletion range of another guide's on-target. Reported one tier below PRX001
because the off-target cut is itself uncertain — preserve that hedge.

**Why these matter.** No per-guide tool can produce them. They require
comparing one guide's results against another's, which is outside the frame of
a tool that scores guides individually. If you are explaining why this tool
earns its place, these checks are the answer.

---

## CON — the construct fails before it edits

**Mechanism.** Direct repeats in one construct recombine during cloning and
lentiviral packaging, dropping guides from the array. The failure looks like
poor editing at one site and is actually a missing guide.

**Caveat to state.** The check compares spacers only. In a real array the
repeated scaffold and promoter sequences are the larger substrate, and
assessing those needs the full construct sequence.

**CON002, duplicate spacers,** is almost always a copy-paste error in the set
definition. Mention it first and ask before interpreting anything else — the
rest of the report may be analysing a set the user did not mean.

---

## SEQ — sequence hygiene

**SEQ001, poly-T,** is categorical: Pol III terminates at TTTT and the sgRNA
is truncated. Not fixable by dosing. But it only applies if the guide is
transcribed from U6/H1 — irrelevant for RNP or synthetic RNA, and the report
says so when the delivery method does not settle it.

**SEQ002 GC and SEQ003 homopolymer** are weak population-level correlations.
Report them as minor. Many guides outside the GC window work well. Do not let
a LOW finding here distract from a HIGH finding elsewhere.

**SEQ004 PAM mismatch** is a hard incompatibility: the enzyme cannot cut that
site. Treat it as a definite error in the set definition, not a risk.

**SEQ005 cloning site** breaks assembly, not editing. Say which — the user may
be cloning by a route where it does not apply.

---

## MH — microhomology at the cut

**Mechanism.** MMEJ repair uses short flanking repeats, producing predictable
deletions. The pattern enumeration is deterministic and exact.

**Two checks, and only one runs.** MH002 is the published weighted score and
supersedes MH001 when its table is installed. If you see MH001 instead, the
table is missing and you are reading an **unweighted** count ratio — say
"unweighted" every time you quote it, because longer microhomologies and
shorter deletions dominate heavily in reality and the unweighted fraction is
not an outcome frequency. (On the bundled example the two differ: 60%
unweighted against 67% weighted.)

**MH002's out-of-frame score** is the share of total pattern score contributed
by frame-shifting deletions. Higher favours knockout. The floor is a
convention (`oof_floor`, default 50), not a decision boundary.

**Both model MMEJ only,** and ignore the +1 insertions that dominate at many
sites. A low out-of-frame score is not a prediction that knockout will fail —
it is a reason to prefer a different cut site if a clean frameshift matters.

---

## The quantitative scores — ONT001, OFF003, OFF004

These arrive from published coefficient tables and are the findings most likely
to be overstated, because a number out of 100 reads as precision.

**They are not probabilities.** "CFD specificity 51/100" is not a 51% chance of
anything. Report the number, the floor it is being compared against, and the
policy that set the floor — all three are in the finding.

**Quote the limitation that ships with the score.** Each finding carries it:
Rule Set 1 predicts *cutting*, not knockout, and was fitted on one library,
cell type and construct. CFD was fitted for SpCas9 with NGG and is unvalidated
for other orthologs or high-fidelity variants. Dropping that clause makes the
number sound more transferable than it is.

**OFF004 (MIT) is superseded by OFF003 (CFD).** Where they disagree, prefer
CFD. Mention MIT only if the user is reproducing a historical guide selection.

**A specificity score is a statement about the list you supplied,** not about
the genome. 100/100 means no off-target activity *among the rows given*. If the
list came from a search at ≤3 mismatches, the score says nothing about 4.

**Distinguish three different n/a reasons.** OFF003 blocks on
`table:cfd@doench2016` when the table is missing, on
`guides[].offtargets[].sequence` when the rows carry only coordinates, and on
`editor <name>` when the editor is too far from SpCas9 for the weights to mean
anything. The first needs a fetch, the second the user can fix in a minute,
and the third is permanent for that platform. Say which.

**A refusal on editor grounds is not a gap in the analysis.** When the score
is withheld for SaCas9, Cas12a or a TIGR-Tas system, the off-target work has
not stopped: `OFF001` mismatch counts, `OFF002` the protected-locus screen,
`XRX002` shared loci and `XRX003` adjacency all still run, because they are
arithmetic on the rows supplied. Say that explicitly — otherwise "CFD n/a"
reads as "specificity unassessed", which is more alarming than the truth.

**Why the number is withheld rather than caveated.** The weights are keyed by
position relative to a 3' NGG PAM over 20 nt. For a PAM-free system like
TIGR-Tas, specificity comes from two spacers pairing both strands instead of a
PAM plus one spacer, so there is no such axis and no PAM term — a score would
be a category error, not an approximation. If a user asks for it anyway, that
is the explanation to give.

**OFF005 is a data-integrity finding, not a biological one.** It means a row's
declared mismatch count disagrees with its own sequence. Lead with it, because
every score computed from those rows is suspect and the tool cannot tell which
value is wrong.

---

## n/a findings — the most important section

A check reporting n/a has **not run**. The report groups these under
`NOT CHECKED` with the resource that is missing, and the header says plainly
that absence of a flag there is not evidence.

**Carry this into every verdict.** The sentence "no blocking issues" is
incomplete on its own. The complete version names what was not examined.

**Do not substitute your own knowledge for a missing resource.** If chromatin
accessibility was not checked, do not offer an impression of whether the locus
is open in that cell line. The value of this tool is that the user can tell
exactly which claims are grounded; filling gaps from memory destroys that, and
it is not recoverable by a hedge, because the sentence still reads as an answer.

**The right move** is to name the resource and what it would buy:
"`db:centromere@GRCh38` is small and would settle whether that pair spans a
centromere — worth installing if you work on this locus often."
