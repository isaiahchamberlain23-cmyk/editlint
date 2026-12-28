# editlint

Deterministic pre-flight checks for multiplex genome-editing guide sets,
exposed as an MCP server with a companion skill.

Per-guide tools score one guide at a time, well. None of them can see a
property of a *pair* — two cuts close enough to delete the span between them,
or two guides sharing an off-target locus. Those are the failure modes that
only appear when the guides are in the same cell at the same time, and they
are arithmetic, not inference.

```powershell
pip install editlint
```

Run against a three-guide TIGR-Tas set on the beta-globin locus:

```
MULTIPLEX EDIT SET — 3 guides, GRCh38, HUDEP-2
cell-line-ko policy · plasmid-array · all concurrent · set 6e2f49

⛔ HIGH — s1 & s2 proximity — 41.5 kb on chr11
   chr11:5,227,000 and chr11:5,268,517 — 41.5 kb apart, same
   chromosome
   two concurrent double-strand breaks; the intervening segment can
   be deleted or inverted
   7 genes lie entirely in the interval (4 protein-coding) — see
   PRX003
   does not span the chr11 centromere (GRCh38)
   → use a base or prime editor for s1 and s2, or stage the edits

⛔ HIGH — s1 & s2 — 7 genes in the segment at risk on chr11
   7 genes lie entirely between the cuts and would be lost by a
   deletion, 4 protein-coding
   coding: HBD, HBG1, ENSG00000284931, HBG2
   3 genes span a breakpoint and would be truncated rather than
   removed, including HBB, HBE1
   whether any of these are common-essential: not checked
   (db:essential@depmap)
   classified by coding extent, not by the annotation's gene span,
   which read-through transcripts can inflate hugely
   → check whether losing these is acceptable before delivering both
   guides together

⛔ HIGH — s1 & s3 — shared off-target locus at chr8:127,000,000
   2 guides have a predicted off-target within 100 bp of each other
   locus: chr8:127,000,000:+ PCAT1 lncRNA
   two cuts at one unintended locus is a break pair nobody is
   assaying
   → re-site one of the guides
```

Three things in that report are the point. The gene list is classified by
**coding extent**, not by the annotation's gene span, because a read-through
transcript inflates a GENCODE record enormously — HBG2's record covers 252 kb
while its coding sequence is 1.4 kb. The centromere line is a check that *ran*
and found nothing, not a silence. And the shared off-target locus is a
comparison between two guides' off-target lists, which is not a thing a
per-guide scorer is shaped to do.

Every run ends by saying what it could not do:

```
OVERALL — 2 blocking, 4 warnings · 17 checks could not run
NOT CHECKED — absence of a flag below is not evidence:
   table:cfd@doench2016 — CFD-weighted off-target specificity
   [OFF003 for 4 guides]
   db:genes@gencode — genes in interval, off-target annotation, exon
   position [KO001/PRX003 for g1, g2]
   db:atac@cell-line — chromatin accessibility at target [CTX001 for
   4 guides]
   ...
```

That footer is from a **fresh `pip install` with no data fetched** — which is
why it is long. The tool ships no coefficient values (see
[Install](#install)), so on first run the arithmetic checks work and the
table-backed ones name the resource they are waiting for. Fetching the tables
takes the same set from 17 unavailable checks to 10.

## The idea

Reviews of multiplex editing list as an open question how AI and ML can be used
to design, predict and interpret multiplex editing outcomes. The usual reading
of that is "train a model". There is a cheaper answer available right now.

Split the problem in two:

**The measurement is arithmetic.** The failure modes specific to multiplexing
are distances between coordinates, Hamming distances between strings, counts of
pairs, longest common substrings, and graph colouring. Nothing here needs to be
learned. And several published predictors are themselves closed-form — Rule Set
1 is a linear model with tabulated weights, CFD is a product of per-position
penalties, the microhomology out-of-frame score is a weighted enumeration. "No
training" is not a limitation; the published models *are* arithmetic.

**The interpretation is the language model's job.** Deciding whether a 41.5 kb
break pair matters for this experiment, what to do instead, and how to explain
it to a collaborator is reasoning over context, and a frozen pretrained model is
already good at it. It does not need to be taught genome editing to be useful
here; it needs to be given accurate, attributed numbers and prevented from
embellishing them.

So: a deterministic engine that computes and renders, and an agent that reads
and reasons. The interface between them is text, because text is what the agent
is good at reading.

## What it checks that per-guide tools cannot

CRISPOR, GuideScan2 and CHOPCHOP score one guide at a time, well, and
Cas-OFFinder enumerates off-targets without scoring them at all. A tool
scoping one guide structurally cannot see a property of a pair:

- **PRX** — two concurrent breaks on one chromosome; the intervening segment is
  deleted or inverted. Gated on lesion type, so base and prime editors do not
  trigger it, which is why "switch to a base editor" is a mechanistic fix and
  not hand-waving. A pair straddling a centromere is escalated past its
  distance band, because deleting across one does not shorten the chromosome —
  it removes the kinetochore from one product. With GENCODE installed it also
  names what is in the segment, separating genes lost outright from genes
  truncated at a breakpoint.
- **TRN** — concurrent breaks on different chromosomes; reciprocal joining.
- **XRX** — guides that cross-target each other, guides that share an
  off-target locus, and one guide's off-target sitting within deletion range of
  another guide's on-target.
- **CON** — direct repeats between spacers in a single array, which recombine
  during cloning and packaging and silently drop guides.
- **SET** — n(n-1)/2 break pairs, nuclease load, competing repair templates.

Plus the per-guide hygiene checks and the published quantitative scores, so
the report is self-contained, and a staging planner that turns "stage the
edits" into an actual schedule by exact vertex colouring of the interference
graph.

`python -m editlint checks` lists all 32.

## Prior art

The off-target search is a solved problem and this does not try to redo it.
editlint has no genome index and performs no off-target search of its own. The
`OFF` and `XRX` checks are input-only: feed them rows from one of the tools
below, or they report NA and name what is missing.

| tool | scope | what it returns |
| --- | --- | --- |
| [Cas-OFFinder](https://doi.org/10.1093/bioinformatics/btu048) | one guide | enumerates sites under a mismatch and DNA/RNA bulge budget, not limited by mismatch count. No score and no ranking — pair it with CFD or MIT. |
| [GuideScan2](https://doi.org/10.1186/s13059-025-03488-8) | one guide | trie-indexed enumeration plus a 0–1 specificity score, flexible PAM and off-target definitions, and scoring for guides outside its own database |
| [CRISPOR](https://doi.org/10.1093/nar/gky354) | one guide, plus batch mode | ranks guides in an input sequence by off-target and on-target score; also cloning and validation primers |
| [crisprDesign](https://doi.org/10.1038/s41467-022-34320-7) | one guide, and pairs | the broadest of these — annotation, SNP overlap, conservation, base-editor alleles, library ranking, paired design |
| [CRISPECTOR](https://doi.org/10.1038/s41467-021-22417-4) | the whole set | pairwise translocation detection from paired treated/control NGS — after the experiment, not before |

Paired design is not new either. [GuideScan](https://doi.org/10.1038/nbt.3804)
shipped paired-gRNA design for excision in 2017 and crisprDesign has it too, so
the n = 2 deletion case has been covered for years.

What none of them does is join result sets *across* guides at design time.
Cas-OFFinder reports guide A's three-mismatch hit at chr7:1,234,567 in one run
and guide B's at chr7:1,234,890 in another, each a defensible pass on its own.
Together they are two cuts 323 bp apart at a locus nobody targeted. Thirteen of
the 32 checks here are `pair`- or `set`-scoped for that reason, and `CON` is
further out of reach still: direct repeats between spacers in one array are a
property of the construct rather than of the genome, so no amount of genome
searching will turn them up.

### How well founded this is

Mixed, and worth saying so here rather than leaving it implied.

Supporting it: editing a tandem array of seven *NRX1* genes spanning ~100 kb in
poplar with a single guide produced large genomic dropouts, translocations and
complex inversions, which is `PRX003` as a wet-lab result
([Chen et al. 2023](https://doi.org/10.1089/crispr.2022.0096)). And Cas12a mice
varying both guide number and position within four-guide arrays found
triple-knockout fitness "largely explainable by one- and two-gene effects"
([Hebert et al. 2025](https://doi.org/10.1038/s41551-025-01407-7)). If
higher-order interactions largely decompose into singles and pairs, pairwise
arithmetic is the right shape for the problem rather than a cheap substitute
for a trained model.

Against it: four Cas12a sgRNAs per gene across more than 2,000 guides in
Drosophila were "well tolerated" and did not cause "widespread proximity
effects" ([Port et al. 2026](https://doi.org/10.1038/s41467-026-68434-z)) — a
different organism, and guides packed inside one gene rather than scattered
across a genome, but genuine counter-evidence. And translocation levels depend
on *repeated cleavage* at the target site, addressed by fusing TREX2 onto Cas9
rather than by choosing guides differently
([Yin et al. 2022](https://doi.org/10.1038/s41467-022-28900-w)): the largest
known lever sits upstream of anything a design-time linter can see.

So this is not a risk model and it reports no probability. It reports that a
geometry known to produce rearrangements is present in a submitted set, shows
the arithmetic, and leaves the judgement to the reader.

## Provenance gating

This is the part that keeps it honest.

Every number is tagged `arith` (from the submitted input), `table:<id>@<version>`,
`db:<id>@<build>`, `assumption`, or `given`. **A check that cannot get its
inputs reports n/a. It never guesses, and it never silently disappears from the
report.** The `NOT CHECKED` footer is rendered as part of the verdict, with the
line "absence of a flag below is not evidence".

No third-party data is committed here. The coefficient tables are obtained by
`scripts/fetch_tables.py`, which prints each source's licence, downloads,
verifies, and records provenance — the paper the values come from, the URL, the
upstream checksum and the timestamp — inside each table file. Inventing CFD
values or Rule Set weights would produce a tool that looks quantitative and is
noise, which is the worst possible outcome for something people make decisions
with.

**The `installed` flag is not taken on trust.** A table counts as installed
only if it loads, matches its declared shape (row count, key pattern, value
range) and matches its recorded checksum. Anything else is reported as a
verification failure and gates its check exactly like a missing table:

```
FAILED VERIFICATION (treated exactly like missing)
   table:cfd@doench2016 — expected 256 rows, found 2; a partially
   transcribed table silently degrades every score computed from it
```

The microhomology pair shows the discipline in miniature. The *enumeration* of
patterns (MH001) is exact arithmetic and runs with nothing installed, reporting
an explicitly **unweighted** frame fraction. The *weighted* out-of-frame score
(MH002) needs the published formula constants, and when they are installed it
supersedes MH001 — because the two deduplicate patterns by different criteria,
and reporting both would put two different pattern counts in one report. On the
bundled example the unweighted fraction is 60% and the weighted score is 67%,
which is why the weighting is worth having.

## Install

```powershell
pip install editlint
```

That installs **exactly one package and no dependencies** — the engine and the
CLI are stdlib-only, and that claim is meant to hold for the install and not
just the source tree. For the MCP server:

```powershell
pip install "editlint[mcp]"
```

`mcp` is an extra rather than a dependency because it carries about 30
transitive packages, including a full web stack. Running the CLI in CI should
not drag that in, and `editlint-mcp` says which extra to install if it is
missing.

Either way you get **no third-party data at all**. The arithmetic checks work
immediately; the table-backed ones report n/a naming the resource they need.

The data is fetched, never vendored, and the reason is licensing: the Rule Set
1 weights reach this project through a source whose licence restricts
commercial use, and its own guidance is that commercial users should take the
values from the paper. Redistributing them to every `pip install` would
contradict that, so the wheel carries the manifest and the instructions and
nothing else. `data/tables/README.md` lists each source and its terms.

To fetch them you currently need a clone — the fetch script is not yet exposed
as a console entry point:

```powershell
git clone https://github.com/isaiahchamberlain23-cmyk/editlint && cd editlint
```

```powershell
pip install -e ".[dev,mcp]"
```

```powershell
python scripts/fetch_tables.py --list
```

```powershell
python scripts/fetch_tables.py --accept-licenses --cross-validate
```

```powershell
python -m editlint resources
```

That installs four coefficient tables and two annotation resources, enabling
ten checks: CFD specificity (OFF003), MIT specificity (OFF004), Rule Set 1
on-target efficiency (ONT001), the weighted out-of-frame score (MH002),
centromere-straddling break pairs (PRX002), centromeric and acrocentric p-arm
targets (CHR002), coordinate validity (CHR001), genes in the intervening
segment (PRX003), cut position within the CDS (KO001), and the protected-locus
screen (OFF002).

The GENCODE step is the slow one — a 76 MB download, streamed and discarded,
with only a derived index kept. Skip it with `--only cfd,mit,ruleset1,mh_pattern,centromere`
if you want the fast resources first.

Three of those installs are worth singling out.

The CFD values were checked against a second independent transcription and
**all 256 agreed to the last decimal** — two projects transcribing the same
supplementary table and agreeing exactly is the strongest available evidence
that these are the published numbers. `--cross-validate` reproduces it, and
the result is stored in the table and shown by `resources`.

The centromere track is 12 KB of UCSC cytoBand data and the best value of
anything here. Besides the three checks, the chromosome lengths it carries
**identify the assembly**: GRCh38 has chr1 at 248,956,422 and GRCh37 at
249,250,621, so a wrong-build file is rejected rather than silently shifting
every centromere by hundreds of kilobases.

The gene index does more than answer PRX003. It also annotates off-target rows
given as bare coordinates — which is how most people paste them out of
Cas-OFFinder. Without it, the protected-locus screen only catches off-targets
the user had already looked up, meaning the ones they already knew about. The
report distinguishes a label it derived from one the user supplied, because
those are different claims.

The remaining `db:` resources — genome sequence, ATAC, karyotype,
essentiality — are large, user-specific or cell-line-specific, are not
fetched, and keep three checks gated. `data/tables/README.md` has the details.

Register the MCP server with your client:

```json
{
  "mcpServers": {
    "editlint": {
      "command": "editlint-mcp",
      "args": []
    }
  }
}
```

Then install the skill:

```powershell
Copy-Item -Recurse skills/editlint "$HOME/.claude/skills/editlint"
```

```bash
cp -r skills/editlint ~/.claude/skills/editlint
```

The server gives the agent the numbers; the skill tells it how to talk about
them without overstating — which, for a tool whose output reads authoritative,
is half the work. It carries the hard rules: that "no flags" means only the
checks that ran found nothing, that the `NOT CHECKED` footer is part of the
report rather than an appendix, that severity tiers are an ordering and not
probabilities, and that numbers are quoted verbatim rather than rounded into
prose.

## CLI

```powershell
python -m editlint lint examples/demo_set.json
python -m editlint lint examples/demo_set.json --policy therapeutic
python -m editlint lint examples/demo_set.json --json
python -m editlint stage examples/demo_set.json
python -m editlint explain PRX001
python -m editlint resources
python -m editlint checks
```

`--glyphs ascii` for terminals that mangle the severity glyphs. Exit code is 1
when there are blocking findings, so it drops into CI.

The text report shows at most 200 findings and states how many it withheld;
`--max-findings N` changes the limit and `--max-findings 0` removes it. The
counts in `OVERALL` always describe every finding, capped or not. `--json` is
uncapped by default, because a redirect to a file is not a context window.

## Platforms

The split is the same one the whole design rests on. **Interaction checks work
from cut coordinates, so they do not care which protein made the break** —
proximity, centromere straddling, genes in the segment, break-pair
combinatorics, CDS position, shared off-target loci. Those run for any editor,
including non-Cas systems.

**The fitted scores do care.** CFD, MIT and Rule Set 1 were measured on SpCas9
with a 3' NGG PAM over a single 20-nt spacer, and their weights are keyed by
position on that axis. So they are tiered by how far an editor departs from it:

| editor class | behaviour |
|---|---|
| SpCas9, its high-fidelity variants, and the nickase / base / prime editors built on its grammar | scores computed |
| a different protein sharing that grammar | computed only with `assumptions.allow_extrapolated_scores` |
| a different PAM or geometry (SaCas9, Cas12a) | refused, with the incompatibility named |
| PAM-free (TIGR-Tas) | refused |
| unrecognised | refused |

That last row is worth a note: the conservative choice runs *opposite ways* for
the two families. An unknown editor is assumed to make a double-strand break,
because that is the cautious assumption for rearrangement risk. The same
ignorance is a reason to refuse to score, not to score anyway.

Refusing a score does not blind the off-target analysis — mismatch counts, the
protected-locus screen and the cross-guide locus comparisons are arithmetic on
the rows you supply, and keep running.

**TIGR-Tas** is modelled as `TasR`, `TasH` and `Tas-Nop`. Cas9 requires a PAM
as a licence to cut; Tas gets the same self/non-self discrimination from
requiring two correct spacer pairings instead, each engaging one strand. So the
PAM is not merely a coordinate anchor for the fitted scores — it is part of the
specificity budget, which Tas partitions differently. Supply `cut_site` rather
than `site` for Tas guides: cleavage leaves 8-nt 3′ overhangs, so the break is
a range, and the tool asks for the coordinate rather than inventing an offset.

## Policies

Same facts, different gates. `research-screen` tolerates rearrangement risk and
cares about library integrity; `cell-line-ko` is the default; `therapeutic`
makes MED findings blocking and escalates every same-chromosome pair. On the
bundled four-guide example with the tables fetched, `cell-line-ko` gives 3
blocking findings and a 2-stage plan, `research-screen` gives 2, and
`therapeutic` gives 11 and one guide per stage — which is the honest
consequence of treating every concurrent break pair as a liability, not a bug.

## MCP tools

| tool | purpose |
|---|---|
| `lint_edit_set` | the main pass; returns the report as text |
| `explain_check` | method, thresholds, limits and citations for one check |
| `plan_staging` | partition the set into stages by exact graph colouring |
| `propose_alternatives` | scan a locus for candidate replacement guides |
| `list_resources` | what is installed, so provenance is inspectable |
| `list_checks` | the index of everything that could be checked |

## What this is not

- **Not an off-target search.** Genome-wide mismatch search needs an index, not
  arithmetic. Run Cas-OFFinder or CRISPOR and pass the rows in; the value added
  is the comparison *between* guides.
- **Not a reliable efficiency predictor.** Rule Set 1 is implemented and runs
  once its table is installed, but it predicts cutting rather than knockout and
  was fitted on one library, cell type and construct. Every score is reported
  with that limitation attached.
- **Not a cross-platform scorer.** The fitted models are SpCas9-specific and
  the tool refuses them elsewhere; see below.
- **Not calibrated.** Severity tiers are an ordering, not probabilities. The
  engine reports exact break-pair counts and refuses to convert them into an
  expected rearrangement frequency unless you supply a rate yourself.
- **Not a substitute for the assay.** Nothing here detects a translocation. It
  tells you when to go looking for one.

## Layout

```
src/editlint/
  model.py                types, parsing targets, formatting helpers
  editors.py              editor geometry and lesion type
  resources.py            resource registry and provenance gating
  policy.py               severity profiles
  registry.py             check metadata: method, thresholds, limits, citations
  checks_sequence.py      per-guide checks
  checks_interaction.py   pairwise and set-level checks
  microhomology.py        MMEJ pattern enumeration (unweighted)
  tables.py               table loading, schema and checksum verification
  tracks.py               centromere / chromosome geometry, build detection
  genes.py                GENCODE gene index, interval queries, CDS geometry
  scoring.py              CFD, MIT, Rule Set 1, Bae out-of-frame
  staging.py              interference graph colouring
  alternatives.py         PAM scan for candidate guides
  engine.py               parsing and orchestration
  render.py               text rendering
  server.py               MCP adapter (no logic)
scripts/
  fetch_tables.py         obtain, verify and install tables and tracks
data/
  resources.json          shipped defaults; claims nothing is installed
  resources.local.json    what this checkout fetched (git-ignored)
  tables/README.md        sources, licences, verification
examples/
  demo_set.json           beta-globin pilot; proximity, off-targets, scores
  centromere_set.json     centromere straddling and bad-region targets
  tas_set.json            TIGR-Tas set; cross-guide off-target comparisons
  aga_template.json       fill-in-the-blanks starting point, real coordinates
  aga_set.json            androgenetic alopecia; the only set whose spacers
                          are real GRCh38 sequence, not illustrative
skills/editlint/
  SKILL.md                workflow and the rules on overstatement
  reference/              input format, per-finding interpretation guidance
```

The engine is stdlib-only; `mcp` is needed only for the server. The arithmetic
should be auditable without a dependency tree.

## Status

Twenty-nine of the 32 checks run, with 186 tests across seven modules. Three
remain gated on resources that are large or cell-line-specific: chromatin
accessibility (CTX001), locus copy number (CTX002) and co-essentiality
(SET004). They report n/a naming the resource they need, which is the intended
state until you install the data.

Three known gaps in the packaging, stated here rather than discovered later:

- **`pip install` cannot fetch tables.** `scripts/fetch_tables.py` is not
  exposed as a console entry point, so turning on the quantitative scores
  needs a clone. Making it `editlint-fetch` also means deciding where an
  installed copy writes its data, since `site-packages` is the wrong answer.
- **`mcp` is pinned below 2.0.** `server.py` is written against v1's
  `FastMCP`, which 2.x renamed to `MCPServer`. Unpinned, `pip install` would
  resolve to 2.x and give you a working CLI with an MCP server that raises on
  import. The migration is small; it is a change, not a packaging fix.
- **Nothing has been run against a published multiplex panel.** Every example
  here uses illustrative spacers at approximately real coordinates, so the
  coordinate-derived findings are real and the sequence-derived ones are
  arithmetic on invented sequence. Each example file says so in its own
  `notes`. Until a real panel goes through it, the thresholds are reasoned,
  not calibrated.

The scoring code is original, written from the published method descriptions
and cited per function. Four classes of bug get specific attention in the
tests, all chosen because they fail *silently* — the output stays plausible:

- `tests/test_tables.py` pins CFD against exact table entries and asserts its
  argument asymmetry. Building the lookup key backwards yields numbers in
  range that are wrong for every mismatch.
- `tests/test_tracks.py` pins the centromere boundary on both edges. UCSC
  cytoBand is 0-based half-open and `Site` is 1-based inclusive.
- `tests/test_genes.py` pins minus-strand CDS offsets, parallel-array
  alignment, and the long-gene overlap case. It also pins the read-through
  problem described below, which the test suite caught only because the
  assertion was written against real gene names rather than a count.
- `tests/test_capping.py` pins the report cap. A set of n guides yields O(n²)
  pairwise findings: 300 guides produced 90,027 of them, a 44.5 MB text
  report and a 69 MB JSON one, which is reachable by a tiling screen rather
  than only by abuse. The tests assert that `OVERALL` still counts findings
  the reader cannot see, that the shortfall is stated, that severity decides
  what survives, and that capping `not_checked` keeps every distinct check
  represented — 1,802 of those entries at 300 guides cover only 8 checks, so
  a plain slice could hide six of them. A cap that quietly shrank the totals
  would make "no blocking issues" mean "none that fit".

That last one is worth recording. A GENCODE gene record spans the union of all
its transcripts, so a read-through transcript inflates it enormously: HBG2's
record covers 252 kb while its coding sequence is 1.4 kb. Judging gene loss by
the record reported HBG2 as merely *truncated* by a cut 14 kb past its stop
codon, when the whole protein is in fact deleted. PRX003 and the off-target
annotation therefore classify by **coding extent**, falling back to the record
only for genes with no coding model.

## Licence

Copyright (C) 2026 Isaiah Chamberlain

editlint is free software: you can redistribute it and modify it under the
terms of the GNU Affero General Public License as published by the Free
Software Foundation, either version 3 of the licence or, at your option, any
later version. It is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See `LICENSE` for the full text, or
<https://www.gnu.org/licenses/>.

In practice: read it, run it, fork it and modify it freely, inside a company or
out. The obligation is reciprocal rather than restrictive. If you distribute a
modified version, or modify it and let people use that version remotely over a
network, section 13 requires you to offer those users your corresponding source
under these same terms. Running the published version unmodified triggers
nothing.

Versions up to and including commit `8cab08e` were published under the MIT
License. That grant stands for those commits and cannot be withdrawn. These
terms apply from the commit that introduced them onward.

The coefficient tables are **not** covered by this licence and never travel
with it. They carry their own terms, and one source restricts commercial use,
which is why `scripts/fetch_tables.py` retrieves them at runtime and why
neither the repository nor the wheel contains them. Read
`data/tables/README.md` before redistributing anything you have fetched.
