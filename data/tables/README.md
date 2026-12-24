# Coefficient tables

This directory holds the tables the table-backed checks need. **Its `.json`
files are not committed.** Obtain them with:

```powershell
python scripts/fetch_tables.py --list              # sources and licences, downloads nothing
python scripts/fetch_tables.py --accept-licenses   # fetch, verify, install
python scripts/fetch_tables.py --accept-licenses --cross-validate
```

Then confirm what landed:

```powershell
python -m editlint resources
```

## Why fetched rather than committed

**Licensing.** The sources carry different terms and one restricts commercial
use, so this repository vendors none of their data. The script prints each
source's licence before downloading and will not proceed without
`--accept-licenses`.

**Provenance.** A fetch records the URL, the upstream file's checksum, the
timestamp and the paper the values come from, into a `provenance` block inside
each table. A committed blob records none of that, and nobody could later tell
whether a value came from a paper or from somebody's recollection.

**Verification.** The installed table is checked structurally before the
manifest is updated, so a half-transcribed table is rejected rather than
quietly scoring with holes in it.

## What gets installed

| file | check | values from | obtained via |
|---|---|---|---|
| `cfd.json` | OFF003 | Doench et al. 2016, Suppl. Table 19 | crisprVerse/crisprScore (MIT) |
| `mit.json` | OFF004 | Hsu et al. 2013 | crisprVerse/crisprScore (MIT) |
| `ruleset1.json` | ONT001 | Doench et al. 2014, Suppl. Table 7 | maximilianh/crisporWebsite (custom licence) |
| `mh_pattern.json` | MH002 | Bae et al. 2014, Suppl. Note | formula constants, no download |

`cfd.json` carries 240 mismatch penalties (12 substitutions across 20
positions) and 16 PAM penalties. `ruleset1.json` carries an intercept, two GC
terms and 70 position-specific single- and dinucleotide weights.

For `ruleset1`, the CRISPOR source file is downloaded **only** to extract the
published numeric table, which its own comment describes as a transcription of
the paper's supplementary table. No CRISPOR code is used, kept or
redistributed. Commercial users should take those values from the paper.

`mh_pattern.json` is not a dataset. The exponential decay constant (20), the
doubled weighting of G and C within the microhomology, and the scale factor
(100) are part of the formula as published.

## Cross-validation

The CFD values were checked against a second, independent transcription —
CRISPOR's `CFD_Scoring` pickles, commit `3aa198f` — and **all 256 agreed to
the last decimal**. Two projects transcribing the same supplementary table and
agreeing exactly is the strongest available evidence that these are the
published numbers. Reproduce it with `--cross-validate`; the result is stored
in the table's `provenance.cross_validated` field and shown by
`python -m editlint resources`.

## Verification is not advisory

A table counts as installed only if it loads, matches its declared shape (row
count, key pattern, value range, kind-specific structure) and matches its
recorded checksum. Anything else is a verification failure, reported in the
same place as a missing table and gating its check identically:

```
FAILED VERIFICATION (treated exactly like missing)
   table:cfd@doench2016 — expected 256 rows, found 2; a partially
   transcribed table silently degrades every score computed from it
```

The earlier version of this file warned that setting `installed: true` without
supplying the data was the one way to make the tool lie to you. That hole is
now closed — the flag is a claim, and `editlint/tables.py` checks it.

## The scorers

The procedures that consume these tables are in
`src/editlint/scoring.py`, written from the published method
descriptions and cited per function. Each returns `(value, problem)` and never
falls back to a default.

One detail worth knowing if you modify them: the CFD lookup key is
`<guide base><off-target base><1-based position>` and is **not symmetric**.
Building it from the complement, or with the two bases swapped, still yields a
number in range — just the wrong one for every mismatch. `tests/test_tables.py`
pins a single-mismatch case against the exact table entry, and asserts the
asymmetry, specifically to catch that.

## The centromere track

`--only centromere` installs `data/tracks/centromere.GRCh38.json`, derived from
the UCSC hg38 cytoBand table. 12 KB, and the best value of any resource here:
it unlocks three checks.

| check | what it catches |
|---|---|
| PRX002 | a break pair straddling a centromere — the deletion product has no kinetochore |
| CHR002 | a target inside centromeric alpha-satellite, or on an acrocentric p-arm |
| CHR001 | a coordinate that does not exist in the declared assembly |

The centromere is taken as the span of the two cytogenetic `acen` bands. Those
boundaries are cytogenetic estimates rather than base-precise, which the
check's `limits` states.

**Coordinate systems.** cytoBand is 0-based half-open, like BED; `model.Site`
is 1-based inclusive. The conversion happens in exactly one function
(`tracks.parse_cytoband`) and the boundary behaviour is pinned on both edges in
`tests/test_tracks.py`. An off-by-one here would be invisible — every report
would still read plausibly.

**The track identifies its own build.** Chromosome lengths are derived from the
band table and compared against known assembly constants: GRCh38 has chr1 at
248,956,422, GRCh37 at 249,250,621. A GRCh37 file is rejected with a message
saying so, rather than silently shifting every centromere by hundreds of
kilobases. A file matching no known assembly is also rejected — the loader
will not guess which build a set of coordinates is in.

Verification additionally requires all 24 primary chromosomes (a partial track
would report "no centromere" for the missing ones, which is indistinguishable
from a real answer), a centromere span inside the chromosome, and a p/q
boundary lying between the two `acen` bands.

## The gene index

`--only genes` installs `data/tracks/genes.GRCh38.json`, derived from the
GENCODE basic annotation for the primary assembly. The GTF is a 76 MB download
that decompresses to roughly 3 GB; it is **streamed line by line and
discarded**, and only the derived index is written. Expect a minute or two.

| check | what it answers |
|---|---|
| PRX003 | what is in the segment two cuts could delete |
| KO001 | whether a frameshift at this cut would destroy the protein |
| OFF001/OFF002 | gene labels for off-target rows given as bare coordinates |

The index holds two things: every gene's span, name and biotype per
chromosome, and the CDS intervals of one canonical transcript per coding gene,
preferring MANE Select over merely Ensembl-canonical. GENCODE v50 yields 78,696
genes and 20,466 coding models (19,229 of them MANE Select), in an 8.5 MB file.

**Gene loss is judged by coding extent, not the gene record.** A GENCODE gene
record spans the union of all its transcripts, so a read-through transcript
inflates it enormously — HBG2's record covers 252 kb while its coding sequence
is 1.4 kb. Classifying by the record called HBG2 "truncated" by a cut 14 kb
past its stop codon when the whole protein was gone. PRX003 and the off-target
annotation use the coding extent, falling back to the record only for genes
that have no coding model.

**No coordinate conversion.** GTF is already 1-based inclusive, the same as
`model.Site`. That is worth stating, because the *absence* of a conversion is
as easy to get wrong as its presence — unlike cytoBand, which does need one.

**Verification** rejects a missing primary chromosome, gene arrays of
mismatched lengths (which would attach every name to the wrong interval while
looking perfectly normal), unsorted arrays, a biotype index outside its
vocabulary, a gene count outside 40,000–100,000, and an index whose gene
positions do not place TP53, HBB and BRCA1 where GRCh38 puts them.

**Queries are linear scans** over a chromosome's sorted arrays — microseconds
at ~2,500 genes per chromosome, and a scan cannot miss the long gene starting
far upstream that makes hand-rolled interval indexes subtly wrong.

## Remaining genome and annotation resources

The other `db:` resources are not fetched — they are large, user-specific or
cell-line-specific. See `data/resources.json` for the list. They keep three
checks gated: chromatin accessibility (CTX001), locus copy number (CTX002) and
co-essentiality (SET004).
