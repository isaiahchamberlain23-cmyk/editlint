# Edit set format

Passed as the `edit_set` argument to `lint_edit_set` and `plan_staging`. JSON
(or YAML on the CLI). Only `guides` is required, but the set-level checks are
the point of the tool and they need coordinates.

## Minimal

```json
{ "guides": [ { "spacer": "GACCTAGCAGTTCAGCATGA", "site": "chr11:5226983:+" } ] }
```

## Full

```json
{
  "name": "beta-globin locus pilot",
  "genome": "GRCh38",
  "cell_line": "HEK293",
  "delivery": "lentiviral",
  "promoter": "U6",
  "concurrent": true,
  "policy": "cell-line-ko",
  "guides": [
    {
      "id": "g1",
      "gene": "HBB",
      "spacer": "GACCTAGCAGTTCAGCATGA",
      "pam": "AGG",
      "editor": "SpCas9",
      "site": "chr11:5226983:+",
      "intent": "knockout",
      "context": "ACGTTCAGG...TTGACCA",
      "offtargets": [
        { "site": "chr17:7676154:-", "mismatches": 3, "gene": "TP53", "region": "intron 2" }
      ]
    }
  ]
}
```

## Set fields

| field | values | effect if omitted |
|---|---|---|
| `genome` | `GRCh38`, `GRCm39`, … | reported as unspecified; no check depends on it yet |
| `cell_line` | free text, e.g. `HEK293`, `K562` | chromatin and copy-number checks have no track to look up |
| `delivery` | `rnp`, `plasmid`, `plasmid-array`, `lentiviral`, `lentiviral-array`, `aav`, `mrna` | Pol III, cloning-site and array-repeat checks cannot decide whether they apply |
| `promoter` | `U6`, `H1`, `T7`, `none` | inferred from `delivery`; when neither is known the Pol III check drops to LOW and says why |
| `concurrent` | `true` / `false` | `true`. Pairwise checks only compare guides present in the same cell at the same time |
| `stages` | `{"g1": 0, "g2": 1}` or `[["g1","g3"],["g2"]]` | with `concurrent: false`, declares an existing schedule so the tool checks each stage separately |
| `policy` | `research-screen`, `cell-line-ko`, `therapeutic` | `cell-line-ko` |

`delivery` ending in `-array` means all the guides sit in one construct, which
turns on the direct-repeat recombination check.

## Guide fields

| field | notes |
|---|---|
| `id` | defaults to `g1`, `g2`, … Used in every finding, so give readable ones |
| `spacer` | protospacer only, no PAM. Non-ACGTN characters are stripped |
| `pam` | checked against the editor's motif. A mismatch is a HIGH finding, not a preference |
| `editor` | see below. Determines the lesion type, which gates the rearrangement checks |
| `site` | **the leftmost genomic coordinate of the protospacer**, 1-based, with the protospacer's strand: `chr11:5226983:+` |
| `cut_site` | if you already know the break coordinate, give it here and it is used as-is |
| `gene` | label only; no annotation lookup happens without `db:genes@gencode` |
| `intent` | `knockout`, `hdr`, `base-edit`, `prime-edit`, `tag`, `crispri`, `crispra`, `enhancer`, `regulatory` |
| `context` | plus-strand sequence around the cut, ~80 nt. Drives microhomology (MH001/MH002) and the Rule Set 1 on-target score, which needs at least 4 nt upstream and 6 nt downstream of the protospacer |
| `context_cut_offset` | index of the cut within `context`. Omit and the spacer is located automatically; if it is not found exactly once, nothing is guessed |
| `offtargets` | rows from a genome-wide search. **An empty list asserts you searched and found none. Omitting the key means the check cannot run** |

### Intent matters more than it looks

`intent` gates whole families of checks, so a wrong value produces confident
irrelevance. The one that catches people: **use `enhancer` or `regulatory`, not
`knockout`, when you are disrupting a regulatory element.** Targeting the
BCL11A erythroid enhancer is a knockout of an element, not of a protein, and
the coding-sequence checks (KO001, the microhomology frame scores) do not apply
to it. With `intent: knockout` the report will correctly but uselessly tell you
the cut is outside the BCL11A coding sequence.

### The coordinate convention

`site` is the **lowest** coordinate the protospacer occupies, regardless of
strand, and `strand` is the protospacer's orientation. For a 20-nt plus-strand
SpCas9 protospacer at `chr11:5226983:+`, the PAM occupies 5227003–5227005 and
the computed cut is at 5227000. Minus-strand protospacers are mirrored.

This is the single most common source of error in guide coordinate handling. If
your upstream tool reports the cut site instead, use `cut_site` and skip the
conversion. Reported cut coordinates are ±1 bp depending on whose definition
you follow, which `explain_check PRX001` states rather than hides.

## Editors

The column that matters is the lesion, because it decides whether the proximity
and translocation checks apply at all.

| editor | lesion | scores | notes |
|---|---|---|---|
| `SpCas9` | DSB | yes | blunt cut 3 bp 5' of the PAM; the reference platform |
| `SpCas9-HF1`, `eSpCas9`, `HiFi-Cas9` | DSB | yes | high-fidelity; changes the off-target recommendation |
| `Cas9-D10A` | nick | yes | single nick |
| `BE4max`, `ABE8e` | nick | yes | base editors; no DSB, so proximity risk does not apply |
| `PE2`, `PE3` | nick | yes | prime editors |
| `dCas9` | none | yes | CRISPRi/a |
| `SaCas9` | DSB | no | `NNGRRT` PAM |
| `AsCas12a`, `LbCas12a` | DSB | no | 5' `TTTV` PAM, 23-nt spacer, staggered cut |
| `TasR`, `TasH` | DSB | no | TIGR-Tas nucleases (RuvC, HNH); PAM-free |
| `Tas-Nop` | none | no | Tas without a nuclease domain: binds only |
| `TIGR-Tas` | DSB | no | unspecified Tas; assumed to cut |

An unrecognised editor name is assumed to make a blunt DSB — the conservative
assumption — and flagged so you know the assumption was made.

### The "scores" column

`no` means CFD (OFF003), MIT (OFF004) and Rule Set 1 (ONT001) report n/a for
that editor rather than returning a number. Those three models were measured
on SpCas9 with a 3' NGG PAM over a single 20-nt spacer, and their weights are
keyed by position on that axis. For a different PAM, a different geometry, or
a PAM-free system, the weights index nothing — the result would be a category
error, not an approximation, so the tool refuses it the same way it refuses a
check whose table is missing.

Everything else still runs. The interaction checks work from cut coordinates,
and `OFF001`/`OFF002`/`XRX002`/`XRX003` are arithmetic on the off-target rows
you supply. Refusing the weighted score does not blind the off-target
analysis.

`assumptions.allow_extrapolated_scores` opts in for a *different protein that
shares SpCas9's grammar*. It does not enable scores for a different PAM or a
PAM-free system.

### TIGR-Tas

Supported for everything that depends on the lesion rather than the enzyme.
Two things to know:

**Supply `cut_site`, not `site`.** Cleavage leaves 8-nt 3' overhangs, so the
break is a short range rather than a point, and the offset from the guide is
not pinned down well enough here to compute a coordinate. Rather than guess an
offset — which would silently shift every distance in the report — the tool
asks for the cut site and names that field. With it supplied, every
interaction check runs normally.

**The paired-spacer guide is not modelled.** A tigRNA carries two spacers
engaging opposite strands; the sequence-level checks (GC, homopolymer,
hairpin, cross-reactivity) treat the whole thing as one spacer, and the report
says so per guide. This is also why a 20-nt spacer gets flagged against
`TasR`'s 30–45 nt range: a Cas9 spacer is not a tigRNA.

If you supply a `pam` for a Tas guide it is flagged, because a stray PAM
usually means the row was carried over from a Cas9 design.

## Off-target rows

Either an object:

```json
{ "site": "chr17:7676154:-", "mismatches": 3, "gene": "TP53", "region": "intron 2",
  "sequence": "GTCCTAGCGGTTCAACATGA", "pam": "AGG" }
```

or a compact string, convenient when transcribing from a table:

```json
"chr17:7676154:- 3mm TP53 intron 2"
```

`chrom`/`pos`/`strand` work in place of `site`, and `mm` in place of
`mismatches`. A `cfd` value from your upstream tool is carried through.

**Include `sequence` whenever you have it.** Coordinates alone are enough to
count off-targets and to compare them against other guides' targets, but the
weighted specificity scores need the actual off-target protospacer. Give it as
a 20 nt `sequence` plus a `pam`, or as a 23-mer `sequence` which is split
automatically. Without it, OFF003 and OFF004 report n/a naming
`guides[].offtargets[].sequence` — distinct from the table being missing.

If a row's `mismatches` disagrees with its own `sequence`, OFF005 flags it.
That usually means a transcription error upstream, and every score computed
from that row is suspect.

This tool does not enumerate off-targets — genome-wide mismatch search needs an
index, not arithmetic. Run Cas-OFFinder or CRISPOR and pass the rows in. What
this tool adds is the comparison *between* guides: shared off-target loci, and
off-targets that sit close to another guide's on-target.
