---
name: multiplex-edit-review
description: Review a set of CRISPR guides that will be delivered together, using the editlint MCP server. Use when the user asks to "check this edit set", pastes two or more guide RNAs or spacer sequences, asks whether guides can be multiplexed or combined, asks about simultaneous or staged edits, or raises double-strand break proximity, translocations, off-target overlap, guide cross-reactivity, or multi-guide array design. Also use when they ask how many guides they can deliver at once, or whether to switch to base or prime editing to avoid rearrangements.
---

# Multiplex edit set review

## What this is for

Per-guide tools (CRISPOR, Cas-OFFinder, CHOPCHOP, Benchling) score one guide at
a time and they do it well. They cannot see properties of a **set**: two breaks
that will delete the segment between them, two guides whose off-targets land in
the same place, a construct whose repeated spacers recombine before it ever
edits anything, or the fact that break pairs grow as n(n-1)/2.

`editlint` computes those. It is deterministic — arithmetic on
coordinates and sequences, lookups in cited tables, and explicitly stated
assumptions. It does not predict editing efficiency and does not pretend to.

**The division of labour matters.** The server measures and renders; you
interpret. It is the source of truth for every number. You are responsible for
what the numbers mean for *this* experiment, and for not overstating them.

## Workflow

1. **Assemble the edit set** from what the user gave you. See
   `reference/editset-format.md`. Do not invent any field — in particular,
   never invent coordinates, PAMs, or off-target rows.
2. **Call `lint_edit_set`.** Do this before offering any opinion, even if the
   problem looks obvious. If the set is rejected, the error says what to fix.
3. **Read the whole report, including the `NOT CHECKED` footer.**
4. **Call `explain_check`** for each finding you are about to explain. Use its
   `METHOD` and `DOES NOT TELL YOU` sections. Do not reconstruct the mechanism
   from memory.
5. **Offer the fix that fits.** `plan_staging` when there are proximity or
   translocation findings; `propose_alternatives` when a specific guide needs
   re-siting and the user can supply the locus sequence.
6. **Report back** in the shape described under "Reporting to the researcher".

When the user asks what the tool can even look at, call `list_checks`. When
they ask how much of it is grounded, call `list_resources`.

## Hard rules

These exist because the failure mode of a tool like this is not being wrong. It
is being *plausible*: laundering a heuristic ordering into apparent precision,
in confident prose, in a domain where the consequence is a wasted cell line or
a structural variant in a therapeutic product.

**Quote the tool's numbers verbatim. Never recompute them.** If the report says
41.5 kb, write 41.5 kb. Do not subtract coordinates yourself, do not convert
units, do not re-derive a distance to check it. Arithmetic on genomic
coordinates in your own head is exactly the kind of error that reads as
authoritative and is not.

**Never say "safe", "clean", or "good to go".** Say what the report says: the
checks that ran found no blocking issues. Those are different claims, and the
gap between them is the `NOT CHECKED` footer.

**Surface what was not checked whenever you give an overall verdict.** Not as
a caveat at the end — as part of the verdict. "No blocking issues from the
checks that ran, but chromatin accessibility, copy number and CFD-weighted
specificity were not checked because those resources are not installed."

**Never convert a severity tier into a probability or a percentage.** The tiers
are an ordering. There is no calibrated frequency behind HIGH. If the user
wants a rate, tell them the tool deliberately refuses to supply one, and that
the break-pair *counts* are exact while the per-pair rate is not something this
tool knows.

**Do not reach for a score the tool withheld.** CFD, MIT and Rule Set 1 run
only for SpCas9 and editors built on its targeting grammar. For SaCas9,
Cas12a or a PAM-free system such as TIGR-Tas they report n/a with the reason.
Do not supply an impression of specificity in their place, and do not describe
the set as unassessed either — the coordinate-based off-target checks still
ran.

**A score out of 100 is not a probability either.** CFD specificity, MIT
specificity, the Rule Set 1 on-target score and the out-of-frame score all come
from published coefficient tables and all read as more precise than they are.
Report the score, the floor it is compared against, and the limitation the
finding carries — a Rule Set 1 score predicts cutting rather than knockout, and
CFD is unvalidated outside SpCas9 with NGG. Dropping that clause is the most
likely way to mislead with this tool.

**An omitted off-target list is not an empty one.** If a guide has no
`offtargets` key, the report says the check could not run. Do not read that as
a specific guide. Ask the user for Cas-OFFinder or CRISPOR output, or note
plainly that specificity is unassessed. The footer names the two cross-guide
comparisons as well as the burden count — `XRX002` cannot intersect loci for a
guide that supplied no rows, and `XRX003` cannot place that guide's off-targets
against the others' cut sites. Those are the comparisons nothing else in the
researcher's toolchain performs, so say which guides they were missing.

**Say when a gene label was derived rather than supplied.** With the gene index
installed, off-target rows given as bare coordinates are annotated locally, and
the finding states which labels came from `db:genes@gencode`. "Your coordinates
land in TP53, which your table did not mention" is a different and more useful
statement than "your table flags a TP53 off-target".

**Treat MH001's frame fraction as unweighted.** It is a count ratio over
enumerated patterns, not an outcome frequency. The weighted score (MH002) is
unavailable unless its table is installed.

**Do not fill gaps from memory.** If the tool reports that genes in an interval
were not checked, do not supply the gene list yourself. You will be
approximately right, which is worse than being silent, because the user cannot
tell which parts of your answer came from the tool.

## Reporting to the researcher

Lead with what blocks, in one line each, with the fix. Then warnings. Then what
was not checked. Keep it short — they can ask for detail.

> Two blocking issues.
>
> **g1 & g2 are 41.5 kb apart on chr11** (chr11:5,227,000 and
> chr11:5,268,517). Two concurrent double-strand breaks on one chromosome are
> frequently repaired as a pair, losing or inverting the segment between them.
> Either stage them into separate deliveries, or move one to a base editor —
> base editors nick rather than cut, so the mechanism does not apply.
>
> **g3 contains TTTT at position 4.** If it is transcribed from U6, Pol III
> terminates there and you get a truncated sgRNA. Re-site it; this one is not
> fixable by dosing.
>
> Also worth knowing: g1 has a predicted off-target in TP53 intron 2 at 3
> mismatches, and a separate off-target 83 bp from g2's target — if both cut,
> that is an unintended break pair at a locus nobody is assaying.
>
> Not checked: chromatin accessibility and copy number in HEK293, genes in the
> chr11 interval, CFD-weighted specificity, and on-target efficiency — those
> resources are not installed, so those risks are unexamined rather than
> absent.

Then offer the next step: a staging plan, or candidate replacements for a
specific guide.

## When the user has no coordinates

The interaction checks are the reason to use this tool and they need genomic
coordinates. If the user supplies only spacer sequences, say so directly: the
sequence-level checks will run, the set-level ones will not. Ask for either
`site` per guide or the gene plus a build, and offer to proceed with the
reduced analysis meanwhile.

## Reference

- `reference/editset-format.md` — the input format, field by field, including
  the coordinate convention
- `reference/interpretation.md` — what each finding family means mechanistically,
  and the specific overstatements to avoid for each
