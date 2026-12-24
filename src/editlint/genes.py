"""Gene annotation index, derived from GENCODE.

Unlike the cytoBand track, GTF is already 1-based inclusive, which is what
`model.Site` uses — so there is no coordinate conversion here to get wrong.
That is worth stating explicitly, because the *absence* of a conversion is as
easy to get wrong as its presence.

Two things are indexed:

  genes  every gene's span, name and biotype, per chromosome. Answers "what
         sits between these two cuts".
  cds    the CDS intervals of one canonical transcript per protein-coding
         gene, preferring MANE Select. Answers "will a frameshift here
         actually destroy the protein".

Queries are linear scans over a chromosome's sorted arrays. With ~2,500 genes
per chromosome and a handful of queries per lint run that is microseconds, and
it avoids an interval-tree bug for no measurable gain. Long genes overlapping
a query from far upstream are the usual reason hand-rolled interval indexes
are subtly wrong; a scan cannot miss them.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .tables import sha256_of
from .tracks import PRIMARY

# Known GRCh38 gene positions, used to confirm the build. A GRCh37 index puts
# TP53 at about 7.57 Mb rather than 7.67 Mb, so a tight window separates them.
BUILD_ANCHORS = {
    "TP53": ("chr17", 7_660_000, 7_695_000),
    "HBB": ("chr11", 5_220_000, 5_235_000),
    "BRCA1": ("chr17", 43_040_000, 43_130_000),
}

PLAUSIBLE_GENE_COUNT = (40_000, 100_000)


@dataclass(frozen=True)
class Gene:
    name: str
    chrom: str
    start: int
    end: int
    strand: str
    biotype: str

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    @property
    def protein_coding(self) -> bool:
        return self.biotype == "protein_coding"


@dataclass(frozen=True)
class CdsPosition:
    """Where a cut falls within a transcript's coding sequence."""

    gene: str
    transcript: str
    mane: bool
    strand: str
    cds_length: int
    n_exons: int
    in_cds: bool
    cds_offset: Optional[int] = None      # coding bases 5' of the cut
    exon_index: Optional[int] = None      # 1-based, in translation order
    exon_length: Optional[int] = None

    @property
    def fraction(self) -> Optional[float]:
        if self.cds_offset is None or not self.cds_length:
            return None
        return self.cds_offset / self.cds_length

    @property
    def exon_is_frame_preserving(self) -> Optional[bool]:
        """Could skipping this exon restore the frame?

        An exon whose length is a multiple of three can be skipped without
        shifting the frame downstream, which is a documented way for a
        knockout to produce a shortened but functional protein.
        """
        if self.exon_length is None:
            return None
        return self.exon_length % 3 == 0


@dataclass
class GeneIndex:
    build: str = ""
    release: str = ""
    chroms: dict[str, dict] = field(default_factory=dict)
    cds: dict[str, dict] = field(default_factory=dict)
    biotypes: list[str] = field(default_factory=list)
    gene_count: int = 0
    path: Optional[Path] = None
    sha256: Optional[str] = None
    ok: bool = False
    problem: Optional[str] = None
    provenance: dict = field(default_factory=dict)

    # -- queries. None means "cannot say", never "no". ------------------

    def _rows(self, chrom: str) -> Optional[dict]:
        return self.chroms.get(chrom)

    def _gene_at(self, chrom: str, rows: dict, i: int) -> Gene:
        return Gene(
            name=rows["name"][i], chrom=chrom,
            start=rows["start"][i], end=rows["end"][i],
            strand=rows["strand"][i],
            biotype=self.biotypes[rows["type"][i]],
        )

    def overlapping(self, chrom: str, start: int,
                    end: int) -> Optional[list[Gene]]:
        """Genes whose span intersects [start, end], inclusive."""
        rows = self._rows(chrom)
        if rows is None:
            return None
        lo, hi = (start, end) if start <= end else (end, start)
        out = []
        for i, gstart in enumerate(rows["start"]):
            if gstart > hi:
                break                      # arrays are sorted by start
            if rows["end"][i] >= lo:
                out.append(self._gene_at(chrom, rows, i))
        return out

    def contained(self, chrom: str, start: int,
                  end: int) -> Optional[list[Gene]]:
        """Genes lying entirely inside [start, end] — lost by a deletion."""
        found = self.overlapping(chrom, start, end)
        if found is None:
            return None
        lo, hi = (start, end) if start <= end else (end, start)
        return [g for g in found if g.start >= lo and g.end <= hi]

    def at(self, chrom: str, pos: int) -> Optional[list[Gene]]:
        return self.overlapping(chrom, pos, pos)

    def coding_extent(self, name: str) -> Optional[tuple[int, int]]:
        """Span of a gene's canonical coding sequence, or None."""
        model = self.cds.get(name)
        if not model or not model.get("cds"):
            return None
        flat = [c for interval in model["cds"] for c in interval]
        return min(flat), max(flat)

    def functional_extent(self, gene: Gene) -> tuple[int, int]:
        """The span that matters for "would this gene be lost".

        A GENCODE gene record spans the union of all its transcripts, so a
        long read-through transcript inflates it enormously: HBG2's record
        covers 252 kb while its coding sequence is about 1.6 kb. Judging loss
        by the record would report HBG2 as merely truncated by a cut 15 kb
        past its stop codon, when in fact the whole protein is gone.

        So for a coding gene we use its coding extent, and fall back to the
        record only for genes that have no coding model.
        """
        extent = self.coding_extent(gene.name)
        return extent if extent else (gene.start, gene.end)

    def partition(self, chrom: str, start: int,
                  end: int) -> Optional[dict[str, list[Gene]]]:
        """Split genes around an interval into lost outright vs truncated.

        `lost` are genes whose functional extent lies entirely inside the
        interval — a deletion removes them. `truncated` straddle a
        breakpoint. Genes whose record overlaps but whose coding sequence
        lies wholly outside are excluded: the deletion would not touch the
        protein.
        """
        overlapping = self.overlapping(chrom, start, end)
        if overlapping is None:
            return None
        lo, hi = (start, end) if start <= end else (end, start)
        lost: list[Gene] = []
        truncated: list[Gene] = []
        for g in overlapping:
            s, e = self.functional_extent(g)
            if e < lo or s > hi:
                continue
            (lost if s >= lo and e <= hi else truncated).append(g)
        return {"lost": lost, "truncated": truncated}

    def gene(self, name: str) -> Optional[Gene]:
        for chrom, rows in self.chroms.items():
            try:
                i = rows["name"].index(name)
            except ValueError:
                continue
            return self._gene_at(chrom, rows, i)
        return None

    # -- CDS geometry ---------------------------------------------------

    def cds_position(self, gene_name: str, pos: int) -> Optional[CdsPosition]:
        """Locate `pos` within the gene's canonical coding sequence.

        Returns None when the gene has no coding model in the index, which is
        the case for every non-coding gene and for coding genes whose
        canonical transcript was not captured.
        """
        model = self.cds.get(gene_name)
        if not model:
            return None

        intervals = [tuple(iv) for iv in model["cds"]]
        strand = model["strand"]
        total = sum(e - s + 1 for s, e in intervals)
        # Translation order: 5'->3' along the transcript.
        ordered = sorted(intervals, reverse=(strand == "-"))

        offset = 0
        for n, (s, e) in enumerate(ordered, start=1):
            span = e - s + 1
            if s <= pos <= e:
                inner = (pos - s) if strand == "+" else (e - pos)
                return CdsPosition(
                    gene=gene_name, transcript=model["tx"],
                    mane=bool(model.get("mane")), strand=strand,
                    cds_length=total, n_exons=len(ordered), in_cds=True,
                    cds_offset=offset + inner, exon_index=n, exon_length=span,
                )
            offset += span

        return CdsPosition(
            gene=gene_name, transcript=model["tx"],
            mane=bool(model.get("mane")), strand=strand,
            cds_length=total, n_exons=len(ordered), in_cds=False,
        )


# --------------------------------------------------------------------------
# GTF parsing
# --------------------------------------------------------------------------

def parse_attributes(blob: str) -> dict[str, str]:
    """Parse a GTF attribute column. Repeated `tag` keys are joined."""
    out: dict[str, str] = {}
    for field_str in blob.strip().split(";"):
        field_str = field_str.strip()
        if not field_str:
            continue
        key, _, value = field_str.partition(" ")
        value = value.strip().strip('"')
        if key == "tag":
            out["tag"] = f"{out.get('tag', '')},{value}" if "tag" in out else value
        else:
            out[key] = value
    return out


def parse_gtf(lines, want_chroms=PRIMARY) -> tuple[dict, dict, list[str], dict]:
    """Stream a GENCODE GTF into gene and CDS indexes.

    Returns (genes_by_chrom, cds_by_gene, biotype_vocab, stats).
    Coordinates are passed through unchanged: GTF is already 1-based
    inclusive.
    """
    want = set(want_chroms)
    genes: dict[str, list[tuple]] = {}
    cds: dict[str, dict] = {}
    vocab: dict[str, int] = {}
    stats = {"genes": 0, "cds_lines": 0, "models": 0, "mane_models": 0,
             "ignored_transcript_lines": 0, "skipped_contigs": 0}

    for line in lines:
        if not line or line[0] == "#":
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        chrom, _, feature, start_s, end_s, _, strand, _, attrs = parts[:9]
        if feature not in ("gene", "CDS"):
            continue
        if chrom not in want:
            stats["skipped_contigs"] += 1
            continue

        try:
            start, end = int(start_s), int(end_s)
        except ValueError:
            continue
        a = parse_attributes(attrs)
        name = a.get("gene_name") or a.get("gene_id")
        if not name:
            continue

        if feature == "gene":
            biotype = a.get("gene_type", "unknown")
            if biotype not in vocab:
                vocab[biotype] = len(vocab)
            genes.setdefault(chrom, []).append(
                (start, end, name, strand, vocab[biotype]))
            stats["genes"] += 1
            continue

        # CDS: keep one canonical transcript per gene, preferring MANE Select
        tags = a.get("tag", "")
        mane = "MANE_Select" in tags
        canonical = "Ensembl_canonical" in tags
        if not (mane or canonical):
            continue
        stats["cds_lines"] += 1

        tx = a.get("transcript_id", "")
        existing = cds.get(name)
        if existing is None:
            cds[name] = {"tx": tx, "chrom": chrom, "strand": strand,
                         "cds": [[start, end]], "mane": mane}
        elif existing["tx"] == tx:
            existing["cds"].append([start, end])
        elif mane and not existing["mane"]:
            # a MANE transcript supersedes a merely canonical one
            cds[name] = {"tx": tx, "chrom": chrom, "strand": strand,
                         "cds": [[start, end]], "mane": True}
        else:
            # a CDS line from a transcript we are not keeping for this gene
            stats["ignored_transcript_lines"] += 1

    by_chrom: dict[str, dict] = {}
    for chrom, rows in genes.items():
        rows.sort(key=lambda r: (r[0], r[1]))
        by_chrom[chrom] = {
            "start": [r[0] for r in rows],
            "end": [r[1] for r in rows],
            "name": [r[2] for r in rows],
            "strand": "".join(r[3] for r in rows),
            "type": [r[4] for r in rows],
        }
    for model in cds.values():
        model["cds"].sort()

    # Counted at the end: incrementing as we go double-counts every gene
    # whose MANE transcript superseded a canonical one.
    stats["models"] = len(cds)
    stats["mane_models"] = sum(1 for m in cds.values() if m["mane"])

    vocab_list = [b for b, _ in sorted(vocab.items(), key=lambda kv: kv[1])]
    return by_chrom, cds, vocab_list, stats


def detect_build(index: "GeneIndex") -> Optional[str]:
    """Confirm GRCh38 from known gene positions, or return None."""
    hits = 0
    for name, (chrom, lo, hi) in BUILD_ANCHORS.items():
        g = index.gene(name)
        if g is None:
            continue
        if g.chrom == chrom and lo <= g.start <= hi:
            hits += 1
        else:
            return None
    return "GRCh38" if hits >= 2 else None


# --------------------------------------------------------------------------
# loading and verification
# --------------------------------------------------------------------------

def load(path: Path, expect_build: str = "GRCh38",
         expect_sha256: Optional[str] = None) -> GeneIndex:
    index = GeneIndex(path=path)

    if not path.exists():
        index.problem = "file not found"
        return index
    try:
        blob = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        index.problem = f"unreadable: {exc}"
        return index

    index.sha256 = sha256_of(path)
    index.provenance = blob.get("provenance") or {}
    if expect_sha256 and index.sha256 != expect_sha256:
        index.problem = (f"checksum mismatch: manifest expects "
                         f"{expect_sha256[:12]}..., file is {index.sha256[:12]}...")
        return index

    index.chroms = blob.get("genes") or {}
    index.cds = blob.get("cds") or {}
    index.biotypes = blob.get("biotypes") or []
    index.release = blob.get("release", "")

    if not index.chroms:
        index.problem = "missing or empty 'genes' section"
        return index

    missing = [c for c in PRIMARY if c not in index.chroms]
    if missing:
        index.problem = (f"{len(missing)} primary chromosome(s) absent "
                         f"({', '.join(missing[:4])}); an incomplete index "
                         "would report 'no genes in the interval' for them, "
                         "which is indistinguishable from a real answer")
        return index

    total = 0
    for chrom in PRIMARY:
        rows = index.chroms[chrom]
        try:
            n = len(rows["start"])
            lengths = {n, len(rows["end"]), len(rows["name"]),
                       len(rows["strand"]), len(rows["type"])}
        except (KeyError, TypeError):
            index.problem = f"{chrom}: malformed gene arrays"
            return index
        if len(lengths) != 1:
            index.problem = (f"{chrom}: gene arrays have mismatched lengths "
                             f"{sorted(lengths)}; rows would be misaligned and "
                             "every name would belong to the wrong interval")
            return index
        if rows["start"] != sorted(rows["start"]):
            index.problem = (f"{chrom}: genes are not sorted by start; the "
                             "interval queries assume they are")
            return index
        for i in range(n):
            if rows["end"][i] < rows["start"][i]:
                index.problem = (f"{chrom}: gene {rows['name'][i]} ends before "
                                 "it starts")
                return index
        if rows["type"] and max(rows["type"]) >= len(index.biotypes):
            index.problem = f"{chrom}: biotype index out of range of the vocabulary"
            return index
        total += n

    index.gene_count = total
    lo, hi = PLAUSIBLE_GENE_COUNT
    if not lo <= total <= hi:
        index.problem = (f"{total:,} genes is outside the plausible range "
                         f"{lo:,}-{hi:,} for a human annotation")
        return index

    actual = detect_build(index)
    if actual is None:
        index.problem = ("gene positions match no known assembly; refusing to "
                         "guess which build these coordinates are in")
        return index
    if actual != expect_build:
        index.problem = (f"this index is {actual}, but {expect_build} was "
                         "expected")
        return index

    index.build = actual
    index.ok = True
    return index
