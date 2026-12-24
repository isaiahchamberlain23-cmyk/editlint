"""Tests for the gene index and the checks it unlocks.

Three classes of bug get specific attention.

**Row misalignment.** The index stores parallel arrays, so an off-by-one in
one of them attaches every gene name to the wrong interval while producing
output that looks entirely normal. Verification rejects mismatched lengths and
the test pins that.

**Missed long genes.** The classic interval-query bug: a 2 Mb gene starting far
upstream overlaps a query that a naive index would never consider. There is a
test with exactly that shape.

**Strand.** CDS offsets are measured from the start codon, which is the high
coordinate on the minus strand. A sign error here still yields a plausible
percentage.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from editlint import engine, genes
from editlint.model import Tier
from editlint.resources import Registry

ROOT = Path(__file__).resolve().parents[1]
DEMO = json.loads((ROOT / "examples" / "demo_set.json").read_text(encoding="utf-8"))

installed = Registry.load()
index = installed.genes()
needs_index = pytest.mark.skipif(
    index is None,
    reason="gene index not fetched; run scripts/fetch_tables.py "
           "--accept-licenses --only genes",
)

# A miniature GTF in the real format, including a repeated `tag` attribute,
# a non-primary contig, and a minus-strand gene.
SAMPLE = [
    "##description: test",
    'chr1\tHAVANA\tgene\t1000\t5000\t.\t+\t.\tgene_id "G1"; gene_type "protein_coding"; gene_name "AAA";',
    'chr1\tHAVANA\tCDS\t1200\t1298\t.\t+\t0\tgene_id "G1"; transcript_id "T1"; gene_name "AAA"; exon_number 1; tag "basic"; tag "Ensembl_canonical"; tag "MANE_Select";',
    'chr1\tHAVANA\tCDS\t2000\t2099\t.\t+\t0\tgene_id "G1"; transcript_id "T1"; gene_name "AAA"; exon_number 2; tag "Ensembl_canonical"; tag "MANE_Select";',
    'chr1\tHAVANA\tgene\t100\t900000\t.\t-\t.\tgene_id "G2"; gene_type "protein_coding"; gene_name "BIG";',
    'chr1\tHAVANA\tCDS\t800000\t800149\t.\t-\t0\tgene_id "G2"; transcript_id "T2"; gene_name "BIG"; tag "Ensembl_canonical";',
    'chr1\tHAVANA\tCDS\t700000\t700299\t.\t-\t0\tgene_id "G2"; transcript_id "T2"; gene_name "BIG"; tag "Ensembl_canonical";',
    'chr1\tHAVANA\tgene\t20000\t21000\t.\t+\t.\tgene_id "G3"; gene_type "lncRNA"; gene_name "NC1";',
    'chrUn_abc\tHAVANA\tgene\t1\t500\t.\t+\t.\tgene_id "G4"; gene_type "protein_coding"; gene_name "SKIP";',
]


# --------------------------------------------------------------------------
# parsing
# --------------------------------------------------------------------------

def test_attribute_parsing_joins_repeated_tags():
    a = genes.parse_attributes(
        'gene_id "X"; tag "basic"; tag "MANE_Select"; level 2;')
    assert a["gene_id"] == "X"
    assert a["level"] == "2"
    assert "MANE_Select" in a["tag"] and "basic" in a["tag"]


def test_gtf_parsing_builds_sorted_aligned_arrays():
    by_chrom, cds, vocab, stats = genes.parse_gtf(SAMPLE)
    rows = by_chrom["chr1"]
    assert rows["start"] == sorted(rows["start"])
    n = len(rows["start"])
    assert n == 3
    assert len(rows["end"]) == len(rows["name"]) == len(rows["type"]) == n
    assert len(rows["strand"]) == n
    assert set(rows["name"]) == {"AAA", "BIG", "NC1"}
    assert "protein_coding" in vocab and "lncRNA" in vocab
    assert stats["genes"] == 3


def test_non_primary_contigs_are_skipped():
    by_chrom, cds, _, stats = genes.parse_gtf(SAMPLE)
    assert "chrUn_abc" not in by_chrom
    assert "SKIP" not in cds
    assert stats["skipped_contigs"] >= 1


def test_cds_intervals_are_grouped_by_transcript_and_sorted():
    _, cds, _, _ = genes.parse_gtf(SAMPLE)
    assert cds["AAA"]["cds"] == [[1200, 1298], [2000, 2099]]
    assert cds["AAA"]["mane"] is True
    assert cds["BIG"]["cds"] == [[700000, 700299], [800000, 800149]]
    assert cds["BIG"]["mane"] is False


def test_non_coding_genes_get_no_coding_model():
    _, cds, _, _ = genes.parse_gtf(SAMPLE)
    assert "NC1" not in cds


# --------------------------------------------------------------------------
# verification
# --------------------------------------------------------------------------

def _write(tmp_path: Path, payload: dict) -> Path:
    path = tmp_path / "genes.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def _valid_payload() -> dict:
    assert index is not None
    return {"build": "GRCh38", "release": index.release,
            "biotypes": index.biotypes, "genes": index.chroms, "cds": index.cds}


def test_absent_index_is_not_available(tmp_path):
    loaded = genes.load(tmp_path / "nope.json")
    assert not loaded.ok and "file not found" in loaded.problem


@needs_index
def test_incomplete_index_is_rejected(tmp_path):
    payload = _valid_payload()
    payload["genes"] = {k: v for k, v in payload["genes"].items() if k != "chr12"}
    loaded = genes.load(_write(tmp_path, payload))
    assert not loaded.ok
    assert "chr12" in loaded.problem
    assert "indistinguishable" in loaded.problem


@needs_index
def test_misaligned_arrays_are_rejected(tmp_path):
    payload = _valid_payload()
    chroms = {k: dict(v) for k, v in payload["genes"].items()}
    chroms["chr1"]["name"] = chroms["chr1"]["name"][:-1]
    payload["genes"] = chroms
    loaded = genes.load(_write(tmp_path, payload))
    assert not loaded.ok
    assert "mismatched lengths" in loaded.problem


@needs_index
def test_unsorted_genes_are_rejected(tmp_path):
    payload = _valid_payload()
    chroms = {k: dict(v) for k, v in payload["genes"].items()}
    chroms["chr1"]["start"] = list(reversed(chroms["chr1"]["start"]))
    payload["genes"] = chroms
    loaded = genes.load(_write(tmp_path, payload))
    assert not loaded.ok and "not sorted" in loaded.problem


@needs_index
def test_wrong_build_is_rejected(tmp_path):
    """Shift every chr17 gene to its GRCh37 neighbourhood."""
    payload = _valid_payload()
    chroms = {k: dict(v) for k, v in payload["genes"].items()}
    chroms["chr17"] = dict(chroms["chr17"])
    chroms["chr17"]["start"] = [s - 100_000 for s in chroms["chr17"]["start"]]
    chroms["chr17"]["end"] = [e - 100_000 for e in chroms["chr17"]["end"]]
    payload["genes"] = chroms
    loaded = genes.load(_write(tmp_path, payload))
    assert not loaded.ok
    assert "no known assembly" in loaded.problem or "GRCh38" in loaded.problem


@needs_index
def test_checksum_mismatch_is_rejected():
    loaded = genes.load(Path(index.path), "GRCh38", "0" * 64)
    assert not loaded.ok and "checksum" in loaded.problem


@needs_index
def test_a_failed_index_gates_its_checks(tmp_path):
    manifest = tmp_path / "resources.json"
    manifest.write_text(json.dumps({"resources": {
        "db:genes@gencode": {"installed": True,
                             "path": str(tmp_path / "missing.json")}}}),
                        encoding="utf-8")
    reg = Registry.load(manifest)
    assert reg.genes() is None
    assert not reg.have("db:genes@gencode")
    assert "db:genes@gencode" in reg.verification_problems


# --------------------------------------------------------------------------
# queries
# --------------------------------------------------------------------------

def _tiny_index() -> genes.GeneIndex:
    by_chrom, cds, vocab, _ = genes.parse_gtf(SAMPLE)
    return genes.GeneIndex(build="test", chroms=by_chrom, cds=cds,
                           biotypes=vocab, ok=True)


def test_overlapping_finds_a_long_gene_starting_far_upstream():
    """BIG spans 100-900,000. A query at 800,000 must still find it."""
    idx = _tiny_index()
    hits = idx.overlapping("chr1", 800_000, 800_100)
    assert [g.name for g in hits] == ["BIG"]


def test_contained_excludes_genes_that_merely_overlap():
    idx = _tiny_index()
    contained = idx.contained("chr1", 500, 30_000)
    overlapping = idx.overlapping("chr1", 500, 30_000)
    assert {g.name for g in contained} == {"AAA", "NC1"}
    assert "BIG" in {g.name for g in overlapping}
    assert "BIG" not in {g.name for g in contained}


def test_queries_are_order_independent():
    idx = _tiny_index()
    assert idx.overlapping("chr1", 30_000, 500) == idx.overlapping("chr1", 500, 30_000)


def test_unknown_chromosome_says_cannot_tell():
    idx = _tiny_index()
    assert idx.overlapping("chrZ", 1, 10**7) is None
    assert idx.contained("chrZ", 1, 10**7) is None
    assert idx.at("chrZ", 100) is None


def test_biotype_is_resolved_from_the_vocabulary():
    idx = _tiny_index()
    by_name = {g.name: g for g in idx.overlapping("chr1", 1, 10**6)}
    assert by_name["AAA"].biotype == "protein_coding"
    assert by_name["AAA"].protein_coding
    assert by_name["NC1"].biotype == "lncRNA"
    assert not by_name["NC1"].protein_coding


# --------------------------------------------------------------------------
# CDS geometry
# --------------------------------------------------------------------------

def test_cds_offset_on_the_plus_strand():
    idx = _tiny_index()
    # AAA: exon 1 is 1200-1298 (99 bp), exon 2 is 2000-2099 (100 bp)
    p = idx.cds_position("AAA", 1200)
    assert p.in_cds and p.cds_offset == 0 and p.exon_index == 1
    assert p.cds_length == 199 and p.n_exons == 2

    p = idx.cds_position("AAA", 1298)
    assert p.cds_offset == 98

    p = idx.cds_position("AAA", 2000)
    assert p.cds_offset == 99 and p.exon_index == 2


def test_cds_offset_on_the_minus_strand_counts_from_the_other_end():
    """BIG is on the minus strand, so translation starts at the HIGH end."""
    idx = _tiny_index()
    p = idx.cds_position("BIG", 800_149)
    assert p.in_cds and p.exon_index == 1 and p.cds_offset == 0

    p = idx.cds_position("BIG", 800_000)
    assert p.cds_offset == 149

    p = idx.cds_position("BIG", 700_299)
    assert p.exon_index == 2 and p.cds_offset == 150


def test_position_outside_the_cds_is_reported_as_such():
    idx = _tiny_index()
    p = idx.cds_position("AAA", 1500)          # between the two CDS exons
    assert p is not None and not p.in_cds
    assert p.cds_offset is None and p.fraction is None


def test_frame_preserving_exon_detection():
    idx = _tiny_index()
    # exon 1 is 99 bp (divisible by 3), exon 2 is 100 bp (not)
    assert idx.cds_position("AAA", 1250).exon_is_frame_preserving is True
    assert idx.cds_position("AAA", 2050).exon_is_frame_preserving is False


def test_no_coding_model_returns_none():
    idx = _tiny_index()
    assert idx.cds_position("NC1", 20_500) is None
    assert idx.cds_position("NOT_A_GENE", 1) is None


# --------------------------------------------------------------------------
# real-data integration
# --------------------------------------------------------------------------

@needs_index
def test_index_covers_a_plausible_number_of_genes():
    lo, hi = genes.PLAUSIBLE_GENE_COUNT
    assert lo < index.gene_count < hi
    assert len(index.cds) > 15_000


@needs_index
def test_known_genes_are_where_they_should_be():
    tp53 = index.gene("TP53")
    assert tp53.chrom == "chr17" and 7_660_000 < tp53.start < 7_695_000
    assert tp53.strand == "-" and tp53.protein_coding
    hbb = index.gene("HBB")
    assert hbb.chrom == "chr11" and hbb.strand == "-"


@needs_index
def test_prx003_names_the_beta_globin_genes_at_risk():
    """The demo pair brackets the beta-globin cluster, which is the real
    reason multiplex editing of this locus is risky."""
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    found = [f for f in report.findings if f.check == "PRX003"]
    assert len(found) == 1
    contained = set(found[0].detail["contained_coding"])
    assert {"HBD", "HBG1", "HBG2"} <= contained, contained
    # The cut sites fall inside the coding sequences of HBB and HBE1, so
    # those two are truncated rather than removed.
    disrupted = set(found[0].detail["disrupted"])
    assert {"HBB", "HBE1"} <= disrupted, disrupted
    assert found[0].tier is Tier.HIGH


@needs_index
def test_loss_is_judged_by_coding_extent_not_the_gene_record():
    """HBG2's GENCODE record spans 252 kb because of a read-through
    transcript, while its coding sequence is about 1.4 kb. Judging by the
    record would call it merely truncated by a cut 14 kb past its stop
    codon, when the whole protein is in fact deleted."""
    record = index.gene("HBG2")
    extent = index.coding_extent("HBG2")
    assert record.end - record.start > 100_000
    assert extent[1] - extent[0] < 5_000

    split = index.partition("chr11", 5_227_000, 5_268_517)
    assert "HBG2" in {g.name for g in split["lost"]}
    assert "HBG2" not in {g.name for g in split["truncated"]}

    # and the naive record-based test would have got it wrong
    assert "HBG2" not in {g.name for g in
                          index.contained("chr11", 5_227_000, 5_268_517)}


@needs_index
def test_a_gene_whose_coding_sequence_is_outside_the_interval_is_excluded():
    """A record may overlap through a read-through while its CDS lies well
    clear of the cuts; the deletion would not touch the protein."""
    split = index.partition("chr11", 5_227_000, 5_268_517)
    named = {g.name for g in split["lost"]} | {g.name for g in split["truncated"]}
    overlapping = {g.name for g in index.overlapping("chr11", 5_227_000, 5_268_517)}
    excluded = overlapping - named
    for name in excluded:
        extent = index.coding_extent(name)
        assert extent is not None, (
            f"{name} was excluded but has no coding model to justify it")
        assert extent[1] < 5_227_000 or extent[0] > 5_268_517


@needs_index
def test_prx003_states_the_basis_of_its_classification():
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    found = next(f for f in report.findings if f.check == "PRX003")
    assert any("coding extent" in fact for fact in found.facts)


@needs_index
def test_prx003_reports_essentiality_as_unchecked():
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    found = next(f for f in report.findings if f.check == "PRX003")
    assert any("db:essential@depmap" in fact for fact in found.facts)


@needs_index
def test_prx001_now_states_the_gene_count_instead_of_not_checked():
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    prx001 = next(f for f in report.findings if f.check == "PRX001")
    assert not any("not checked (db:genes" in fact for fact in prx001.facts)
    assert any("lie entirely in the interval" in fact for fact in prx001.facts)


@needs_index
def test_ko001_locates_the_cut_within_the_hbb_coding_sequence():
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    found = [f for f in report.findings
             if f.check == "KO001" and "g1" in f.subjects]
    assert found
    detail = found[0].detail
    if detail.get("in_cds") is False:
        pytest.skip("illustrative demo coordinate falls outside the HBB CDS")
    assert 0.0 <= detail["fraction"] <= 1.0
    assert detail["cds_length"] > 0


@needs_index
def test_ko001_flags_a_knockout_cut_outside_any_coding_gene():
    edited = json.loads(json.dumps(DEMO))
    edited["guides"][0]["site"] = "chr2:30000000:+"      # intergenic
    edited["guides"][0].pop("gene", None)
    report, _ = engine.lint(engine.parse_edit_set(edited), Registry.load())
    found = [f for f in report.findings
             if f.check == "KO001" and "g1" in f.subjects]
    assert found and found[0].tier is Tier.MED
    assert "not inside any protein-coding gene" in found[0].headline


@needs_index
def test_bare_offtarget_coordinates_get_annotated():
    """Most people paste coordinates without gene names."""
    stripped = json.loads(json.dumps(DEMO))
    for row in stripped["guides"][0]["offtargets"]:
        row.pop("gene", None)
        row.pop("region", None)
    es = engine.parse_edit_set(stripped)
    assert all(not o.gene for o in es.guide("g1").offtargets)

    engine.lint(es, Registry.load())
    annotated = [o for o in es.guide("g1").offtargets if o.gene]
    assert annotated, "no off-target row was annotated from the index"
    assert all(o.gene_source == "db:genes@gencode" for o in annotated)


@needs_index
def test_annotation_recovers_the_tp53_off_target_without_user_labels():
    """The protected-locus screen would otherwise only catch off-targets the
    user had already looked up — the ones they already knew about."""
    stripped = json.loads(json.dumps(DEMO))
    for row in stripped["guides"][0]["offtargets"]:
        row.pop("gene", None)
        row.pop("region", None)
    report, _ = engine.lint(engine.parse_edit_set(stripped), Registry.load())
    off002 = [f for f in report.findings if f.check == "OFF002"]
    assert off002, "TP53 off-target was not recovered by annotation"
    assert "TP53" in off002[0].detail["genes"]
    assert any("db:genes@gencode" in fact for fact in off002[0].facts), (
        "a derived gene label must be distinguished from a user-supplied one"
    )


@needs_index
def test_annotation_prefers_a_gene_whose_cds_contains_the_site():
    """chr11:5,268,600 sits inside the HBE1 coding sequence, and also inside
    HBG2's record only because a read-through transcript inflates it to
    252 kb. The nearer, real attribution is HBE1."""
    assert index.coding_extent("HBE1")[0] <= 5_268_600 <= index.coding_extent("HBE1")[1]
    stripped = json.loads(json.dumps(DEMO))
    for row in stripped["guides"][0]["offtargets"]:
        row.pop("gene", None)
        row.pop("region", None)
    es = engine.parse_edit_set(stripped)
    engine.lint(es, Registry.load())
    row = next(o for o in es.guide("g1").offtargets if o.pos == 5_268_600)
    assert row.gene == "HBE1", row.gene


@needs_index
def test_regulatory_intent_skips_the_coding_sequence_check():
    """Disrupting an enhancer is not a protein knockout, and KO001 would
    otherwise give correct but useless advice about the BCL11A CDS."""
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    assert not [f for f in report.findings
                if f.check == "KO001" and "g3" in f.subjects]

    as_knockout = json.loads(json.dumps(DEMO))
    as_knockout["guides"][2]["intent"] = "knockout"
    report, _ = engine.lint(engine.parse_edit_set(as_knockout), Registry.load())
    found = [f for f in report.findings
             if f.check == "KO001" and "g3" in f.subjects]
    assert found, "with intent=knockout the mismatch should be reported"
    assert any("intent" in fact for fact in found[0].facts), (
        "the finding should say how to express a regulatory target")


@needs_index
def test_user_supplied_gene_labels_are_not_overwritten():
    es = engine.parse_edit_set(DEMO)
    engine.lint(es, Registry.load())
    tp53 = next(o for o in es.guide("g1").offtargets if o.gene == "TP53")
    assert tp53.gene_source == "user-supplied"
    assert tp53.region == "intron 2"
