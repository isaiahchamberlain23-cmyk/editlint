"""Tests for the centromere track and the checks it unlocks.

The coordinate conversion is the thing most worth protecting. UCSC cytoBand is
0-based half-open; `model.Site` is 1-based inclusive. An off-by-one in the
centromere boundary would be invisible in every report — each answer would
still look entirely plausible — so the boundary behaviour is pinned exactly,
on both edges.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from editlint import engine, tracks
from editlint.model import Tier
from editlint.resources import Registry

ROOT = Path(__file__).resolve().parents[1]
CENTRO = json.loads(
    (ROOT / "examples" / "centromere_set.json").read_text(encoding="utf-8"))
DEMO = json.loads(
    (ROOT / "examples" / "demo_set.json").read_text(encoding="utf-8"))

installed = Registry.load()
track = installed.centromere()
needs_track = pytest.mark.skipif(
    track is None,
    reason="centromere track not fetched; run scripts/fetch_tables.py "
           "--accept-licenses --only centromere",
)

# UCSC hg38 cytoBand, 0-based half-open, as published.
SAMPLE = [
    "chr1\t0\t2300000\tp36.33\tgneg",
    "chr1\t121700000\t123400000\tp11.1\tacen",
    "chr1\t123400000\t125100000\tq11\tacen",
    "chr1\t243500000\t248956422\tq44\tgneg",
    "chr2\t0\t4400000\tp25.3\tgneg",
    "chr2\t91800000\t93900000\tp11.1\tacen",
    "chr2\t93900000\t96000000\tq11.1\tacen",
    "chr2\t238300000\t242193529\tq37.3\tgneg",
    "chrX\t0\t4300000\tp22.33\tgneg",
    "chrX\t58100000\t61000000\tp11.1\tacen",
    "chrX\t61000000\t63800000\tq11.1\tacen",
    "chrX\t151100000\t156040895\tq28\tgneg",
    "chr1_KI270706v1_random\t0\t175055\tna\tgneg",
]


# --------------------------------------------------------------------------
# parsing and coordinate conversion
# --------------------------------------------------------------------------

def test_cytoband_parsing_converts_to_one_based_inclusive():
    out = tracks.parse_cytoband(SAMPLE)
    # raw acen span is [121700000, 125100000) in 0-based half-open
    assert out["chr1"]["cen_start"] == 121700001
    assert out["chr1"]["cen_end"] == 125100000
    assert out["chr1"]["length"] == 248956422


def test_non_primary_contigs_are_ignored():
    out = tracks.parse_cytoband(SAMPLE)
    assert "chr1_KI270706v1_random" not in out


def test_build_detection_distinguishes_the_assemblies():
    out = tracks.parse_cytoband(SAMPLE)
    assert tracks.detect_build(out) == "GRCh38"

    hg19 = [line.replace("248956422", "249250621")
                .replace("242193529", "243199373")
                .replace("156040895", "155270560") for line in SAMPLE]
    assert tracks.detect_build(tracks.parse_cytoband(hg19)) == "GRCh37"


def test_unknown_lengths_detect_no_build():
    scrambled = [line.replace("248956422", "999999999") for line in SAMPLE]
    assert tracks.detect_build(tracks.parse_cytoband(scrambled)) is None


# --------------------------------------------------------------------------
# verification gates
# --------------------------------------------------------------------------

def _write_track(tmp_path: Path, chroms: dict, build: str = "GRCh38") -> Path:
    path = tmp_path / "centromere.json"
    path.write_text(json.dumps({"build": build, "chromosomes": chroms}),
                    encoding="utf-8")
    return path


def _full_chroms() -> dict:
    """A structurally valid GRCh38 geometry for every primary chromosome."""
    assert track is not None
    return {c: {"length": g.length, "cen_start": g.cen_start,
                "cen_end": g.cen_end, "p_arm_end": g.p_arm_end}
            for c, g in track.chroms.items()}


def test_absent_track_is_not_available(tmp_path):
    loaded = tracks.load_centromere(tmp_path / "nope.json")
    assert not loaded.ok and "file not found" in loaded.problem


@needs_track
def test_incomplete_track_is_rejected(tmp_path):
    chroms = _full_chroms()
    del chroms["chr7"]
    loaded = tracks.load_centromere(_write_track(tmp_path, chroms))
    assert not loaded.ok
    assert "chr7" in loaded.problem
    assert "indistinguishable" in loaded.problem


@needs_track
def test_wrong_assembly_is_rejected(tmp_path):
    chroms = _full_chroms()
    chroms["chr1"]["length"] = 249250621          # hg19
    chroms["chr2"]["length"] = 243199373
    chroms["chrX"]["length"] = 155270560
    loaded = tracks.load_centromere(_write_track(tmp_path, chroms))
    assert not loaded.ok
    assert "GRCh37" in loaded.problem


@needs_track
def test_centromere_outside_the_chromosome_is_rejected(tmp_path):
    chroms = _full_chroms()
    chroms["chr5"]["cen_end"] = chroms["chr5"]["length"] + 1000
    loaded = tracks.load_centromere(_write_track(tmp_path, chroms))
    assert not loaded.ok and "implausible" in loaded.problem


@needs_track
def test_p_arm_boundary_outside_the_centromere_is_rejected(tmp_path):
    chroms = _full_chroms()
    chroms["chr9"]["p_arm_end"] = 1
    loaded = tracks.load_centromere(_write_track(tmp_path, chroms))
    assert not loaded.ok and "p/q boundary" in loaded.problem


@needs_track
def test_checksum_mismatch_is_rejected():
    loaded = tracks.load_centromere(Path(track.path), "GRCh38", "0" * 64)
    assert not loaded.ok and "checksum" in loaded.problem


@needs_track
def test_a_failed_track_gates_its_checks(tmp_path):
    manifest = tmp_path / "resources.json"
    manifest.write_text(json.dumps({"resources": {
        "db:centromere@GRCh38": {"installed": True,
                                 "path": str(tmp_path / "missing.json")}}}),
                        encoding="utf-8")
    reg = Registry.load(manifest)
    assert reg.centromere() is None
    assert not reg.have("db:centromere@GRCh38")
    assert "db:centromere@GRCh38" in reg.verification_problems


# --------------------------------------------------------------------------
# queries
# --------------------------------------------------------------------------

@needs_track
def test_all_primary_chromosomes_are_present():
    assert len(track.chroms) == 24
    for chrom in tracks.PRIMARY:
        assert track.geometry(chrom) is not None


@needs_track
def test_chromosome_lengths_match_grch38():
    assert track.length("chr1") == 248956422
    assert track.length("chr2") == 242193529
    assert track.length("chrX") == 156040895
    assert track.length("chrY") == 57227415


@needs_track
def test_arm_boundaries_are_exact_on_both_edges():
    g = track.geometry("chr17")
    assert track.arm("chr17", g.cen_start - 1) == "p"
    assert track.arm("chr17", g.cen_start) == "centromere"
    assert track.arm("chr17", g.cen_end) == "centromere"
    assert track.arm("chr17", g.cen_end + 1) == "q"


@needs_track
def test_spanning_is_detected_at_the_boundary():
    g = track.geometry("chr17")
    assert track.spans_centromere("chr17", g.cen_start - 1, g.cen_end + 1)
    assert track.spans_centromere("chr17", 1, g.cen_start)
    assert not track.spans_centromere("chr17", 1, g.cen_start - 1)
    assert not track.spans_centromere("chr17", g.cen_end + 1, g.length)


@needs_track
def test_spanning_is_order_independent():
    g = track.geometry("chr17")
    lo, hi = g.cen_start - 5000, g.cen_end + 5000
    assert (track.spans_centromere("chr17", lo, hi)
            == track.spans_centromere("chr17", hi, lo))


@needs_track
def test_queries_say_cannot_tell_for_an_unknown_chromosome():
    """None means 'no information', which must not read as 'no'."""
    assert track.arm("chrZ", 100) is None
    assert track.spans_centromere("chrZ", 1, 10**8) is None
    assert track.out_of_bounds("chrZ", 10**9) is None
    assert track.in_acrocentric_p_arm("chrZ", 100) is None


@needs_track
def test_acrocentric_p_arms_are_identified():
    for chrom in ("chr13", "chr14", "chr15", "chr21", "chr22"):
        g = track.geometry(chrom)
        assert g.acrocentric
        assert track.in_acrocentric_p_arm(chrom, g.cen_start - 1)
        assert not track.in_acrocentric_p_arm(chrom, g.cen_end + 1)
    for chrom in ("chr1", "chr7", "chrX"):
        g = track.geometry(chrom)
        assert not g.acrocentric
        assert not track.in_acrocentric_p_arm(chrom, g.cen_start - 1)


@needs_track
def test_out_of_bounds_detection():
    assert track.out_of_bounds("chr21", 50_000_000)      # chr21 is ~46.7 Mb
    assert not track.out_of_bounds("chr21", 46_709_983)
    assert track.out_of_bounds("chr21", 46_709_984)
    assert track.out_of_bounds("chr21", 0)


# --------------------------------------------------------------------------
# the checks
# --------------------------------------------------------------------------

@needs_track
def test_prx002_fires_on_a_centromere_straddling_pair():
    report, _ = engine.lint(engine.parse_edit_set(CENTRO), Registry.load())
    found = [f for f in report.findings if f.check == "PRX002"]
    assert len(found) == 1
    assert found[0].tier is Tier.HIGH
    assert set(found[0].subjects) == {"c1", "c2"}
    assert found[0].detail["chrom"] == "chr17"
    assert found[0].detail["arms"] == ["p", "q"]


@needs_track
def test_centromere_spanning_escalates_prx001_past_its_distance_band():
    """10 Mb apart would be MED on distance alone under cell-line-ko."""
    report, _ = engine.lint(engine.parse_edit_set(CENTRO), Registry.load())
    prx001 = next(f for f in report.findings if f.check == "PRX001")
    assert prx001.detail["distance_bp"] == 10_000_000
    assert prx001.tier is Tier.HIGH
    assert any("spans the chr17 centromere" in fact for fact in prx001.facts)


@needs_track
def test_base_editors_do_not_trigger_the_centromere_pair_check():
    edited = json.loads(json.dumps(CENTRO))
    for g in edited["guides"]:
        g["editor"] = "ABE8e"
    report, _ = engine.lint(engine.parse_edit_set(edited), Registry.load())
    assert not [f for f in report.findings if f.check == "PRX002"]


@needs_track
def test_staging_separates_the_straddling_pair():
    es = engine.parse_edit_set(CENTRO)
    _, conflicts = engine.lint(es, Registry.load())
    plan = engine.stage(es, conflicts)
    assert plan.stage_of("c1") != plan.stage_of("c2")


@needs_track
def test_chr002_flags_a_centromeric_target():
    report, _ = engine.lint(engine.parse_edit_set(CENTRO), Registry.load())
    found = [f for f in report.findings
             if f.check == "CHR002" and "c3" in f.subjects]
    assert found and found[0].tier is Tier.HIGH
    assert "centromere" in found[0].headline


@needs_track
def test_chr002_flags_an_acrocentric_p_arm_target():
    report, _ = engine.lint(engine.parse_edit_set(CENTRO), Registry.load())
    found = [f for f in report.findings
             if f.check == "CHR002" and "c4" in f.subjects]
    assert found and found[0].tier is Tier.MED


@needs_track
def test_chr001_catches_a_coordinate_past_the_chromosome_end():
    edited = json.loads(json.dumps(CENTRO))
    edited["guides"][2]["site"] = "chr21:46000000:+"    # cut lands past the end
    edited["guides"][2]["cut_site"] = "chr21:50000000"
    report, _ = engine.lint(engine.parse_edit_set(edited), Registry.load())
    found = [f for f in report.findings if f.check == "CHR001"]
    assert found and found[0].tier is Tier.HIGH
    assert "past the end" in found[0].headline


@needs_track
def test_a_non_primary_contig_is_noted_but_not_an_error():
    edited = json.loads(json.dumps(CENTRO))
    edited["guides"][3]["site"] = "chr1_KI270706v1_random:1000:+"
    report, _ = engine.lint(engine.parse_edit_set(edited), Registry.load())
    found = [f for f in report.findings
             if f.check == "CHR001" and "c4" in f.subjects]
    assert found and found[0].tier is Tier.LOW


@needs_track
def test_the_demo_set_is_clear_of_centromere_findings():
    """g1 and g2 sit at ~5 Mb on chr11, whose centromere is at ~51-56 Mb."""
    report, _ = engine.lint(engine.parse_edit_set(DEMO), Registry.load())
    assert not [f for f in report.findings if f.check in ("PRX002", "CHR002")]
    prx001 = next(f for f in report.findings if f.check == "PRX001")
    assert any("does not span" in fact for fact in prx001.facts)


def test_pair_checks_report_na_once_per_set_not_once_per_pair(tmp_path):
    """With the track absent, a six-pair set must not emit six n/a lines."""
    manifest = tmp_path / "resources.json"
    manifest.write_text(json.dumps({"resources": {}}), encoding="utf-8")
    reg = Registry.load(manifest)
    report, _ = engine.lint(engine.parse_edit_set(CENTRO), reg)
    na = [f for f in report.unavailable if f.check == "PRX002"]
    assert len(na) == 1
    assert "pair" in na[0].headline
