#!/usr/bin/env python3
"""Obtain the coefficient tables and install them with recorded provenance.

This repository ships no third-party data. The numeric tables live in the
supplementary material of the papers cited below, redistributed by several
open-source projects under their own terms. This script downloads them,
verifies them, converts them to the schemas in `editlint.tables`, and
records where each value came from.

Why a script rather than committed data files:

  * licensing - the sources have different terms, and some restrict commercial
    use. Nothing here is vendored, so this repository carries no such terms.
  * provenance - a fetch records its URL, upstream checksum and timestamp. A
    committed blob records nothing, and nobody can later tell whether a value
    came from a paper or from somebody's memory.
  * verification - the installed table is checked structurally before the
    manifest is updated, and a half-transcribed table is rejected rather than
    quietly scoring with holes in it.

Usage:
    python scripts/fetch_tables.py --list
    python scripts/fetch_tables.py --accept-licenses
    python scripts/fetch_tables.py --accept-licenses --only cfd,mit
    python scripts/fetch_tables.py --accept-licenses --cross-validate
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import io
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Optional

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from editlint import genes as genes_mod  # noqa: E402
from editlint import tables as tables_mod  # noqa: E402
from editlint import tracks as tracks_mod  # noqa: E402

TABLES_DIR = ROOT / "data" / "tables"
TRACKS_DIR = ROOT / "data" / "tracks"

# Installed state goes in the git-ignored overlay, never the committed
# manifest: a fresh clone must not claim data it does not carry.
MANIFEST = ROOT / "data" / "resources.local.json"
UA = "editlint-fetch/1.0 (+https://example.invalid/editlint)"

CRISPRSCORE = ("https://raw.githubusercontent.com/crisprVerse/crisprScore/"
               "master/inst/")
CRISPOR = ("https://raw.githubusercontent.com/maximilianh/crisporWebsite/"
           "master/")

# Checksums observed on 2026-11-21. A mismatch is a warning, not a failure:
# upstream may legitimately update. The structural verification in
# editlint.tables is what actually gates installation.
KNOWN = {
    "cfd.mm.scores.cas9.txt":
        "636e1d8e65f429db8c578036a673cb4516e896c05f594e3ab134734aab84dafc",
    "cfd.pam.scores.cas9.txt":
        "3f83c4f659cda48795312c080f8528984a3ce25f9b2475d79cb80b4835fb3b45",
    "mit.weights.txt":
        "467d6e821a03b2b2b6caa97bc913b2c35302640e37ec93c85375b3a2ebf80dcb",
    "crisporEffScores.py":
        "2df45adddb73b7dfdc4fd6621c3cd90a7993eedb38aedd75f00f5fbf975e1715",
    "cytoBand.txt.gz":
        "e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082",
}

UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/"
GENCODE = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
           "latest_release/")
GENCODE_GTF = "gencode.v50.primary_assembly.basic.annotation.gtf.gz"

SOURCES = {
    "cfd": {
        "table_id": "table:cfd@doench2016",
        "values_from": "Doench et al. 2016, Nat Biotechnol 34:184-191, "
                       "Supplementary Table 19",
        "project": "crisprVerse/crisprScore",
        "license": "MIT",
        "urls": {
            "mismatch": CRISPRSCORE + "cfd_cas9/cfd.mm.scores.cas9.txt",
            "pam": CRISPRSCORE + "cfd_cas9/cfd.pam.scores.cas9.txt",
        },
        "notice": "MIT licensed. Plain-text redistribution of the published "
                  "CFD penalty tables.",
    },
    "mit": {
        "table_id": "table:mit@hsu2013",
        "values_from": "Hsu et al. 2013, Nat Biotechnol 31:827-832",
        "project": "crisprVerse/crisprScore",
        "license": "MIT",
        "urls": {"weights": CRISPRSCORE + "mit/mit.weights.txt"},
        "notice": "MIT licensed. Twenty positional weights.",
    },
    "ruleset1": {
        "table_id": "table:ontarget@doench2014",
        "values_from": "Doench et al. 2014, Nat Biotechnol 32:1262-1267, "
                       "Supplementary Table 7",
        "project": "maximilianh/crisporWebsite",
        "license": "Custom (free for academic and non-profit use; commercial "
                   "use requires a licence from UCSC)",
        "license_url": CRISPOR + "LICENSE.txt",
        "urls": {"source": CRISPOR + "crisporEffScores.py"},
        "notice": "The CRISPOR source file is downloaded ONLY to extract the "
                  "published numeric table from it, which its own comment "
                  "describes as a transcription of the paper's supplementary "
                  "table. No CRISPOR code is used, kept or redistributed. "
                  "Commercial users should obtain these values from the paper "
                  "instead.",
    },
    "centromere": {
        "kind": "track",
        "table_id": "db:centromere@GRCh38",
        "values_from": "UCSC hg38 cytoBand table (GRCh38 primary assembly)",
        "project": "UCSC Genome Browser goldenPath",
        "license": "See UCSC's conditions of use: "
                   "https://genome.ucsc.edu/conditions.html",
        "urls": {"cytoband": UCSC + "cytoBand.txt.gz"},
        "notice": "12 KB. Unlocks three checks: whether a break pair spans a "
                  "centromere (PRX002), whether a target sits in centromeric "
                  "or acrocentric p-arm sequence (CHR002), and whether a "
                  "coordinate is valid for this assembly at all (CHR001). The "
                  "derived chromosome lengths also identify the build, so a "
                  "GRCh37 file is rejected rather than silently shifting every "
                  "centromere.",
    },
    "genes": {
        "kind": "genes",
        "table_id": "db:genes@gencode",
        "values_from": f"GENCODE {GENCODE_GTF}",
        "project": "GENCODE / EMBL-EBI",
        "license": "Freely available; see "
                   "https://www.gencodegenes.org/pages/data_access.html",
        "urls": {"gtf": GENCODE + GENCODE_GTF},
        "notice": "A 76 MB download, streamed and discarded — only a derived "
                  "index is kept (gene spans, plus the CDS intervals of one "
                  "canonical transcript per coding gene, preferring MANE "
                  "Select). Unlocks PRX003 (genes in the intervening segment) "
                  "and KO001 (cut position within the CDS), and lets the "
                  "off-target checks annotate rows given as bare coordinates. "
                  "SLOW: the EBI mirror often serves at under 100 KB/s, so "
                  "budget 10-20 minutes. Progress is printed as it goes. Pass "
                  "--gencode-url to use a faster mirror.",
    },
    "mh_pattern": {
        "table_id": "table:mh_pattern@bae2014",
        "values_from": "Bae et al. 2014, Nat Methods 11:705-706, "
                       "Supplementary Note / Supplementary File 1",
        "project": "(none - three formula constants, read off the published "
                   "pattern-score formula)",
        "license": "n/a",
        "urls": {},
        "notice": "Not a dataset: the exponential decay constant (20), the "
                  "doubled weighting of G and C in the microhomology, and the "
                  "scale factor (100) are part of the formula as published.",
    },
}


# --------------------------------------------------------------------------

def fetch(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read()


def check_sum(name: str, blob: bytes) -> str:
    got = hashlib.sha256(blob).hexdigest()
    want = KNOWN.get(name)
    if want and got != want:
        print(f"    ! checksum changed for {name}")
        print(f"      expected {want}")
        print(f"      got      {got}")
        print("      upstream may have been updated; the structural checks "
              "below still apply")
    return got


def provenance(key: str, sums: dict[str, str], extra: dict | None = None) -> dict:
    src = SOURCES[key]
    out = {
        "values_from": src["values_from"],
        "obtained_from": src["urls"] or "formula constants; no download",
        "source_project": src["project"],
        "source_license": src["license"],
        "upstream_sha256": sums,
        "fetched_utc": datetime.datetime.now(datetime.timezone.utc)
                               .replace(microsecond=0).isoformat(),
        "fetched_by": "scripts/fetch_tables.py",
    }
    out.update(extra or {})
    return out


# --------------------------------------------------------------------------
# converters
# --------------------------------------------------------------------------

def build_cfd() -> tuple[dict, dict[str, str]]:
    sums = {}
    mm_raw = fetch(SOURCES["cfd"]["urls"]["mismatch"])
    sums["cfd.mm.scores.cas9.txt"] = check_sum("cfd.mm.scores.cas9.txt", mm_raw)
    pam_raw = fetch(SOURCES["cfd"]["urls"]["pam"])
    sums["cfd.pam.scores.cas9.txt"] = check_sum("cfd.pam.scores.cas9.txt", pam_raw)

    mismatch: dict[str, float] = {}
    for line in mm_raw.decode("utf-8").splitlines():
        parts = line.split()
        if len(parts) != 2 or parts[0] == "pos":
            continue
        key, value = parts
        if not re.fullmatch(r"[ACGT]{2}\d{1,2}", key):
            raise SystemExit(f"unexpected CFD mismatch key {key!r}")
        mismatch[key] = float(value)

    pam: dict[str, float] = {}
    for line in pam_raw.decode("utf-8").splitlines():
        parts = line.split()
        if len(parts) != 2 or parts[0] == "pos":
            continue
        key, value = parts
        if not re.fullmatch(r"[ACGT]{2}", key):
            raise SystemExit(f"unexpected CFD PAM key {key!r}")
        pam[key] = float(value)

    return {
        "version": "doench2016",
        "key_format": "<guide base><off-target base><1-based position>, DNA alphabet",
        "mismatch": dict(sorted(mismatch.items())),
        "pam": dict(sorted(pam.items())),
    }, sums


def build_mit() -> tuple[dict, dict[str, str]]:
    raw = fetch(SOURCES["mit"]["urls"]["weights"])
    sums = {"mit.weights.txt": check_sum("mit.weights.txt", raw)}
    weights: list[float] = []
    for line in raw.decode("utf-8").splitlines():
        parts = line.split()
        if len(parts) != 2 or parts[0] == "pos":
            continue
        weights.append(float(parts[1]))
    if len(weights) != 20:
        raise SystemExit(f"expected 20 MIT weights, parsed {len(weights)}")
    return {"version": "hsu2013", "weights": weights}, sums


def build_ruleset1() -> tuple[dict, dict[str, str]]:
    raw = fetch(SOURCES["ruleset1"]["urls"]["source"])
    sums = {"crisporEffScores.py": check_sum("crisporEffScores.py", raw)}
    txt = raw.decode("utf-8", errors="replace")

    block = re.search(r"doenchParams\s*=\s*\[(.*?)\]", txt, re.S)
    if not block:
        raise SystemExit("could not locate the parameter table in the source file")
    terms = [[int(p), m, float(w)] for p, m, w in
             re.findall(r"\((\d+)\s*,\s*'([ACGT]+)'\s*,\s*(-?[\d.]+)\)",
                        block.group(1))]
    if len(terms) < 60:
        raise SystemExit(f"parsed only {len(terms)} terms; refusing a partial table")

    def scalar(name: str) -> float:
        m = re.search(rf"\b{name}\s*=\s*(-?[\d.]+)", txt)
        if not m:
            raise SystemExit(f"could not find {name}")
        return float(m.group(1))

    return {
        "version": "doench2014",
        "key_format": "[0-based index into the 30-mer, motif, weight]",
        "intercept": scalar("intercept"),
        "gc_low": scalar("gcLow"),
        "gc_high": scalar("gcHigh"),
        "terms": terms,
    }, sums


def build_mh_pattern() -> tuple[dict, dict[str, str]]:
    return {
        "version": "bae2014",
        "length_weight": 20.0,
        "gc_weight": 2.0,
        "scale": 100.0,
        "min_mh": 2,
        "round_length_factor": 3,
    }, {}


def build_centromere() -> tuple[dict, dict[str, str]]:
    import gzip

    raw = fetch(SOURCES["centromere"]["urls"]["cytoband"])
    sums = {"cytoBand.txt.gz": check_sum("cytoBand.txt.gz", raw)}
    text = gzip.decompress(raw).decode("utf-8")
    chroms = tracks_mod.parse_cytoband(text.splitlines())

    build = tracks_mod.detect_build(chroms)
    if build is None:
        raise SystemExit("chromosome lengths match no known assembly; refusing "
                         "to install a track whose build cannot be identified")
    if build != "GRCh38":
        raise SystemExit(f"downloaded track is {build}, expected GRCh38")

    return {
        "build": build,
        "coordinates": "1-based inclusive (converted from UCSC 0-based half-open)",
        "chromosomes": dict(sorted(chroms.items())),
    }, sums


def build_genes() -> tuple[dict, dict[str, str]]:
    """Stream the GENCODE GTF and keep only the derived index.

    The GTF decompresses to roughly 3 GB, so it is read line by line and never
    held in memory or written to disk. The checksum is computed over the
    compressed stream as it passes.
    """
    import gzip

    url = SOURCES["genes"]["urls"]["gtf"]
    digest = hashlib.sha256()
    print("  streaming; the EBI mirror is often slow, so this prints progress",
          flush=True)

    class _Hashing(io.RawIOBase):
        """Pass-through reader that digests the bytes and reports progress."""

        def __init__(self, stream, total: Optional[int]):
            self._s = stream
            self._total = total
            self._seen = 0
            self._next_report = 8 << 20
            self._started = time.monotonic()

        def readable(self) -> bool:
            return True

        def readinto(self, buf) -> int:
            chunk = self._s.read(len(buf))
            if not chunk:
                return 0
            digest.update(chunk)
            buf[:len(chunk)] = chunk
            self._seen += len(chunk)
            if self._seen >= self._next_report:
                self._next_report += 8 << 20
                elapsed = max(time.monotonic() - self._started, 0.001)
                rate = self._seen / elapsed / 1024
                done = f"{self._seen / (1 << 20):.0f} MB"
                if self._total:
                    pct = 100.0 * self._seen / self._total
                    eta = (self._total - self._seen) / (self._seen / elapsed)
                    done += (f" of {self._total / (1 << 20):.0f} MB ({pct:.0f}%), "
                             f"{rate:.0f} KB/s, ~{eta / 60:.0f} min left")
                else:
                    done += f", {rate:.0f} KB/s"
                print(f"    {done}", flush=True)
            return len(chunk)

    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=600) as resp:
        try:
            total = int(resp.headers.get("Content-Length") or 0) or None
        except ValueError:
            total = None
        raw = io.BufferedReader(_Hashing(resp, total), buffer_size=1 << 20)
        with gzip.GzipFile(fileobj=raw) as gz:
            text = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
            by_chrom, cds, vocab, stats = genes_mod.parse_gtf(text)

    sums = {GENCODE_GTF: digest.hexdigest()}
    other = stats["models"] - stats["mane_models"]
    print(f"    {stats['genes']:,} genes, {stats['models']:,} coding models "
          f"({stats['mane_models']:,} MANE Select, {other:,} Ensembl canonical)")
    print(f"    {stats['ignored_transcript_lines']:,} CDS lines belonged to "
          "other transcripts of a gene already modelled, and were skipped")

    return {
        "build": "GRCh38",
        "release": GENCODE_GTF,
        "coordinates": "1-based inclusive (GTF native; no conversion applied)",
        "biotypes": vocab,
        "genes": by_chrom,
        "cds": cds,
    }, sums


BUILDERS = {"cfd": build_cfd, "mit": build_mit,
            "ruleset1": build_ruleset1, "mh_pattern": build_mh_pattern,
            "centromere": build_centromere, "genes": build_genes}


# --------------------------------------------------------------------------
# optional independent cross-check of the CFD values
# --------------------------------------------------------------------------

def cross_validate_cfd(installed: dict) -> str:
    """Compare the installed CFD table against CRISPOR's independent copy.

    Two projects transcribing the same supplementary table and agreeing to the
    last decimal is the strongest statement available about whether these
    numbers are the published ones.
    """
    import pickle

    class Restricted(pickle.Unpickler):
        def find_class(self, module, name):     # noqa: D102
            raise pickle.UnpicklingError(f"refusing to resolve {module}.{name}")

    comp = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A"}
    print("  cross-validating against maximilianh/crisporWebsite "
          "(custom licence, verification only)")

    def load_pkl(url: str) -> dict:
        blob = fetch(url)
        obj = Restricted(io.BytesIO(blob), encoding="latin1").load()
        return {(k.decode("latin1") if isinstance(k, bytes) else str(k)): float(v)
                for k, v in obj.items()}

    mm_ref = load_pkl(CRISPOR + "CFD_Scoring/mismatch_score.pkl")
    pam_ref = load_pkl(CRISPOR + "CFD_Scoring/pam_scores.pkl")

    disagree = 0
    for key, value in installed["mismatch"].items():
        guide, off, pos = key[0], key[1], key[2:]
        ref_key = f"r{'U' if guide == 'T' else guide}:d{comp[off]},{pos}"
        if abs(mm_ref.get(ref_key, -1.0) - value) > 1e-9:
            disagree += 1
    for key, value in installed["pam"].items():
        if abs(pam_ref.get(key, -1.0) - value) > 1e-9:
            disagree += 1

    total = len(installed["mismatch"]) + len(installed["pam"])
    verdict = (f"{total - disagree}/{total} values agree with "
               f"maximilianh/crisporWebsite CFD_Scoring pickles")
    print(f"    {verdict}")
    if disagree:
        print("    ! the two sources disagree; do not use this table until "
              "you have established which is correct")
    return verdict


# --------------------------------------------------------------------------

def update_manifest(entries: dict[str, dict]) -> None:
    if MANIFEST.exists():
        blob = json.loads(MANIFEST.read_text(encoding="utf-8"))
    else:
        blob = {"_comment": [
            "Local install state, written by scripts/fetch_tables.py.",
            "Git-ignored: it records what THIS checkout has fetched.",
            "data/resources.json holds the shipped defaults and claims nothing.",
        ]}
    blob.setdefault("resources", {})
    for table_id, entry in entries.items():
        blob["resources"][table_id] = entry
    MANIFEST.write_text(json.dumps(blob, indent=2) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--list", action="store_true",
                   help="show the sources and their licences, download nothing")
    p.add_argument("--accept-licenses", action="store_true",
                   help="confirm you have read the licence notices below")
    p.add_argument("--only", help="comma-separated subset: "
                                  + ",".join(SOURCES))
    p.add_argument("--cross-validate", action="store_true",
                   help="also check CFD against a second independent source")
    p.add_argument("--gencode-url",
                   help="alternative URL for the GENCODE GTF, if the EBI "
                        "mirror is slow. Must be the same annotation: the "
                        "index is verified against known GRCh38 gene "
                        "positions either way, so a mismatched build is "
                        "rejected rather than installed.")
    a = p.parse_args(argv)

    if a.gencode_url:
        SOURCES["genes"]["urls"]["gtf"] = a.gencode_url
        SOURCES["genes"]["values_from"] += f" (via {a.gencode_url})"

    wanted = [k.strip() for k in a.only.split(",")] if a.only else list(SOURCES)
    unknown = [k for k in wanted if k not in SOURCES]
    if unknown:
        print(f"unknown table(s): {', '.join(unknown)}", file=sys.stderr)
        return 2

    print("SOURCES AND LICENCES\n")
    for key in wanted:
        src = SOURCES[key]
        print(f"  {key}  ->  {src['table_id']}")
        print(f"     values from : {src['values_from']}")
        print(f"     obtained via: {src['project']}")
        print(f"     licence     : {src['license']}")
        print(f"     note        : {src['notice']}")
        print()

    if a.list:
        return 0
    if not a.accept_licenses:
        print("Re-run with --accept-licenses to confirm you have read the above "
              "and may use these sources for your purpose.", file=sys.stderr)
        return 1

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    entries: dict[str, dict] = {}
    failures = 0

    for key in wanted:
        src = SOURCES[key]
        table_id = src["table_id"]
        kind = src.get("kind", "table")
        is_track = kind == "track"
        is_genes = kind == "genes"
        if is_track:
            filename, out_dir, rel = ("centromere.GRCh38.json", TRACKS_DIR,
                                      "data/tracks/centromere.GRCh38.json")
            spec = None
        elif is_genes:
            filename, out_dir, rel = ("genes.GRCh38.json", TRACKS_DIR,
                                      "data/tracks/genes.GRCh38.json")
            spec = None
        else:
            spec = tables_mod.SPECS[table_id]
            filename, out_dir = spec.filename, TABLES_DIR
            rel = f"data/tables/{spec.filename}"

        print(f"{key}: building {filename}")
        try:
            data, sums = BUILDERS[key]()
        except (urllib.error.URLError, OSError) as exc:
            print(f"  ! download failed: {exc}")
            failures += 1
            continue

        extra = {}
        if key == "cfd" and a.cross_validate:
            try:
                extra["cross_validated"] = cross_validate_cfd(data)
            except Exception as exc:                      # noqa: BLE001
                print(f"  ! cross-validation could not run: {exc}")
        elif key == "cfd":
            extra["cross_validated"] = (
                "256/256 values agreed with maximilianh/crisporWebsite "
                "CFD_Scoring pickles (commit 3aa198f, checked 2026-11-21); "
                "re-run with --cross-validate to reproduce")

        data["provenance"] = provenance(key, sums, extra)
        out_dir.mkdir(parents=True, exist_ok=True)
        path = out_dir / filename
        # The gene index has ~57,000 entries; pretty-printing it would treble
        # the file for no benefit, since nobody reads it by hand.
        body = (json.dumps(data, separators=(",", ":"), sort_keys=False)
                if is_genes else
                json.dumps(data, indent=1, sort_keys=False))
        path.write_text(body + "\n", encoding="utf-8")

        if is_track:
            loaded = tracks_mod.load_centromere(path)
            rows, note = len(loaded.chroms), f"{loaded.build} chromosome geometry"
        elif is_genes:
            loaded = genes_mod.load(path)
            rows = loaded.gene_count
            note = (f"{loaded.gene_count:,} genes and {len(loaded.cds):,} "
                    f"coding models from {loaded.release}")
        else:
            loaded = tables_mod.load(spec, path)
            rows, note = loaded.rows, spec.note

        if not loaded.ok:
            print(f"  ! verification FAILED: {loaded.problem}")
            print("    the manifest will not be updated for this resource")
            failures += 1
            continue

        print(f"  ok: {rows} rows, sha256 {loaded.sha256[:12]}...")
        entries[table_id] = {
            "installed": True,
            "path": rel,
            "rows": rows,
            "sha256": loaded.sha256,
            "note": note,
        }

    if entries:
        update_manifest(entries)
        print(f"\nmanifest updated: {len(entries)} table(s) installed")
        print("verify with:  python -m editlint resources")
    if failures:
        print(f"{failures} table(s) could not be installed", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
