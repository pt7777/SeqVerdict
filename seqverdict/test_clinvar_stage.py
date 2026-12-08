#!/usr/bin/env python3
"""Tests for the ClinVar pre-stage of SeqVerdict 0.5.6 (variant_notation, clinvar_stage, core 0.5.6).

Call: python test_clinvar_stage.py -v   
Real data under out/clinvar-testdata/ (ClinVar extract, hg38 excerpts, control set, CLC-VCF); if it is
missing, the affected tests are skipped. Downloads run only against a local test server on
127.0.0.1, the fake llama-server supplies the model answers (as in test_core.py).
"""
from __future__ import annotations

import bisect
import contextlib
import gzip
import hashlib
import http.server
import io
import json
import os
import random
import re
import sqlite3
import sys
import tempfile
import threading
import time
import unittest
import urllib.request
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import seqverdict_core as K           # noqa: E402
import seqverdict_download as L          # noqa: E402
import fake_server as E         # noqa: E402
import variant_notation as KV    # noqa: E402
import clinvar_stage as KC      # noqa: E402
from test_core import (write_2bit, GEN38, GEN19, CHR1, CHR2, CHRM, b, other, HEADER38, write_vcf,  # noqa: E402
                       Base)

BASE_DIR = HERE.parent
TESTDATA = BASE_DIR / "out" / "clinvar-testdata"
EXTRACT = TESTDATA / "clinvar_extract_20261129.vcf.gz"
REGIONS = TESTDATA / "hg38_regions.tsv.gz"
CONTROLS = TESTDATA / "controls_k.tsv"
CLC_VCF = TESTDATA / "k22_hg38_clc.vcf"
BASES = re.compile(r"^[ACGTN]+$")
RA = 100          # margin per side, so shifting and normalising stay inside the excerpt
HEADER_CLINVAR = ("##fileformat=VCFv4.1\n##fileDate=2026-12-01\n##source=ClinVar\n##reference=GRCh38\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")


def testdata_only(thing):
    """Decorator for test classes and methods that need the real test data."""
    return unittest.skipUnless(TESTDATA.is_dir(), f"test data missing: {TESTDATA}")(thing)


def write_gz(fpath, text):
    """gzip without timestamp and name (stable checksums, as in the build script)."""
    with open(fpath, "wb") as raw_f, gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=0) as f:
        f.write(text.encode("utf-8"))
    return str(fpath)


def clinvar_line(chrom, pos, vid, ref, alt, info):
    return f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\t.\t{info}"


# ------------------------------------------------------------------------------------ 1+2: notations
class TestChromNormalize(unittest.TestCase):
    def test_chrom_key(self):
        """Test 1: all notation cases."""
        f = KV.chrom_sort_key
        cases = [("chr17", "17"), ("17", "17"), ("CHR17", "17"), ("Chr17", "17"),
                  ("chrX", "X"), ("x", "X"), ("X", "X"), ("chrY", "Y"), ("y", "Y"), ("Y", "Y"),
                  ("chrM", "MT"), ("M", "MT"), ("MT", "MT"), ("chrMT", "MT"), ("mt", "MT"),
                  ("chrUn_x", "Un_x"), ("HLA-A*01", "HLA-A*01"), ("", "")]
        for input_text, expected in cases:
            self.assertEqual(f(input_text), expected, input_text)

    def test_snv_without_fetch(self):
        calls = []

        def fetch_seq(s, e):
            calls.append((s, e))
            return "A" * max(0, e - s)
        self.assertEqual(KV.normalize(100, "A", "C", fetch_seq), (100, "A", "C"))
        self.assertEqual(calls, [])               # SNV needs no fetch_seq call

    def test_mnv(self):
        fetch_seq = lambda s, e: "ACGTACGTACGT"[max(0, s):e]      # noqa: E731
        self.assertEqual(KV.normalize(100, "AC", "AT", fetch_seq), (101, "C", "T"))

    def test_deletion_homopolymer(self):
        seq = "G" + "A" * 10 + "T"                  # given at the right end -> left
        self.assertEqual(KV.normalize(10, "AA", "A", lambda s, e: seq[max(0, s):e]), (1, "GA", "G"))

    def test_insertion_dinucleotide(self):
        seq = "CC" + "AT" * 3                       # CCATATAT, insertion of AT
        self.assertEqual(KV.normalize(8, "T", "TAT", lambda s, e: seq[max(0, s):e]), (2, "C", "CAT"))

    def test_delins_trim_only(self):
        seq = "G" * 30
        self.assertEqual(KV.normalize(10, "AAT", "AGT", lambda s, e: seq[max(0, s):e]), (11, "A", "G"))

    def test_position_1(self):
        self.assertEqual(KV.normalize(1, "AA", "A", lambda s, e: "A" * max(0, e)), (1, "AA", "A"))
        self.assertEqual(KV.normalize(1, "A", "AA", lambda s, e: "A" * max(0, e)), (1, "A", "AA"))
        seq = "TA" + "C" * 9                       # shortening also works at position 1
        self.assertEqual(KV.normalize(1, "TA", "TG", lambda s, e: seq[max(0, s):e]), (2, "A", "G"))

    def test_n_in_reference(self):
        seq = "ACGT" + "NNN" + "ACGT"              # N counts like any base (literal comparison)
        self.assertEqual(KV.normalize(6, "NN", "N", lambda s, e: seq[max(0, s):e]), (4, "TN", "T"))

    def test_idempotence_and_stock(self):
        cases = [(100, "AC", "AT"), (10, "AA", "A"), (8, "T", "TAT"), (1, "AA", "A"), (1, "A", "AA"),
                  (10, "AAT", "AGT"), (6, "NN", "N"), (50, "ACGT", "ACTT"), (50, "A", "AC")]
        seq = "CC" + "AT" * 20 + "G" + "N" * 10 + "TTA"
        fetch_seq = lambda s, e: seq[max(0, s):e]                  # noqa: E731
        for pos, ref, alt in cases:
            once = KV.normalize(pos, ref, alt, fetch_seq)
            self.assertEqual(KV.normalize(*once, fetch_seq), once, (pos, ref, alt))
            self.assertEqual(KV.normalize(*once, fetch_seq), once)

    def test_fetch_limited(self):
        seq = "C" + "A" * 500 + "G"
        calls = []

        def fetch_seq(s, e):
            calls.append((s, e))
            return seq[max(0, s):e]
        self.assertEqual(KV.normalize(495, "AA", "A", fetch_seq), (1, "CA", "C"))
        self.assertLessEqual(len(calls), 8, calls)     # in blocks, not base by base
        self.assertGreaterEqual(len(calls), 1)

    def test_key_text(self):
        self.assertEqual(KV.key_text("17", 7675088, "C", "T"), "17-7675088-C-T")


# ---------------------------------------------------------------------------------- 3+4: real sequences
class GenomeExcerpt:
    """An hg38 excerpt as genome stand-in for normalize; fetch_seq outside is flagged (edge case)."""

    def __init__(self, start0, seq):
        self.start0, self.seq = start0, seq
        self.edge_case = False

    def fetch_seq(self, s, e):
        if s < self.start0 or e > self.start0 + len(self.seq):
            self.edge_case = True                    # bases outside needed: skip the dataset
        a, b = max(self.start0, s) - self.start0, max(self.start0, e) - self.start0
        return self.seq[a:b]


def right_forms(excerpt, pos, ref, alt):
    """All notations that are equivalent by shifting right (including the input).
    Shifting by one base: drop the first letter and append the base right of the REF range."""
    forms = [(pos, ref, alt)]
    while True:
        p, r, a = forms[-1]
        if not r or not a or r[0] != a[0]:
            break
        i = p - 1 + len(r) - excerpt.start0       # 0-based position right of the REF range
        if i >= len(excerpt.seq) or i < 0:
            break
        g = excerpt.seq[i]
        forms.append((p + 1, r[1:] + g, a[1:] + g))
    return forms


@testdata_only
class TestRealSequences(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.regions = defaultdict(list)
        with gzip.open(REGIONS, "rt", encoding="utf-8") as f:
            next(f)
            for z in f:
                chrom, s0, e0, seq = z.rstrip("\n").split("\t")
                cls.regions[chrom].append((int(s0), int(e0), seq))
        for v in cls.regions.values():
            v.sort()
            starts = [b[0] for b in v]
            assert all(a[1] <= c[0] for a, c in zip(v, v[1:])), "excerpts overlap"

    def excerpt(self, chrom_ucsc, pos0, end0):
        parts = self.regions.get(chrom_ucsc) or []
        i = bisect.bisect_right([t[0] for t in parts], pos0) - 1
        while i >= 0 and parts[i][1] >= pos0:
            if parts[i][1] >= end0:
                return GenomeExcerpt(parts[i][0], parts[i][2])
            i -= 1
        return None

    def records(self):
        """(chrom, pos, ref, alt) from the extract, skippable with an excerpt and matching REF."""
        with gzip.open(EXTRACT, "rt", encoding="utf-8") as f:
            for z in f:
                if z.startswith("#"):
                    continue
                sp = z.rstrip("\n").split("\t")
                if len(sp) < 8:
                    continue
                alt, vid_s, ref = sp[4], sp[2], sp[3]
                if alt in (".", "") or "," in alt or not vid_s.isdigit() or not BASES.match(ref) \
                        or not BASES.match(alt) or not sp[1].isdigit():
                    continue
                if len(ref) == 1 and len(alt) == 1:
                    continue                          # SNVs never change
                chrom = KV.chrom_sort_key(sp[0])
                ucsc = "chrM" if chrom == "MT" else "chr" + chrom
                pos = int(sp[1])
                a = self.excerpt(ucsc, pos - 1 - RA, pos - 1 + len(ref) + RA)
                if a is None or a.fetch_seq(pos - 1, pos - 1 + len(ref)) != ref:
                    continue                          # without margin or REF it differs: skip
                yield chrom, pos, ref, alt, a

    def test_equivalent_notations(self):
        """Test 3: all right-shifted equivalent notations yield the same key."""
        tested = moved = 0
        for chrom, pos, ref, alt, a in self.records():
            if len(ref) == len(alt):
                continue                              # here only indels (lengths differ)
            minimal = KV.normalize(pos, ref, alt, a.fetch_seq)
            forms = right_forms(a, *minimal)
            key_str = set()
            for p, r, aa in [(pos, ref, alt)] + forms:
                pp, rr, aaa = KV.normalize(p, r, aa, a.fetch_seq)
                key_str.add(KV.key_text(chrom, pp, rr, aaa))
            if a.edge_case:
                continue                              # bases outside the excerpt needed
            tested += 1
            moved += len(forms) > 1
            self.assertEqual(len(key_str), 1, f"{chrom}-{pos}-{ref[:20]}-{alt[:20]}: {key_str}")
        print(f"\nTest 3: {tested} indels checked, {moved} with at least one shift")
        self.assertGreater(tested, 2000)
        self.assertGreater(moved, 1000)

    def test_count_changed(self):
        """Test 4: how many records of the extract does normalize change? No test demands 0
        (whether ClinVar left-aligns everywhere is not verified). Prints count and examples."""
        changed = tested = 0
        examples = []
        for chrom, pos, ref, alt, a in self.records():
            minimal = KV.normalize(pos, ref, alt, a.fetch_seq)
            key_str = {KV.key_text(chrom, *minimal)}
            for p, r, aa in right_forms(a, *minimal):
                key_str.add(KV.key_text(chrom, *KV.normalize(p, r, aa, a.fetch_seq)))
            if a.edge_case:
                continue
            tested += 1
            if minimal != (pos, ref, alt):
                changed += 1
                if len(examples) < 20:
                    context_n = a.fetch_seq(pos - 1 - 10, pos - 1 + len(ref) + 10)
                    examples.append((chrom, pos, ref, alt, minimal, context_n))
        print(f"\nTest 4: {changed} of {tested} checked non-SNV records changed by normalize")
        for c, p, r, a, m, context_n in examples:
            print(f"  {c}-{p}-{r[:20]}{'…' if len(r) > 20 else ''}-{a[:20]}{'…' if len(a) > 20 else ''} -> "
                  f"{c}-{m[0]}-{m[1][:20]}-{m[2][:20]}  context {context_n}")
        self.assertGreater(tested, 2000)


# ------------------------------------------------------------------------------------------------- 5: VAF
class TestVafDepth(unittest.TestCase):
    @staticmethod
    def f(format_, sample, info=".", alt="C"):
        return KV.vaf_depth(["chr1", "100", ".", "A", alt, ".", "PASS", info, format_, sample], 0)

    def test_cases(self):
        """Test 5: made-up FORMAT/INFO combinations."""
        f = self.f
        self.assertEqual(f("GT:DP:CLCAD2", "0/1:500:400,100"), (0.2, 500, ""))
        self.assertEqual(f("GT:AD:DP", "0/1:40,60:100"), (0.6, 100, ""))
        self.assertEqual(f("GT:AD", "0/1:40,60"), (0.6, 100, ""))          # depth from AD sum
        self.assertEqual(f("GT:AF:DP", "0/1:0.25:100"), (0.25, 100, ""))   # FORMAT AF takes precedence
        self.assertEqual(f("GT:AF:AD", "0/1:0.3:40,60"), (0.3, 100, ""))
        self.assertEqual(f("GT:DP:AF", "0/1:.:.", info="DP=77"), (None, 77, ""))   # '.' values
        self.assertEqual(f("GT:DP:AF", "0/1:.:."), (None, None, ""))
        self.assertEqual(f("GT:DP:AF", "0/1:x:0.5"), (0.5, None, "depth not readable"))
        self.assertEqual(f("GT:DP:AF", "0/1:50:abc"), (None, 50, "VAF not readable"))
        self.assertEqual(f("GT:DP", "0/1:0"), (None, 0, ""))               # depth 0: no VAF
        self.assertEqual(f("GT:AD:DP", "0/1:10,5:0"), (None, 0, ""))
        # N1: if the allele's AF entry is missing or ".", fall back to allele reads / depth
        line = ["chr1", "100", ".", "A", "C,G", ".", "PASS", ".", "GT:AF:AD:DP"]
        self.assertEqual(KV.vaf_depth(line + ["1/2:0.3,.:10,30,60:100"], 1), (0.6, 100, ""))
        self.assertEqual(KV.vaf_depth(line + ["1/2:0.3:10,30,60:100"], 1), (0.6, 100, ""))
        self.assertEqual(KV.vaf_depth(line + ["1/2:0.3,x:10,30,60:100"], 1), (None, 100, "VAF not readable"))
        self.assertEqual(KV.vaf_depth(["chr1", "100", ".", "A", "C", ".", "PASS", "DP=30"], 0),
                         (None, 30, ""))
        self.assertEqual(KV.vaf_depth(["chr1", "100", ".", "A", "C", ".", "PASS", "AF=0.9;DP=40",
                                       "GT:AF:DP", "0/1:0.1:20"], 0), (0.1, 20, ""))   # INFO AF never
        # two samples: only the first counts (column 10)
        self.assertEqual(KV.vaf_depth(["chr1", "100", ".", "A", "C", ".", "PASS", ".",
                                       "GT:DP", "0/1:50", "1/1:99"], 0), (None, 50, ""))

    def test_two_alleles(self):
        fields = ["chr1", "100", ".", "A", "C,G", ".", "PASS", ".", "GT:AD:DP", "1/2:100,60,40"]
        self.assertEqual(KV.vaf_depth(fields, 0), (0.3, 200, ""))
        self.assertEqual(KV.vaf_depth(fields, 1), (0.2, 200, ""))

    @testdata_only
    def test_clc_vcf(self):
        """Test 5: k22_hg38_clc.vcf (GT:DP:CLCAD2, KRAS G12D and G12V in one line)."""
        res = [KV.vaf_depth(a.fields, a.index) for no, f, h in K.records(str(CLC_VCF))
               for a in K.split_parts(no, f, h)]
        self.assertEqual(res, [(0.3, 500, ""), (0.1, 500, "")] + [(0.2, 500, "")] * 20)


# ------------------------------------------------------------------------------------------ 6+7: Index
@testdata_only
class TestIndexExtract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.sources = Path(cls._tmp.name) / "sources with ä"      # space and umlaut in the path
        cls.fpath = KC.build_index(EXTRACT, cls.sources)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_meta(self):
        """Test 6: meta values as expected for the extract (build without genome)."""
        with KC.ClinVarIndex(self.fpath) as ix:
            m = ix.meta
        md5 = hashlib.md5(EXTRACT.read_bytes()).hexdigest()
        sha = K.file_sha256(EXTRACT)
        expected = {"source": "ClinVar", "version": "2026-11-29", "file_path": EXTRACT.name, "md5": md5,
                    "sha256": sha, "bytes": str(EXTRACT.stat().st_size), "url": "", "reference": "GRCh38",
                    "schema": str(KC.SCHEMA), "lines": "27010", "variants": "26981", "without_alt": "29",
                    "not_mappable": "0", "multi_keys": "0", "normalized": "no", "assembly": "",
                    "normalization_changed": "0", "ref_different": "0",
                    "license_info": KC.LICENSE_TEXT, "program": f"SeqVerdict {K.VERSION}"}
        for k, w in expected.items():
            self.assertEqual(m[k], w, k)
        built_at = datetime_from(m["built_at"])
        self.assertIsNotNone(built_at)
        self.assertEqual(m["built_at"][10], "T")        # ISO 8601 with timezone

    def test_read_only_and_search(self):
        """Test 6: open read-only; the first line of the extract can be found."""
        with KC.ClinVarIndex(self.fpath) as ix:
            with self.assertRaises(sqlite3.OperationalError):
                ix._con.execute("CREATE TABLE x(a)")       # mode=ro: writing does not work
            first = next(z for z in gzip.open(EXTRACT, "rt") if not z.startswith("#"))
            sp = first.rstrip("\n").split("\t")
            hits = ix.lookup(KV.chrom_sort_key(sp[0]), int(sp[1]), sp[3], sp[4])
            self.assertEqual(len(hits), 1)
            self.assertEqual(hits[0]["variation_id"], int(sp[2]))
            self.assertEqual(hits[0]["clnsig"], "Uncertain_significance")
            self.assertEqual(hits[0]["stars"], 1)
            self.assertEqual(hits[0]["gene"], "OR4F5")
            self.assertEqual(ix.lookup("1", 1, "A", "C"), [])

    def test_control_set(self):
        """Test 7: the 22 somatic hotspots with status and class exactly as expected."""
        with open(CONTROLS, encoding="utf-8") as f:
            header = f.readline().rstrip("\n").split("\t")
            lines = [dict(zip(header, z.rstrip("\n").split("\t"))) for z in f if z.strip()]
        self.assertEqual(len(lines), 22)
        with KC.ClinVarIndex(self.fpath) as ix:
            for z in lines:
                hits = ix.lookup(z["chrom"], int(z["pos"]), z["ref"], z["alt"])
                self.assertEqual(len(hits), 1, z["change"])
                t = hits[0]
                self.assertEqual((t["variation_id"], t["clnsig"], t["stars"]), (int(z["variation_id"]), z["clnsig"],
                                                                        int(z["stars"])), z["change"])
                self.assertEqual(t["onc"], z["onc"] or None, z["change"])
                self.assertEqual(t["onc_stars"], int(z["onc_stars"]) if z["onc_stars"] else None,
                                 z["change"])
                self.assertEqual(t["sci"], z["sci"] or None, z["change"])
                self.assertEqual(t["sci_stars"], int(z["sci_stars"]) if z["sci_stars"] else None,
                                 z["change"])
                self.assertIn(z["gene"], (t["gene"] or ""), z["change"])
                res = KC.score(hits)
                self.assertEqual((res["status"], res["class_name"]),
                                 (z["status_expected"], z["class_expected"]), z["change"])


def datetime_from(text):
    import datetime
    try:
        return datetime.datetime.fromisoformat(text)
    except ValueError:
        return None


# -------------------------------------------------------------------------------------------- 8: evaluate
class TestScore(unittest.TestCase):
    @staticmethod
    def line(**kw):
        d = {"chrom": "1", "pos": 100, "ref": "A", "alt": "C", "variation_id": 1, "clnsig": "Pathogenic", "stars": 3,
             "onc": None, "onc_stars": None, "sci": None, "sci_stars": None, "gene": "GENE1"}
        d.update(kw)
        return d

    def test_nine_cases(self):
        """Test 8: each of the 9 cases."""
        f = KC.score
        self.assertEqual(f([])["status"], "not in ClinVar")
        self.assertEqual(f([self.line(variation_id=1), self.line(variation_id=2)])["status"],
                         "not clear: several ClinVar records")
        self.assertEqual(f([self.line(clnsig=None)])["status"], "not clear: no germline classification")
        self.assertEqual(f([self.line(clnsig="Uncertain_significance", stars=4)])["status"], "not clear: VUS")
        self.assertEqual(f([self.line(clnsig="Conflicting_classifications_of_pathogenicity", stars=3)])
                         ["status"], "not clear: conflicting")
        for sig in ("drug_response", "Pathogenic|risk_factor", "Likely_pathogenic,_low_penetrance",
                    "not_provided"):
            self.assertEqual(f([self.line(clnsig=sig, stars=4)])["status"], "not clear: other ClinVar term",
                             sig)
        self.assertEqual(f([self.line(stars=1)])["status"], "not clear: fewer than 2 stars")
        self.assertEqual(f([self.line(stars=None)])["status"], "not clear: fewer than 2 stars")
        self.assertEqual(f([self.line()])["status"], "clear")
        self.assertEqual(f([self.line()])["class_name"], "pathogenic")

    def test_conflict_both_directions(self):
        """Test 8: germline P side against somatic B side and vice versa; several values with |."""
        f = KC.score
        for sig in ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"):
            self.assertEqual(f([self.line(clnsig=sig, onc="Benign")])["status"],
                             "not clear: somatic fields contradict", sig)
            self.assertEqual(f([self.line(clnsig=sig, onc="Oncogenic|Benign")])["status"],
                             "not clear: somatic fields contradict", sig)
            self.assertEqual(f([self.line(clnsig=sig, sci="Tier_IV_-_Benign")])["status"],
                             "not clear: somatic fields contradict", sig)
            self.assertEqual(f([self.line(clnsig=sig, onc="Oncogenic", sci="Tier_I_-_Strong")])["status"],
                             "clear", sig)          # KRAS case: P side plus somatic on the P side
        for sig in ("Benign", "Likely_benign", "Benign/Likely_benign"):
            self.assertEqual(f([self.line(clnsig=sig, onc="Oncogenic")])["status"],
                             "not clear: somatic fields contradict", sig)
            self.assertEqual(f([self.line(clnsig=sig, onc="Likely_oncogenic")])["status"],
                             "not clear: somatic fields contradict", sig)
            self.assertEqual(f([self.line(clnsig=sig, sci="Tier_I_-_Strong")])["status"],
                             "not clear: somatic fields contradict", sig)
            self.assertEqual(f([self.line(clnsig=sig, sci="Tier_II_-_Potential")])["status"],
                             "not clear: somatic fields contradict", sig)
            self.assertEqual(f([self.line(clnsig=sig, sci="Tier_IV_-_Benign")])["status"], "clear", sig)
        # DNMT3A case: P/LP with SCI Tier II is no contradiction (Tier II only contradicts the B side)
        self.assertEqual(f([self.line(clnsig="Pathogenic/Likely_pathogenic", sci="Tier_II_-_Potential",
                                       sci_stars=0)])["class_name"], "likely pathogenic")

    def test_six_mappings(self):
        """Test 8: all six mappings CLNSIG -> class."""
        values_list = {"Pathogenic": "pathogenic", "Likely_pathogenic": "likely pathogenic",
                 "Pathogenic/Likely_pathogenic": "likely pathogenic", "Benign": "benign",
                 "Likely_benign": "likely benign", "Benign/Likely_benign": "likely benign"}
        self.assertEqual(KC.CLASS_FROM_CLINVAR, values_list)
        for sig, class_name in values_list.items():
            res = KC.score([self.line(clnsig=sig, stars=2)])
            self.assertEqual((res["status"], res["class_name"]), ("clear", class_name), sig)

    def test_display_values(self):
        """Test 8: source values with spaces instead of underscores, several lines joined."""
        res = KC.score([self.line(clnsig="Pathogenic/Likely_pathogenic", onc="Oncogenic",
                                     sci="Tier_I_-_Strong", gene="KRAS|X")])
        self.assertEqual(res["germline"], "Pathogenic/Likely pathogenic")
        self.assertEqual(res["onc"], "Oncogenic")
        self.assertEqual(res["sci"], "Tier I - Strong")
        self.assertEqual(res["variation_id"], 1)
        self.assertEqual(res["gene"], "KRAS, X")
        res = KC.score([self.line(variation_id=7, clnsig="Pathogenic", gene="A"),
                          self.line(variation_id=8, clnsig="Benign", gene=None)])
        self.assertEqual(res["status"], "not clear: several ClinVar records")
        self.assertEqual(res["germline"], "Pathogenic; Benign")
        self.assertEqual(res["variation_id"], "7; 8")
        self.assertEqual(res["gene"], "A")
        self.assertEqual(KC.score([])["germline"], None)


# ------------------------------------------------------------------------------------------- 9: errors
MINI_CLINVAR = (HEADER_CLINVAR
                + "1\t100\t900001\tA\tC\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=practice_guideline\n"
                + "1\t200\t900002\tG\tT\t.\t.\tCLNSIG=Benign;"
                  "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\n"
                + "2\t300\t900003\tAC\tA\t.\t.\tCLNSIG=Likely_benign;CLNREVSTAT=reviewed_by_expert_panel\n")


class TestIndexErrors(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.vcf = write_gz(self.tmp / "mini.vcf.gz", MINI_CLINVAR)
        self.sources = self.tmp / "sources"

    def tearDown(self):
        self._tmp.cleanup()

    def test_no_clinvar(self):
        for fake in (lambda t: t.replace("##source=ClinVar\n", "##source=caller\n"),
                       lambda t: t.replace("##reference=GRCh38\n", "##reference=GRCh37\n"),
                       lambda t: t.replace("##fileDate=2026-12-01\n", "")):
            with self.assertRaises(KC.ClinVarIndexError) as cm:
                KC.build_index(write_gz(self.tmp / "wrong.vcf.gz", fake(MINI_CLINVAR)), self.sources)
            self.assertIn("not a ClinVar VCF for GRCh38", str(cm.exception))

    def test_wrong_md5(self):
        with self.assertRaises(KC.ClinVarIndexError) as cm:
            KC.build_index(self.vcf, self.sources, md5="0" * 32)
        self.assertIn("md5 wrong", str(cm.exception))
        self.assertEqual(list(self.sources.rglob("clinvar.sqlite")), [])     # no index

    def test_cancel_during_build(self):
        halt = threading.Event()

        def progress_cb(phase, n, total):
            halt.set()                              # cancel in the middle of the build
        with self.assertRaises(K.Cancelled):
            KC.build_index(self.vcf, self.sources, progress_cb=progress_cb, cancel_event=halt)
        self.assertEqual(list(self.sources.rglob("clinvar.sqlite")), [])
        self.assertEqual(list(self.sources.rglob("*.tmp")), [])              # no .tmp left

    def test_second_build_without_rebuild(self):
        fpath = KC.build_index(self.vcf, self.sources)
        alt = time.time() - 1000
        os.utime(fpath, (alt, alt))
        self.assertEqual(KC.build_index(self.vcf, self.sources), fpath)
        self.assertEqual(os.stat(fpath).st_mtime, alt)                        # not rebuilt
        KC.build_index(self.vcf, self.sources, fresh=True)
        self.assertNotEqual(os.stat(fpath).st_mtime, alt)                     # --rebuild builds anew

    def test_wrong_schema(self):
        fpath = self.tmp / "other_one.sqlite"
        con = sqlite3.connect(fpath)
        con.execute("CREATE TABLE meta(name TEXT PRIMARY KEY, value TEXT)")
        con.execute("INSERT INTO meta VALUES ('schema', '99')")
        con.commit()
        con.close()
        with self.assertRaises(KC.ClinVarIndexError) as cm:
            KC.ClinVarIndex(fpath)
        self.assertIn("rebuild the ClinVar data", str(cm.exception))
        junk = self.tmp / "junk.sqlite"
        junk.write_text("not SQLite")
        with self.assertRaises(KC.ClinVarIndexError):
            KC.ClinVarIndex(junk)
        with self.assertRaises(KC.ClinVarIndexError):
            KC.ClinVarIndex(self.tmp / "missing.sqlite")

    def test_versions(self):
        KC.build_index(self.vcf, self.sources)
        entries = KC.installed(self.sources)
        self.assertEqual(len(entries), 1)
        self.assertEqual(entries[0]["version"], "2026-12-01")
        self.assertEqual(entries[0]["schema"], str(KC.SCHEMA))
        self.assertEqual(entries[0]["meta"]["variants"], "3")
        self.assertEqual(KC.newest_index(self.sources), Path(entries[0]["fpath"]))
        (self.sources / "clinvar" / "2026-11-01").mkdir(parents=True)        # folder without index
        self.assertEqual(KC.installed(self.sources)[0]["version"], "2026-12-01")
        self.assertIn("err", KC.installed(self.sources)[1])
        self.assertGreater(KC.delete_version(self.sources, "2026-12-01"), 0)
        self.assertEqual(KC.delete_version(self.sources, "2026-12-01"), 0)  # already gone
        self.assertEqual(KC.delete_version(self.sources, "../sources"), 0)  # never delete outside
        self.assertIsNone(KC.newest_index(self.sources))


# ---------------------------------------------------------------------------------------- 10: Download
class TestDownload(unittest.TestCase):
    DATE = "2026-11-29"

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.root_dir = Path(cls._tmp.name) / "www"
        cls.root_dir.mkdir()
        cls.counter = {"GET": defaultdict(int), "HEAD": defaultdict(int)}
        cls.op = urllib.request.build_opener(urllib.request.ProxyHandler({}))

        class H(http.server.SimpleHTTPRequestHandler):
            def __init__(h, *a, **kw):
                super().__init__(*a, directory=str(cls.root_dir), **kw)

            def log_message(h, *a):
                pass

            def do_GET(h):
                cls.counter["GET"][h.path] += 1
                super().do_GET()

            def do_HEAD(h):
                cls.counter["HEAD"][h.path] += 1
                super().do_HEAD()
        cls.srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
        threading.Thread(target=cls.srv.serve_forever, daemon=True).start()
        cls.url = f"http://127.0.0.1:{cls.srv.server_address[1]}"

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()
        cls.srv.server_close()
        cls._tmp.cleanup()

    @classmethod
    def file_path(cls, name="clinvar_20261129.vcf.gz"):
        """Write a small ClinVar VCF (fileDate matching the file name) into the server directory."""
        text = (f"##fileformat=VCFv4.1\n##fileDate={cls.DATE}\n##source=ClinVar\n##reference=GRCh38\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "1\t100\t900001\tA\tC\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=practice_guideline\n")
        fpath = cls.root_dir / name
        with open(fpath, "wb") as raw_f, gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=0) as f:
            f.write(text.encode("utf-8"))
        return fpath

    @classmethod
    def md5_file(cls, checksum):
        (cls.root_dir / "clinvar.vcf.gz.md5").write_text(f"{checksum}  clinvar_{cls.DATE.replace('-', '')}.vcf.gz\n",
                                                       encoding="utf-8")

    def opener_on_server(self):
        """Opener that redirects the NCBI base URL to the local test server (network local only, rule 8)."""
        op, base = TestDownload.op, self.url

        class Redirect:
            def open(self, req, timeout=None):
                url = req.full_url if hasattr(req, "full_url") else str(req)
                if url.startswith(KC.URL_BASE):
                    req = urllib.request.Request(base + url[len(KC.URL_BASE):],
                                                 headers=dict(req.header_items()), method=req.get_method(),
                                                 data=req.data)
                return op.open(req, timeout=timeout)
        return Redirect()

    def test_md5_both_forms_and_size(self):
        """Test 10: md5 file as md5sum and as "MD5 (name) = checksum"; size via HEAD request."""
        fpath = self.file_path()
        checksum = hashlib.md5(fpath.read_bytes()).hexdigest()
        size = fpath.stat().st_size
        self.md5_file(checksum)
        e = KC.newest_file(opener=TestDownload.op, basis_url=self.url)
        self.assertEqual((e.key_str, e.kind, e.file_path, e.bytes, e.algo, e.checksum, e.url, e.title_text),
                         ("clinvar", "source", "clinvar_20261129.vcf.gz", size, "md5", checksum,
                          f"{self.url}/clinvar_20261129.vcf.gz", "ClinVar (NCBI), GRCh38"))
        self.assertTrue(e.note.startswith("Weekly file from NCBI"))
        (self.root_dir / "clinvar.vcf.gz.md5").write_text(
            f"MD5 (clinvar_20261129.vcf.gz) = {checksum}\n", encoding="utf-8")
        e2 = KC.newest_file(opener=TestDownload.op, basis_url=self.url)
        self.assertEqual((e2.checksum, e2.file_path, e2.bytes), (checksum, e.file_path, size))
        # real NCBI file: md5sum form with the internal path before the file name
        (self.root_dir / "clinvar.vcf.gz.md5").write_text(
            f"{checksum}  /netmnt/vast01/clinvar_gtr/ftp_test_MGG_REPORT/vcv_xml_product/vcf_GRCh38/"
            "clinvar_20261129.vcf.gz\n", encoding="utf-8")
        e3 = KC.newest_file(opener=TestDownload.op, basis_url=self.url)
        self.assertEqual((e3.checksum, e3.file_path, e3.url), (checksum, e.file_path, e.url))
        self.assertGreater(self.counter["HEAD"][f"/{e.file_path}"], 0)          # size came via HEAD

    def test_404_on_fixed_file(self):
        """Test 10: if the dated file answers 404, clinvar.vcf.gz applies."""
        fpath = self.file_path()
        checksum = hashlib.md5(fpath.read_bytes()).hexdigest()
        self.md5_file(checksum)
        fpath.rename(self.root_dir / "clinvar.vcf.gz")                          # only the fixed file is there
        e = KC.newest_file(opener=TestDownload.op, basis_url=self.url)
        self.assertEqual(e.url, f"{self.url}/clinvar.vcf.gz")
        self.assertEqual(e.bytes, (self.root_dir / "clinvar.vcf.gz").stat().st_size)
        self.assertEqual(e.checksum, checksum)                                    # same md5 check

    def test_download_and_build_and_wrong_md5(self):
        """Test 10: wrong md5 -> error and no index; second time -> no new download."""
        fpath = self.file_path()
        sources = Path(tempfile.mkdtemp(dir=self.root_dir.parent))
        self.addCleanup(shutil_rmtree, sources)
        checksum = hashlib.md5(fpath.read_bytes()).hexdigest()
        self.md5_file("0" * 32)                                            # wrong md5
        with self.assertRaises(L.DownloadError):
            KC.download_and_build(sources, opener=self.opener_on_server())
        self.assertEqual(list(sources.rglob("clinvar.sqlite")), [])
        self.md5_file(checksum)                                               # right md5
        before = self.counter["GET"][f"/{fpath.name}"]
        path1 = KC.download_and_build(sources, opener=self.opener_on_server())
        self.assertEqual(self.counter["GET"][f"/{fpath.name}"], before + 1)   # exactly one download
        with KC.ClinVarIndex(path1) as ix:
            self.assertEqual(ix.meta["md5"], checksum)
            self.assertEqual(ix.meta["url"], f"{KC.URL_BASE}/clinvar_20261129.vcf.gz")   # nominal URL
        path2 = KC.download_and_build(sources, opener=self.opener_on_server())
        self.assertEqual(path2, path1)
        self.assertEqual(self.counter["GET"][f"/{fpath.name}"], before + 1)   # no new download


def shutil_rmtree(fpath):
    import shutil
    shutil.rmtree(fpath, ignore_errors=True)


# --------------------------------------------------------------------------- 11+12: run with ClinVar
def build_fixtures(tmp: Path, genome: Path):
    """Test VCF (11 alleles) and mini ClinVar VCF with index (normalised) for runs and command line.
    Returns: (vcf, clinvar_vcf, index, expectations)."""
    b1000, b1500, b170, b200, b2400, b1200 = (b(CHR1, p) for p in (1000, 1500, 170, 200, 2400, 1200))
    bm = b(CHRM, 100)
    alt_p, alt_b, alt_vus, alt_1st = other(b1000), other(b1500), other(b170), other(b200)
    alt_long, alt_m = b2400 + "ACGT" * 30, other(bm)
    lines = [
        f"chr1\t1000\t.\t{b1000}\t{alt_p}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100",        # clear P
        f"chr1\t1500\t.\t{b1500}\t{alt_b},{other(other(b1500))}\t50\tPASS\tDP=10\tGT:AD:DP\t1/2:30,40,30:100",
        f"chr1\t170\t.\t{b170}\t{alt_vus}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100",        # VUS, 2 stars
        f"chr1\t200\t.\t{b200}\t{alt_1st}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100",        # P, 1 star
        f"chr1\t2400\t.\t{b2400}\t{alt_long}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100",     # longer than the window
        f"chr1\t1200\t.\t{other(b1200)}\t{b1200}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100",  # REF differs
        "chr1\t2600\t.\t" + b(CHR1, 2600) + "\t.\t50\tPASS\tDP=10\tGT\t0/1",                 # ALT .
        f"chr1\t2700\t.\t{b(CHR1, 2700)}\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=2800\tGT\t0/1",    # symbolic
        f"chr2\t30\t.\t{b(CHR2, 30)}\t{other(b(CHR2, 30))}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100",
        f"MT\t100\t.\t{bm}\t{alt_m}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100",              # clear B/LB
    ]
    vcf = write_vcf(tmp / "cv_k.vcf", HEADER38, lines)
    cv = [
        clinvar_line("1", 1000, 900001, b1000, alt_p,
                      "CLNSIG=Pathogenic;CLNREVSTAT=practice_guideline;GENEINFO=GENA:1"),
        clinvar_line("1", 1500, 900002, b1500, alt_b,
                      "CLNSIG=Benign;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;GENEINFO=GENB:2"),
        clinvar_line("1", 170, 900003, b170, alt_vus,
                      "CLNSIG=Uncertain_significance;CLNREVSTAT=criteria_provided,_multiple_submitters,"
                      "_no_conflicts"),
        clinvar_line("1", 200, 900004, b200, alt_1st,
                      "CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter"),
        clinvar_line("1", 2400, 900005, b2400, alt_long,
                      "CLNSIG=Pathogenic/Likely_pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,"
                      "_no_conflicts;ONC=Oncogenic;ONCREVSTAT=criteria_provided,_single_submitter;GENEINFO=GENC:3"),
        clinvar_line("MT", 100, 900006, bm, alt_m,
                      "CLNSIG=Benign/Likely_benign;CLNREVSTAT=criteria_provided,_multiple_submitters,"
                      "_no_conflicts;GENEINFO=MTG:4|X:5"),
    ]
    clinvar_vcf = write_gz(tmp / "clinvar_test.vcf.gz", HEADER_CLINVAR + "\n".join(cv) + "\n")
    index = KC.build_index(clinvar_vcf, tmp / "sources", assembly=str(genome / "hg38.2bit"))
    expectations = {"b1000": b1000, "b1500": b1500, "alt_p": alt_p, "alt_b": alt_b, "alt_vus": alt_vus,
                   "alt_1st": alt_1st, "alt_long": alt_long, "b2400": b2400, "alt_m": alt_m, "bm": bm}
    return str(vcf), clinvar_vcf, index, expectations


class TestRunClinVar(Base):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.vcf_k, cls.clinvar_vcf, cls.index, cls.ext = build_fixtures(cls.tmp, cls.genome)

    def lines_dict(self, res):
        _, _, z = self.excel(res["excel"])
        return {(r["CHROM"], r["POS"], r["ALT_Allele"]): r for r in z}

    def test_switch_on(self):
        """Test 11: switch on (default): queries only for alleles that are not clear."""
        self.run_mode()
        runner = self.runner("switched_on", vcf=self.vcf_k, clinvar=str(self.index))
        v = runner.precheck_result()
        self.assertEqual(v["to_score"], 5)
        self.assertEqual(v["clinvar"]["version"], "2026-12-01")
        self.assertEqual(v["clinvar"]["file_path"], "clinvar_test.vcf.gz")
        self.assertEqual(v["clinvar"]["classes"],
                         {"benign": 1, "likely benign": 1, "likely pathogenic": 1, "pathogenic": 1})
        self.assertEqual(v["clinvar"]["skipped"], 4)
        res = runner.run_all()
        self.assertEqual(len(self.requests()), 5)
        self.assertEqual(res["rescored"], 5)
        self.assertEqual(res["clinvar"], v["clinvar"])
        r = self.lines_dict(res)
        r1000 = r[("chr1", 1000, self.ext["alt_p"])]
        self.assertEqual((r1000["Class"], r1000["Decided_by"]), ("pathogenic", "ClinVar"))
        self.assertIn("DNA model skipped (ClinVar clear)", r1000["Note"])
        self.assertIn(r1000["Verdict"], ("", None))
        self.assertIsNone(r1000["Window_bp"])
        self.assertIsNone(r1000["Model"])
        self.assertIsNone(r1000["Seconds"])
        self.assertEqual(r1000["ClinVar_Germline"], "Pathogenic")
        self.assertEqual(r1000["ClinVar_Stars"], 4)
        self.assertEqual(r1000["ClinVar_ID"], 900001)
        self.assertEqual(r1000["ClinVar_Gene"], "GENA")
        self.assertEqual(r1000["Normalized_Variant"], f"1-1000-{self.ext['b1000']}-{self.ext['alt_p']}")
        self.assertAlmostEqual(r1000["VAF"], 0.6)
        self.assertEqual(r1000["Depth"], 100)
        r2400 = r[("chr1", 2400, self.ext["alt_long"])]      # longer than the window, but ClinVar clear
        self.assertEqual((r2400["Class"], r2400["Decided_by"]), ("likely pathogenic", "ClinVar"))
        self.assertIn("DNA model skipped (ClinVar clear)", r2400["Note"])
        self.assertIn(r2400["Verdict"], ("", None))
        r1500a = r[("chr1", 1500, self.ext["alt_b"])]
        self.assertEqual((r1500a["Class"], r1500a["Decided_by"]), ("benign", "ClinVar"))
        self.assertEqual(r1500a["ClinVar_ONC"], None)
        r1500b = r[("chr1", 1500, other(other(self.ext["b1500"])))]
        self.assertEqual(r1500b["ClinVar_Status"], "not in ClinVar")
        self.assertEqual(r1500b["Class"], None)
        self.assertEqual(r1500b["Decided_by"], "DNA model")
        self.assertIn(r1500b["Verdict"], ("benign", "pathogenic"))
        self.assertEqual(r[("chr1", 170, self.ext["alt_vus"])]["ClinVar_Status"], "not clear: VUS")
        self.assertEqual(r[("chr1", 200, self.ext["alt_1st"])]["ClinVar_Status"], "not clear: fewer than 2 stars")
        r1200 = r[("chr1", 1200, b(CHR1, 1200))]
        self.assertEqual(r1200["ClinVar_Status"], "not looked up: REF does not match the genome")
        self.assertIn("mismatch", r1200["REF_Check"])
        self.assertEqual(r1200["Normalized_Variant"], None)
        self.assertEqual(r1200["Decided_by"], "DNA model")
        r2600 = r[("chr1", 2600, ".")]
        self.assertEqual(r2600["Verdict"], K.NOT_SCORABLE)
        self.assertEqual(r2600["ClinVar_Status"], "not looked up: allele not usable")
        self.assertEqual(r[("chr1", 2700, "<DEL>")]["ClinVar_Status"], "not looked up: allele not usable")
        self.assertEqual(r[("chr2", 30, other(b(CHR2, 30)))]["ClinVar_Status"], "not in ClinVar")
        rmt = r[("MT", 100, self.ext["alt_m"])]
        self.assertEqual((rmt["Class"], rmt["Decided_by"]), ("likely benign", "ClinVar"))
        self.assertEqual(rmt["ClinVar_Germline"], "Benign/Likely benign")
        self.assertEqual(rmt["ClinVar_Gene"], "MTG, X")
        self.assertEqual(rmt["Normalized_Variant"], f"MT-100-{self.ext['bm']}-{self.ext['alt_m']}")

    def test_switch_off(self):
        """Test 11: switch off: model for all, Class still filled."""
        self.run_mode()
        runner = self.runner("out_dir", vcf=self.vcf_k, clinvar=str(self.index), clinvar_decides=False)
        v = runner.precheck_result()
        self.assertEqual((v["to_score"], v["clinvar"]["skipped"]), (8, 0))
        res = runner.run_all()
        self.assertEqual(len(self.requests()), 8)
        r = self.lines_dict(res)
        r1000 = r[("chr1", 1000, self.ext["alt_p"])]
        self.assertEqual((r1000["Class"], r1000["Decided_by"]), ("pathogenic", "ClinVar"))
        self.assertIn(r1000["Verdict"], ("benign", "pathogenic"))            # the model did compute
        self.assertNotIn("DNA model skipped", r1000["Note"] or "")
        r2400 = r[("chr1", 2400, self.ext["alt_long"])]
        self.assertEqual(r2400["Verdict"], K.NOT_SCORABLE)                # too long for the model
        self.assertIn("allele longer than the window", r2400["Note"])
        self.assertEqual(r2400["Class"], "likely pathogenic")

    def test_without_index(self):
        """Test 11: without index the same model queries as before (compare the lists)."""
        self.run_mode()
        self.runner("no-ref", vcf=self.vcf_k, clinvar=str(self.index), clinvar_decides=False).run_all()
        requests = self.requests()
        self.run_mode()
        runner = self.runner("without", vcf=self.vcf_k)
        v = runner.precheck_result()
        self.assertEqual((v["to_score"], v["clinvar"]["version"]), (8, ""))
        res = runner.run_all()
        self.assertEqual(self.requests(), requests)                          # same queries as 0.5.5
        r = self.lines_dict(res)
        for key_str, row in r.items():
            if key_str[2] in (".", "<DEL>"):
                self.assertEqual(row["ClinVar_Status"], "not looked up: allele not usable")
            elif key_str[:2] == ("chr1", 1200):
                self.assertEqual(row["ClinVar_Status"], "not looked up: REF does not match the genome")
            else:
                self.assertEqual(row["ClinVar_Status"], "not looked up: no ClinVar data")
            self.assertEqual(row["Class"], None)
            if row["Verdict"] in ("", None, K.NOT_SCORABLE):
                self.assertEqual(row["Decided_by"], None, key_str)
            else:
                self.assertEqual(row["Decided_by"], "DNA model", key_str)
        self.assertEqual(r[("chr1", 1000, self.ext["alt_p"])]["Normalized_Variant"],
                         f"1-1000-{self.ext['b1000']}-{self.ext['alt_p']}")
        self.assertAlmostEqual(r[("chr1", 1500, self.ext["alt_b"])]["VAF"], 0.4)
        self.assertEqual(r[("chr1", 1500, self.ext["alt_b"])]["Depth"], 100)

    def test_hg19(self):
        """Test 11: hg19 VCF with index: no lookups, nothing skipped, warning."""
        lines = []
        for pos in (1000, 1500, 170, 200, 2400, 2600):
            base = b(GEN19["chr1"], pos)
            alt = base + "ACGT" * 30 if pos == 2400 else other(base)
            lines.append(f"chr1\t{pos}\t.\t{base}\t{alt}\t50\tPASS\tDP=10\tGT:AD:DP\t0/1:40,60:100")
        lines.append(f"chr2\t30\t.\t{b(GEN19['chr2'], 30)}\t{other(b(GEN19['chr2'], 30))}\t50\tPASS\tDP=10"
                      f"\tGT:AD:DP\t0/1:40,60:100")
        lines.append(f"MT\t100\t.\t{b(GEN19['chrM'], 100)}\t{other(b(GEN19['chrM'], 100))}\t50\tPASS\tDP=10"
                      f"\tGT:AD:DP\t0/1:40,60:100")
        hg19 = write_vcf(self.tmp / "hg19.vcf", HEADER38.replace("GRCh38", "GRCh37"), lines)
        self.run_mode()
        runner = self.runner("hg19", vcf=hg19, clinvar=str(self.index))
        v = runner.precheck_result()
        self.assertEqual((v["assembly"], v["clinvar"]["skipped"], v["to_score"]), ("hg19", 0, 7))
        self.assertTrue(any("hg19" in w and "ClinVar" in w for w in v["warnings"]))
        res = runner.run_all()
        r = self.lines_dict(res)
        for key_str, row in r.items():
            expected = "not looked up: allele not usable" if key_str[2] == "." else \
                "not looked up: genome hg19 (ClinVar data are GRCh38)"
            self.assertEqual(row["ClinVar_Status"], expected, key_str)
            self.assertEqual(row["Class"], None)

    def test_continue(self):
        """Test 11: cancel the run with switch off after 2 queries; open is right with switch on."""
        self.run_mode()
        runner = self.runner("resume", vcf=self.vcf_k, clinvar=str(self.index), clinvar_decides=False)
        counter = []

        def fs(d):
            counter.append(d)
            if len(counter) == 2:
                runner.cancel_event.set()
        runner.progress_cb = fs
        with self.assertRaises(K.Cancelled):
            runner.run_all()
        self.assertFalse(runner.file_path(".xlsx").exists())
        self.run_mode()
        run2 = self.runner("resume", vcf=self.vcf_k, clinvar=str(self.index))
        run2.precheck_result()
        z = run2.progress("C:\\SeqVerdict\\models\\carbon-x-q8_0.gguf")
        self.assertEqual((z["fits"], z["done"], z["open_"]), (True, 0, 5))   # 2 old results: skipped
        res = run2.run_all()
        self.assertEqual((res["rescored"], len(self.requests())), (5, 5))   # only the missing ones
        self.assertEqual(run2.progress("C:\\SeqVerdict\\models\\carbon-x-q8_0.gguf")["open_"], 0)

    def test_switch_off_then_on(self):
        """0.5.7 (B1): first switch off (model for all), then on: clear alleles with a verdict from the
        progress file do not count as "skipped/no DNA model"; only the too long one (r2400) has no verdict."""
        self.run_mode()
        self.runner("off-on", vcf=self.vcf_k, clinvar=str(self.index), clinvar_decides=False).run_all()
        self.assertEqual(len(self.requests()), 8)
        self.run_mode()
        runner = self.runner("off-on", vcf=self.vcf_k, clinvar=str(self.index))
        v = runner.precheck_result()
        self.assertEqual(v["clinvar"]["skipped"], 4)                   # pre-check: 4 clear
        z = runner.progress("C:\\SeqVerdict\\models\\carbon-x-q8_0.gguf")
        self.assertEqual((z["fits"], z["done"], z["open_"]), (True, 5, 0))
        # 0.5.7 (B3): list of the ClinVar decisions for the GUI result list, in VCF order
        self.assertEqual((z["clinvar_n"], z["clinvar_earlier"]), (4, 3))
        self.assertEqual([t[0] for t in z["clinvar_list"]], sorted(t[0] for t in z["clinvar_list"]))
        self.assertEqual(sorted(t[2] for t in z["clinvar_list"]),
                         ["benign", "likely benign", "likely pathogenic", "pathogenic"])
        self.assertIn(f"chr1:1000 {self.ext['b1000']}>{self.ext['alt_p']}", [t[1] for t in z["clinvar_list"]])
        res = runner.run_all()
        self.assertEqual((res["rescored"], len(self.requests())), (0, 0))
        self.assertEqual((res["clinvar_without_model"], res["clinvar_earlier"]), (1, 3))
        # GUI number "from the saved progress" = all verdicts - new - earlier clear ones = z["done"]
        self.assertEqual(sum(res["verdicts"].values()) - res["rescored"] - res["clinvar_earlier"], z["done"])
        from openpyxl import load_workbook
        run = {r[0]: r[1] for r in load_workbook(res["excel"])["Run"].iter_rows(values_only=True)}
        self.assertEqual(run["DNA model skipped (ClinVar clear)"], 1)
        self.assertEqual(run["DNA model for ClinVar-clear variants"], "skipped in this run; 3 verdicts from an "
                                                                       "earlier run")
        r = self.lines_dict(res)
        r1000 = r[("chr1", 1000, self.ext["alt_p"])]
        self.assertEqual((r1000["Class"], r1000["Decided_by"]), ("pathogenic", "ClinVar"))
        self.assertIn(r1000["Verdict"], ("benign", "pathogenic"))            # verdict from the progress file
        self.assertNotIn("DNA model skipped", r1000["Note"] or "")
        self.assertIn("DNA model skipped (ClinVar clear)", r[("chr1", 2400, self.ext["alt_long"])]["Note"])

    def test_progress_form_055(self):
        """Test 11: the keys of the progress file are exactly those of 0.5.5; a header still fits."""
        runner = self.runner("alt55", vcf=self.vcf_k, clinvar=str(self.index))
        runner.precheck_result()
        sett = runner._settings_for_store({"model_file": "carbon-x-q8_0.gguf", "quant": "Q8_0"})
        self.assertEqual(set(sett), {"vcf", "vcf_sha256", "assembly", "window", "reasoning", "prompt",
                                      "control", "model_file", "quant"})
        runner.e.control = "shuffle"
        self.assertEqual(set(runner._settings_for_store({"model_file": "x", "quant": "y"})) - set(sett),
                         {"seed"})
        runner.e.control = ""
        key_str = f"3|0|chr1|170|{b(CHR1, 170)}|{self.ext['alt_vus']}|50"
        fpath = runner.file_path(".jsonl")
        fpath.parent.mkdir(parents=True, exist_ok=True)
        fpath.write_text(json.dumps({"record": "header", "program": "SeqVerdict 0.5.5", "settings": sett})
                        + "\n" + json.dumps({"record": "result", "key_str": key_str, "verdict": "benign",
                                             "p": 0.1, "reasoning": "", "raw_text": "", "note": [],
                                             "seconds": 0.1, "model_file": "carbon-x-q8_0.gguf", "quant": "Q8_0",
                                             "device": "CPU", "build": "b0-fake"}) + "\n", encoding="utf-8")
        z = runner.progress("C:\\SeqVerdict\\models\\carbon-x-q8_0.gguf")
        self.assertEqual((z["present"], z["fits"], z["done"], z["open_"]), (True, True, 1, 4))
        self.run_mode()
        res = runner.run_all()
        self.assertEqual(res["rescored"], 4)
        _, _, z_lines = self.excel(res["excel"])
        r170 = next(r for r in z_lines if r["POS"] == 170)
        self.assertEqual((r170["Verdict"], r170["Decided_by"]), ("benign", "DNA model"))  # from the old progress

    def test_control_run(self):
        """Test 11: control run swap with index and switch on: nothing skipped."""
        self.run_mode()
        runner = self.runner("swap-k", vcf=self.vcf_k, control="swap", clinvar=str(self.index))
        v = runner.precheck_result()
        self.assertEqual((v["to_score"], v["clinvar"]["skipped"]), (8, 0))
        res = runner.run_all()
        self.assertEqual(len(self.requests()), 8)
        wb, header, z = self.excel(res["excel"])
        self.assertEqual(header[11], "Control")
        r1000 = self.lines_dict(res)[("chr1", 1000, self.ext["alt_p"])]
        self.assertEqual(r1000["Class"], "pathogenic")                       # Class stays filled
        self.assertIn(r1000["Verdict"], ("benign", "pathogenic"))            # the model computed anyway

    def test_excel_columns_and_run(self):
        """Test 12: column order, number formats, types, new rows in the Run sheet, no formulas."""
        self.run_mode()
        runner = self.runner("excel", vcf=self.vcf_k, clinvar=str(self.index))
        res = runner.run_all()
        from openpyxl import load_workbook
        wb = load_workbook(res["excel"])
        ws = wb["Variants"]
        header = [c.value for c in next(ws.iter_rows(max_row=1))]
        self.assertEqual(header[10:], K.NEW_COLUMNS)
        self.assertEqual(header[:10], ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                                     "TUMOR"])
        columns_list = {name: i + 1 for i, name in enumerate(header)}
        self.assertEqual(ws.cell(row=2, column=columns_list["VAF"]).number_format, "0.0%")
        self.assertIsInstance(ws.cell(row=2, column=columns_list["VAF"]).value, float)
        self.assertIsInstance(ws.cell(row=2, column=columns_list["Depth"]).value, int)
        self.assertIsInstance(ws.cell(row=2, column=columns_list["ClinVar_Stars"]).value, int)
        self.assertIsInstance(ws.cell(row=2, column=columns_list["ClinVar_ID"]).value, int)
        pos_column = columns_list["POS"]
        lines_pos = {}
        for row_list in range(2, ws.max_row + 1):
            lines_pos.setdefault(ws.cell(row=row_list, column=pos_column).value, row_list)
        row2400 = lines_pos[2400]
        self.assertEqual(ws.cell(row=row2400, column=columns_list["ClinVar_ONC_Stars"]).value, 1)
        run = {z[0]: z[1] for z in wb["Run"].iter_rows(values_only=True)}
        md5 = hashlib.md5(Path(self.clinvar_vcf).read_bytes()).hexdigest()
        self.assertEqual(run["ClinVar"], f"clinvar_test.vcf.gz, file date 2026-12-01, md5 {md5}")
        self.assertEqual(run["ClinVar index"], f"built {datetime_text(run['ClinVar index'])} by "
                                               f"SeqVerdict {K.VERSION}; normalized with hg38.2bit: yes; "
                                               f"6 variants")
        self.assertIn("P/LP maps to likely pathogenic", run["ClinVar rule"])
        self.assertIn("not a SeqVerdict class", run["ClinVar rule"])
        self.assertEqual(run["DNA model for ClinVar-clear variants"], "skipped")
        self.assertEqual(run["ClinVar status: clear"], 4)
        self.assertEqual(run["ClinVar status: not clear: VUS"], 1)
        self.assertEqual(run["Class pathogenic"], 1)
        self.assertEqual(run["Class likely benign"], 1)
        self.assertEqual(run["DNA model skipped (ClinVar clear)"], 4)
        self.assertIn("first sample column TUMOR", run["VAF / Depth"])
        self.assertIn("not used for any decision", run["VAF / Depth"])
        self.assertIn("shortest left-aligned", run["Normalized_Variant"])
        self.assertTrue(run["ClinVar license"].startswith("ClinVar, NCBI"))
        self.assertEqual(run["Excel rows"], 11)
        self.assertNotIn("Verdict open", run)
        for sheet in wb.worksheets:
            for line in sheet.iter_rows(values_only=True):
                for val in line:
                    self.assertFalse(isinstance(val, str) and val.startswith("="))   # no formulas
        # control run: Control right after ALT_Allele
        self.run_mode()
        res_k = self.runner("excel-k", vcf=self.vcf_k, control="swap", clinvar=str(self.index)).run_all()
        header_k = next(load_workbook(res_k["excel"])["Variants"].iter_rows(values_only=True))
        self.assertEqual(header_k[10:12], ("ALT_Allele", "Control"))


def datetime_text(line):
    """"built <ISO> by …" -> <ISO> (for the comparison in the test)."""
    return re.match(r"built (\S+) by", line).group(1)


# -------------------------------------------------------------------------------------- 13: command line
class TestCommandLine(Base):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.vcf_k, cls.clinvar_vcf, cls.index, _ = build_fixtures(cls.tmp, cls.genome)

    def test_core_with_index(self):
        self.run_mode()
        out_dir = io.StringIO()
        with contextlib.redirect_stdout(out_dir):
            rc = K.main([self.vcf_k, "--genome-folder", str(self.genome), "--server", self.url,
                         "--window", "50", "--output-folder", str(self.tmp / "cli"),
                         "--device", "CPU", "--clinvar", str(self.index)])
        self.assertEqual(rc, 0)
        self.assertIn("ClinVar clinvar_test.vcf.gz, file date 2026-12-01", out_dir.getvalue())
        self.assertIn("DNA model skipped for 4 of 11 alleles", out_dir.getvalue())
        self.assertTrue((self.tmp / "cli" / "cv_k.carbon-x.xlsx").exists())

    def test_auto_without_data(self):
        from unittest import mock
        self.run_mode()
        out_dir = io.StringIO()
        with contextlib.redirect_stdout(out_dir), mock.patch.object(K, "program_folder", return_value=self.tmp / "empty"):
            rc = K.main([self.vcf_k, "--genome-folder", str(self.genome), "--server", self.url,
                         "--window", "50", "--output-folder", str(self.tmp / "cli-auto"),
                         "--clinvar", "auto"])
        self.assertEqual(rc, 0)
        self.assertIn("No ClinVar index found", out_dir.getvalue())
        self.assertTrue((self.tmp / "cli-auto" / "cv_k.carbon-x.xlsx").exists())

    def test_clinvar_stage(self):
        sources = self.tmp / "cli-sources"
        out_dir = io.StringIO()
        with contextlib.redirect_stdout(out_dir):
            rc = KC.main(["build", str(self.clinvar_vcf), "--sources", str(sources),
                          "--assembly", str(self.genome / "hg38.2bit")])
        self.assertEqual(rc, 0)
        self.assertIn("built", out_dir.getvalue())
        fpath = sources / "clinvar" / "2026-12-01" / "clinvar.sqlite"
        self.assertTrue(fpath.is_file())
        with contextlib.redirect_stdout(io.StringIO()) as out_dir:
            rc = KC.main(["status", "--sources", str(sources)])
        self.assertEqual(rc, 0)
        self.assertIn("2026-12-01", out_dir.getvalue())
        key_str = f"1-1000-{b(CHR1, 1000)}-{other(b(CHR1, 1000))}"
        out_dir = io.StringIO()
        with contextlib.redirect_stdout(out_dir):
            rc = KC.main(["query", "auto", key_str,
                          f"1-2400-{b(CHR1, 2400)}-{b(CHR1, 2400) + 'ACGT' * 30}",
                          "--sources", str(sources), "--assembly", str(self.genome / "hg38.2bit")])
        self.assertEqual(rc, 0, out_dir.getvalue())
        self.assertIn("status: clear", out_dir.getvalue())
        self.assertIn("class: pathogenic", out_dir.getvalue())
        self.assertIn("class: likely pathogenic", out_dir.getvalue())          # looked up normalised
        out_dir = io.StringIO()
        with contextlib.redirect_stdout(out_dir):
            rc = KC.main(["query", "auto", "1-555-A-C", "--sources", str(sources)])
        self.assertEqual(rc, 0)
        self.assertIn("not in ClinVar", out_dir.getvalue())
        with contextlib.redirect_stdout(io.StringIO()):
            rc = KC.main(["query", "auto", "1-1000", "--sources", str(sources)])
        self.assertEqual(rc, 1)                                           # invalid key


# ---------------------------------------------------------------------------------------- 14: measurement
@testdata_only
class TestMeasurement(unittest.TestCase):
    def test_build_time_and_extra_time(self):
        """Test 14: only report, no hard limit."""
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            t0 = time.perf_counter()
            fpath = KC.build_index(EXTRACT, t / "sources", fresh=True)
            build_time = time.perf_counter() - t0
            rng = random.Random(20261206)
            seq = "".join(rng.choice("ACGT") for _ in range(60000))
            write_2bit(t / "hg38.2bit", {"chr1": seq})
            lines = [f"chr1\t{i + 1}\t.\t{seq[i]}\t{other(seq[i])}\t50\tPASS\tDP=30\tGT\t0/1"
                      for i in range(50000)]
            vcf = write_vcf(t / "measurement.vcf", HEADER38, lines)
            t0 = time.perf_counter()
            K.Run(K.Settings(vcf=vcf, genome_folder=str(t), window=50), report=lambda s: None).precheck_result()
            without = time.perf_counter() - t0
            t0 = time.perf_counter()
            K.Run(K.Settings(vcf=vcf, genome_folder=str(t), window=50, clinvar=str(fpath)),
                   report=lambda s: None).precheck_result()
            with_ = time.perf_counter() - t0
            per = (with_ - without) / 50000 * 1e6
            print(f"\nMeasurement 14: index build of the extract (26981 variants): {build_time:.2f} s; "
                  f"pre-check on 50000 SNV lines: {without:.2f} s without index, {with_:.2f} s with index "
                  f"(extra time {per:.2f} µs per allele)", flush=True)
            self.assertGreater(per, 0)


class TestAdoptionV1G(unittest.TestCase):
    """V1-G: "Use a file…" (adopt_file), state per version (versions()), two hardening fixes."""
    LINE = clinvar_line("1", 100, 900001, "A", "C", "CLNSIG=Pathogenic;CLNREVSTAT=practice_guideline")

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.sources = self.tmp / "sources"
        (self.tmp / "dl").mkdir()

    def tearDown(self):
        self._tmp.cleanup()

    def file_path(self, name="clinvar_20261201 (1).vcf.gz", header=HEADER_CLINVAR):
        return Path(write_gz(self.tmp / "dl" / name, header + self.LINE + "\n"))

    def test_adoption_and_versions(self):
        source = self.file_path()
        fpath = KC.adopt_file(source, self.sources)
        target_path = self.sources / "clinvar" / "2026-12-01"
        self.assertEqual(fpath, target_path / "clinvar.sqlite")
        self.assertEqual((target_path / "clinvar_20261201.vcf.gz").read_bytes(), source.read_bytes())   # NCBI-Name
        self.assertEqual(sorted(p.name for p in target_path.iterdir()), ["clinvar.sqlite", "clinvar_20261201.vcf.gz"])
        (v,) = KC.versions(self.sources)
        self.assertEqual((v["version"], v["valid"], v["gz"], v["part"]),
                         ("2026-12-01", True, str(target_path / "clinvar_20261201.vcf.gz"), False))
        self.assertEqual(v["bytes"], sum(p.stat().st_size for p in target_path.iterdir()))
        mtime = fpath.stat().st_mtime_ns
        self.assertEqual(KC.adopt_file(target_path / "clinvar_20261201.vcf.gz", self.sources), fpath)  # same file
        self.assertEqual(fpath.stat().st_mtime_ns, mtime)                                         # not rebuilt
        # leftover download of a newer week and finished file without index
        (self.sources / "clinvar" / "2026-12-15").mkdir()
        (self.sources / "clinvar" / "2026-12-15" / "clinvar_20261215.vcf.gz.part").write_bytes(b"x")
        (self.sources / "clinvar" / "2026-12-08").mkdir()
        (self.sources / "clinvar" / "2026-12-08" / "clinvar_20261208.vcf.gz").write_bytes(b"y")
        vs = {v["version"]: (v["valid"], bool(v["gz"]), v["part"]) for v in KC.versions(self.sources)}
        self.assertEqual(vs, {"2026-12-15": (False, False, True), "2026-12-08": (False, True, False),
                              "2026-12-01": (True, True, False)})
        self.assertEqual([v["version"] for v in KC.versions(self.sources)], ["2026-12-15", "2026-12-08", "2026-12-01"])

    def test_patient_vcf_is_not_copied(self):
        patient = Path(write_vcf(self.tmp / "dl" / "patient.vcf.gz", HEADER38, ["chr1\t5\t.\tA\tC\t50\tPASS\t.\tGT\t0/1"],
                                    gz=True))
        with self.assertRaisesRegex(KC.ClinVarIndexError, "patient.vcf.gz: not a ClinVar VCF for GRCh38"):
            KC.adopt_file(patient, self.sources)
        with self.assertRaisesRegex(KC.ClinVarIndexError, "not a ClinVar VCF"):
            KC.adopt_file(self.tmp / "dl" / "patient.vcf.gz", self.sources)
        (self.tmp / "dl" / "none.vcf.gz").write_bytes(b"no gzip")
        with self.assertRaisesRegex(KC.ClinVarIndexError, "none.vcf.gz: not a ClinVar VCF"):
            KC.adopt_file(self.tmp / "dl" / "none.vcf.gz", self.sources)
        self.assertFalse((self.sources / "clinvar").exists())

    def test_broken_file(self):
        full = self.file_path().read_bytes()
        short = self.tmp / "dl" / "clinvar_short.vcf.gz"
        short.write_bytes(full[:-12])                         # end (CRC + length) missing
        with self.assertRaisesRegex(KC.ClinVarIndexError, "damaged or incomplete"):
            KC.adopt_file(short, self.sources)
        folder = self.sources / "clinvar" / "2026-12-01"
        self.assertEqual(sorted(p.name for p in folder.iterdir()), ["clinvar_20261201.vcf.gz"])   # no half-built index

    def test_filedate_no_path(self):
        bad = self.file_path("clinvar_bad.vcf.gz", HEADER_CLINVAR.replace("fileDate=2026-12-01", "fileDate=../../x"))
        with self.assertRaisesRegex(KC.ClinVarIndexError, "unexpected ##fileDate"):
            KC.adopt_file(bad, self.sources)
        with self.assertRaisesRegex(KC.ClinVarIndexError, "unexpected ##fileDate"):
            KC.build_index(bad, self.sources)
        self.assertFalse(self.sources.exists())

    def test_disk_full_and_copy_error(self):
        """Review V1-G: SQLite errors in the build and OSError while copying become ClinVarIndexError (no leftovers)."""
        from unittest import mock
        source = self.file_path()
        real = sqlite3.connect

        def full(fpath, *a, **kw):
            con = real(fpath, *a, **kw)
            con.execute("PRAGMA max_page_count=1")          # like a full disk: every write fails
            return con
        with mock.patch.object(KC.sqlite3, "connect", full):
            with self.assertRaisesRegex(KC.ClinVarIndexError, r"search index could not be written \(.*full.*\); check "
                                                        r"the free disk space"):
                KC.adopt_file(source, self.sources)
        folder = self.sources / "clinvar" / "2026-12-01"
        self.assertEqual(sorted(p.name for p in folder.iterdir()), ["clinvar_20261201.vcf.gz"])   # no .tmp
        KC.delete_version(self.sources, "2026-12-01")
        with mock.patch.object(L, "_copy", side_effect=OSError(5, "Input/output error")):
            with self.assertRaisesRegex(KC.ClinVarIndexError, r"could not be copied \(Input/output error\); nothing was "
                                                        r"changed"):
                KC.adopt_file(source, self.sources)
        self.assertEqual(list(folder.iterdir()), [])

    def test_rest_of_hard_abort(self):
        """A build killed hard (program closed) left clinvar.sqlite.tmp with tables: a new build works."""
        folder = self.sources / "clinvar" / "2026-12-01"
        folder.mkdir(parents=True)
        con = sqlite3.connect(folder / "clinvar.sqlite.tmp")
        con.execute("CREATE TABLE meta(name TEXT PRIMARY KEY, value TEXT)")
        con.commit()
        con.close()
        fpath = KC.build_index(self.file_path(), self.sources)
        self.assertTrue(fpath.is_file() and not (folder / "clinvar.sqlite.tmp").exists())


if __name__ == "__main__":
    unittest.main()
