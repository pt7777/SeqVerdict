#!/usr/bin/env python3
"""Tests for the MANE stage of SeqVerdict (mane_stage.py: the MANE columns and the gene list).

Call: python test_mane_stage.py -v

Synthetic data by default: the mini genome + mini MANE of test_mane.py (ManeFixture) and
the fake-server base class of test_core.py / test_clinvar_stage.py. Real-data tests run
when genome/hg38.2bit and mane/ exist (like test_mane.py); skipped otherwise.
"""
from __future__ import annotations

import gzip
import io
import sys
import tempfile
import unittest
import unittest.mock
from contextlib import contextmanager, redirect_stderr, redirect_stdout
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import seqverdict_core as K          # noqa: E402
import mane_stage as MS               # noqa: E402
import clinvar_stage as KC            # noqa: E402
import fake_server as E               # noqa: E402
import mane as M                      # noqa: E402
from test_mane import ManeFixture, write_gz                     # noqa: E402
from test_core import write_2bit, write_vcf, HEADER38, GEN19, b, other   # noqa: E402

# candidate roots for the real data (like test_mane.py)
_CANDIDATE_ROOTS = [HERE.parent.parent, HERE.parent]
REAL_GENOME = None
REAL_MANE_DIR = None
for _root in _CANDIDATE_ROOTS:
    _g = _root / "genome" / "hg38.2bit"
    _m = _root / "mane"
    if _g.is_file() and (_m / "MANE.GRCh38.v1.5.ensembl_genomic.gff.gz").is_file():
        REAL_GENOME, REAL_MANE_DIR = _g, _m
        break
REAL_DATA_REASON = ("real hg38.2bit / MANE files missing in either "
                     + " or ".join(str(r) for r in _CANDIDATE_ROOTS))
realdata_only = unittest.skipUnless(REAL_GENOME is not None, REAL_DATA_REASON)

HEADER_CLINVAR = ("##fileformat=VCFv4.1\n##fileDate=2026-12-01\n##source=ClinVar\n##reference=GRCh38\n"
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

GENE_LIST_TEXT = "# comment line\nTESTP\n\ntestp  # duplicate in other case\nTESTM\nNOTAGENE\n"
GENE_LIST_BOM = "\ufeffTESTP\nTESTM\n"


class StageBase(unittest.TestCase):
    """ManeFixture-based stage tests (no fake server, no run): one mini genome + MANE
    folder per class, the Stage is built per test with its own gene list."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmp.name)
        cls.fx = ManeFixture(cls.tmp)          # mini.2bit + mane/ + db in fx.db
        cls.genome_folder = cls.tmp / "genome"
        cls.genome_folder.mkdir()
        write_2bit(cls.genome_folder / "hg38.2bit", {"chr1": "".join(cls.fx.seq)})
        write_2bit(cls.genome_folder / "hg19.2bit", {"chr1": GEN19["chr1"]})

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def gene_list(self, text) -> str:
        p = self.tmp / f"list_{len(text)}_{abs(hash(text)) % 10000}.txt"
        p.write_text(text, encoding="utf-8")
        return str(p)

    def stage(self, **kw) -> MS.Stage:
        kw.setdefault("mane_dir", self.fx.mane_dir)
        kw.setdefault("genome_folder", self.genome_folder)
        kw.setdefault("assembly", "hg38")
        st = MS.Stage(**kw)
        self.addCleanup(st.close)
        return st

    def allele(self, chrom, pos, ref, alt) -> K.Allele:
        with K.TwoBit(self.genome_folder / "hg38.2bit") as zb:
            a = K.Allele(1, 0, [chrom, str(pos), ".", ref, alt, "50", "PASS", "DP=10", "GT", "0/1"],
                         chrom, pos, ref, alt, alt, True, [])
            K.prepare(a, zb, "hg38")
            return a

    def values(self, chrom, pos, ref, alt, cv=None, stage=None):
        """for_allele() of the allele, with a fresh TwoBit like the run."""
        stage = stage or self.stage()
        self.addCleanup(stage.close)
        with K.TwoBit(self.genome_folder / "hg38.2bit") as zb:
            a = self.allele(chrom, pos, ref, alt)
            return stage.for_allele(a, zb, "hg38", cv)


class TestTranscriptChoice(StageBase):
    """Transcript choice and the value columns: MANE Select first, far-away entries hidden
    unless nothing else remains, joined with "; ", empty values as "-", all-empty column empty."""

    def test_missense_plus_strand(self):
        # exon 1 of TESTP (plus strand), CDS from 601: a missense at 700
        seq = self.fx.seq
        r = self.values("chr1", 700, seq[699], other(seq[699]))
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["gene"], "TESTP")
        self.assertEqual(r["transcript"], "ENST00000000001.1")
        self.assertEqual(r["refseq"], "NM_000001.1")
        self.assertEqual(r["consequence"], "missense_variant")
        self.assertEqual(r["hgvsc"], "c.100T>A")
        self.assertEqual(r["hgvsp"], "p.Tyr34Asn")

    def test_no_transcript_values(self):
        # no transcript within 5000 bp (annotate returns nothing, like for a position
        # more than 5000 bp away from every transcript): all eight columns have their
        # exact values, like in the Excel sheet
        seq = self.fx.seq
        stage = self.stage()
        with unittest.mock.patch.object(M, "annotate", lambda *a: []):
            r = self.values("chr1", 460, seq[459], other(seq[459]), stage=stage)
        self.assertEqual(r["status"], "no MANE transcript within 5000 bp")
        self.assertIsNone(r["gene"])
        self.assertIsNone(r["transcript"])
        self.assertIsNone(r["refseq"])
        self.assertIsNone(r["consequence"])
        self.assertIsNone(r["hgvsc"])
        self.assertIsNone(r["hgvsp"])
        self.assertIsNone(r["gene_list"])        # no gene list given

    def test_far_away_transcripts_shown(self):
        # position 200: only far-away entries of TESTM/TESTP/TESTS (within 5000 bp), none
        # would remain when they were dropped -> all are shown, sorted by gene
        r = self.values("chr1", 200, b(self.fx.seq, 200), other(b(self.fx.seq, 200)))
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["gene"], "TESTM; TESTP; TESTS")
        self.assertEqual(r["consequence"], "downstream_gene_variant; upstream_gene_variant; "
                                           "upstream_gene_variant")
        self.assertIsNone(r["hgvsc"])        # all-empty column stays empty
        self.assertIsNone(r["hgvsp"])

    def test_near_beats_far(self):
        # position 7505 is inside SPLITPLUS exon 2 (7501-7700) and within 5000 bp of the
        # far-away transcripts of TESTE/TESTS/TESTX/TESTZ: only the near one is shown
        seq = self.fx.seq
        r = self.values("chr1", 7505, b(seq, 7505), other(b(seq, 7505)))
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["gene"], "TESTY")
        self.assertEqual(r["transcript"], "ENST00000000005.1")
        self.assertEqual(r["consequence"], "3_prime_UTR_variant")

    def test_minus_strand(self):
        seq = self.fx.seq
        r = self.values("chr1", 2500, seq[2499], other(seq[2499]))     # TESTM exon 1 (genomic order)
        self.assertEqual(r["gene"], "TESTM")
        self.assertEqual(r["transcript"], "ENST00000000002.1")
        self.assertEqual(r["refseq"], "NM_000002.1")

    def test_insertion_values(self):
        seq = self.fx.seq
        r = self.values("chr1", 800, b(seq, 800), b(seq, 800) + "GGG")   # insertion in exon
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["gene"], "TESTP")
        self.assertEqual(r["consequence"], "protein_altering_variant")
        self.assertEqual(r["hgvsc"], "c.200_201insGGG")

    def test_deletion_values(self):
        seq = self.fx.seq
        r = self.values("chr1", 800, "".join(seq[799:803]).upper(), b(seq, 800))     # 3 bp deletion
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["consequence"], "inframe_deletion")
        self.assertEqual(r["hgvsc"], "c.201_203del")

    def test_not_scorable(self):
        a = K.Allele(1, 0, ["chr1", "1000", ".", "A", "<DEL>", "50", "PASS", "SVTYPE=DEL", "GT", "0/1"],
                     "chr1", 1000, "A", "<DEL>", "<DEL>", False, [], cause="symbolic allele")
        stage = self.stage()
        r = stage.for_allele(a, None, "hg38")
        self.assertEqual(r["status"], "not looked up: allele not usable")
        self.assertEqual(r["gene"], None)
        self.assertEqual(r["gene_list"], None)

    def test_not_scorable_matches_clinvar(self):
        # the not-usable status is the same text as ClinVar_Status of this allele
        a = K.Allele(1, 0, ["chr1", "1000", ".", "A", "<DEL>", "50", "PASS", "SVTYPE=DEL", "GT", "0/1"],
                     "chr1", 1000, "A", "<DEL>", "<DEL>", False, [], cause="symbolic allele")
        stage = self.stage()
        r = stage.for_allele(a, None, "hg38")
        cv = KC.for_allele(None, a, None, "hg38")
        self.assertEqual(r["status"], cv["status"])

    def test_ref_mismatch(self):
        with K.TwoBit(self.genome_folder / "hg38.2bit") as zb:
            a = K.Allele(1, 0, ["chr1", "700", ".", "A", "C", "50", "PASS", "DP=10", "GT", "0/1"],
                         "chr1", 700, "A", "C", "C", True, [])
            K.prepare(a, zb, "hg38")
            stage = self.stage()
            r = stage.for_allele(a, zb, "hg38")
            self.assertEqual(r["status"], "not looked up: REF does not match the genome")

    def test_hg19(self):
        stage = self.stage(assembly="hg19", gene_list=self.gene_list(GENE_LIST_TEXT))
        with K.TwoBit(self.genome_folder / "hg19.2bit") as zb:
            a = K.Allele(1, 0, ["chr1", "1000", ".", b(GEN19["chr1"], 1000), other(b(GEN19["chr1"], 1000)),
                                "50", "PASS", "DP=10", "GT", "0/1"],
                         "chr1", 1000, b(GEN19["chr1"], 1000), other(b(GEN19["chr1"], 1000)),
                         other(b(GEN19["chr1"], 1000)), True, [])
            K.prepare(a, zb, "hg19")
            r = stage.for_allele(a, zb, "hg19")
            self.assertEqual(r["status"], "not looked up: genome hg19 (MANE data are GRCh38)")
            self.assertIsNone(r["gene"])
            self.assertIsNone(r["gene_list"])

    def test_annotated_once_per_allele(self):
        # the same allele twice (like a control run with several windows): annotate runs once
        stage = self.stage()
        calls = {"n": 0}
        real = M.annotate

        def counting(db, genome, chrom, pos, ref, alt):
            calls["n"] += 1
            return real(db, genome, chrom, pos, ref, alt)

        with unittest.mock.patch.object(M, "annotate", counting):
            r1 = self.values("chr1", 700, b(self.fx.seq, 700), other(b(self.fx.seq, 700)), stage=stage)
            r2 = self.values("chr1", 700, b(self.fx.seq, 700), other(b(self.fx.seq, 700)), stage=stage)
        self.assertEqual(calls["n"], 1)
        self.assertEqual(r1, r2)


class TestManeFolder(StageBase):
    """MANE folder handling: auto detection (patched program folder, so the tests do not
    depend on the folder the tests run from), cache fallback, errors."""

    def program_root(self, with_mane: bool) -> Path:
        """Temporary program folder: empty, or with mane/ holding the fixture MANE files."""
        root = self.tmp / f"root_{with_mane}_{abs(id(self)) % 10000}"
        root.mkdir(exist_ok=True)
        if with_mane:
            for name in (MS.GFF_NAME, MS.SUMMARY_NAME):
                (root / "mane").mkdir(exist_ok=True)
                (root / "mane" / name).write_bytes((self.fx.mane_dir / name).read_bytes())
        return root

    def test_auto_without_data(self):
        with unittest.mock.patch.object(K, "program_folder", lambda: self.program_root(False)):
            self.assertEqual(MS.auto_mane_dir(), "")

    def test_auto_with_data(self):
        root = self.program_root(True)
        with unittest.mock.patch.object(K, "program_folder", lambda: root):
            self.assertEqual(MS.auto_mane_dir(), str(root / "mane"))

    def test_is_mane_dir(self):
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            self.assertFalse(MS.is_mane_dir(tmp))
            write_gz(tmp / MS.GFF_NAME, "##gff-version 3\n")
            self.assertFalse(MS.is_mane_dir(tmp))
            write_gz(tmp / MS.SUMMARY_NAME, "header\n")
            self.assertTrue(MS.is_mane_dir(tmp))

    def test_open_stage_not_a_mane_folder(self):
        with tempfile.TemporaryDirectory() as t:
            with self.assertRaises(K.CoreError) as cm:
                MS.open_stage(Path(t), Path(t), "hg38")
            self.assertEqual(str(cm.exception),
                             f"not a MANE folder (expects {MS.GFF_NAME} and {MS.SUMMARY_NAME}): {t}")

    def test_cache_not_writable(self):
        # the cache folder <mane>/cache cannot be created (a file of that name blocks it):
        # the stage falls back to loading without a cache
        blocked = self.tmp / "mane_blocked"
        blocked.mkdir()
        for name in (MS.GFF_NAME, MS.SUMMARY_NAME):
            (blocked / name).write_bytes((self.fx.mane_dir / name).read_bytes())
        (blocked / "cache").write_text("a file, not a folder")
        stage = MS.Stage(blocked, self.genome_folder, "hg38")
        self.addCleanup(stage.close)
        self.assertIsNotNone(stage.db)      # loaded without a cache


    def test_damaged_files(self):
        # an interrupted download or a disk error: a message instead of a crash
        folder = self.tmp / "mane_damaged"
        folder.mkdir()
        good = {name: (self.fx.mane_dir / name).read_bytes() for name in (MS.GFF_NAME, MS.SUMMARY_NAME)}
        for name, data in good.items():
            half = len(data) // 2
            for damaged in (data[:half], data[:half] + bytes([data[half] ^ 0xff]) + data[half + 1:], b"x" * 100):
                for n, d in good.items():
                    (folder / n).write_bytes(damaged if n == name else d)
                with self.assertRaises(MS.ManeStageError) as cm:
                    MS.open_stage(folder, self.genome_folder, "hg38")
                self.assertIn("MANE data cannot be read", str(cm.exception))

    def test_remove_cache(self):
        # "Delete" in the download window (0.5.10): only the own cache files go, foreign files stay
        folder = self.tmp / "mane_to_delete"
        folder.mkdir()
        for name in (MS.GFF_NAME, MS.SUMMARY_NAME):
            (folder / name).write_bytes((self.fx.mane_dir / name).read_bytes())
        self.assertEqual(MS.remove_cache(folder), 0)                # no cache yet
        MS.Stage(folder, self.genome_folder, "hg38").close()
        size = sum(p.stat().st_size for p in (folder / "cache").iterdir())
        self.assertGreater(size, 0)
        foreign = folder / "cache" / "note.txt"
        foreign.write_text("x")
        self.assertEqual(MS.remove_cache(folder), size)
        self.assertEqual([p.name for p in (folder / "cache").iterdir()], ["note.txt"])
        foreign.unlink()
        MS.Stage(folder, self.genome_folder, "hg38").close()
        self.assertGreater(MS.remove_cache(folder), 0)
        self.assertEqual(sorted(p.name for p in folder.iterdir()), sorted([MS.GFF_NAME, MS.SUMMARY_NAME]))


class TestGeneList(StageBase):
    """Gene list parsing and validation: comments, blank lines, duplicates, case-insensitive
    match, BOM, not-found symbols, errors."""

    def test_parse(self):
        p = self.gene_list(GENE_LIST_TEXT)
        self.assertEqual(MS.read_gene_list(p), ["TESTP", "testp", "TESTM", "NOTAGENE"])
        p2 = self.gene_list(GENE_LIST_BOM)
        self.assertEqual(MS.read_gene_list(p2), ["TESTP", "TESTM"])     # BOM swallowed

    def test_utf16_from_excel(self):
        # "Unicode Text" of Excel: UTF-16 with a byte order mark and CRLF (0.5.10)
        for codec, bom in (("utf-16-le", b"\xff\xfe"), ("utf-16-be", b"\xfe\xff")):
            p = self.tmp / f"{codec}.txt"
            p.write_bytes(bom + "# comment \u00e4\r\nTESTP\r\nTESTM\r\n".encode(codec))
            self.assertEqual(MS.read_gene_list(p), ["TESTP", "TESTM"], codec)

    def test_too_large_file_error(self):
        # a VCF or genome chosen by mistake is refused before it is read
        p = self.tmp / "large.txt"
        p.write_bytes(b"TESTP\n" * (MS.LIST_MAX_BYTES // 6 + 1))
        with self.assertRaises(MS.ManeStageError) as cm:
            MS.read_gene_list(p)
        self.assertEqual(str(cm.exception), f"gene list is too large (over 1000 kB): {p}")

    def test_stage_symbols(self):
        stage = self.stage(gene_list=self.gene_list(GENE_LIST_TEXT))
        self.assertEqual(stage.symbols, ["TESTP", "testp", "TESTM", "NOTAGENE"])
        self.assertEqual(stage.found, {"TESTP", "TESTM"})      # testp -> TESTP, once
        self.assertEqual(stage.not_found, ["NOTAGENE"])

    def test_case_insensitive(self):
        stage = self.stage(gene_list=self.gene_list("testm\n"))
        self.assertEqual(stage.found, {"TESTM"})
        self.assertEqual(stage.not_found, [])

    def test_no_symbol_found_error(self):
        with self.assertRaises(MS.ManeStageError) as cm:
            self.stage(gene_list=self.gene_list("NOTAGENE\nNOTAGENE2\n"))
        self.assertEqual(str(cm.exception), "no symbol of the gene list was found in MANE: NOTAGENE; NOTAGENE2")

    def test_empty_gene_list_error(self):
        # only comments and blank lines: not a single symbol
        with self.assertRaises(MS.ManeStageError) as cm:
            self.stage(gene_list=self.gene_list("# only a comment\n\n   \n"))
        name = Path(self.gene_list("# only a comment\n\n   \n")).name
        self.assertEqual(str(cm.exception), f"gene list contains no gene symbol: {name}")

    def test_missing_file_error(self):
        # the gene list is read before the genome is opened, so nothing stays open
        missing = str(self.tmp / "does-not-exist.txt")
        with unittest.mock.patch.object(M, "_CachedTwoBit") as genome:
            with self.assertRaises(MS.ManeStageError) as cm:
                self.stage(gene_list=missing)
        self.assertEqual(str(cm.exception), f"gene list not found: {missing}")
        genome.assert_not_called()

    def test_unreadable_file_error(self):
        p = self.tmp / "broken.txt"
        p.write_bytes(b"\xff\xfe\x00\xdc\xd1\x07\x12")
        with self.assertRaises(MS.ManeStageError) as cm:
            self.stage(gene_list=str(p))
        self.assertTrue(str(cm.exception).startswith(f"gene list cannot be read: {p} ("))

    def test_not_a_gene_list_folder(self):
        # gene list given, but the MANE folder is empty (not a MANE folder)
        with self.assertRaises(MS.ManeStageError) as cm:
            self.stage(mane_dir=self.tmp, gene_list=self.gene_list("TESTP\n"))
        self.assertIn("not a MANE folder", str(cm.exception))

    def test_missing_file_via_open_stage(self):
        # open_stage: same error for a missing gene list
        missing = str(self.tmp / "does-not-exist.txt")
        with self.assertRaises(MS.ManeStageError) as cm:
            MS.open_stage(self.fx.mane_dir, self.genome_folder, "hg38", gene_list=missing)
        self.assertEqual(str(cm.exception), f"gene list not found: {missing}")


class TestRegion(StageBase):
    """Gene list region: exons of the listed genes widened by gene_pad, on both strands,
    with the exact pad edges, insertions at the edge, deletions reaching in, pad 0."""

    def stage_list(self, pad=50, symbols="TESTP\nTESTM\n"):
        return self.stage(gene_list=self.gene_list(symbols), gene_pad=pad)

    def test_inside_exon(self):
        st = self.stage_list()
        self.assertTrue(st.region_of("chr1", 700, "C", "T"))
        self.assertTrue(st.region_of("chr1", 2500, "C", "T"))          # TESTM exon (minus strand)

    def test_pad_edges_plus_strand(self):
        # TESTP exon 1 is 501-900, pad 50: region 451-950. exon 2: 1101-1600 -> 1051-1650
        st = self.stage_list()
        self.assertFalse(st.region_of("chr1", 450, "C", "T"))          # one base before
        self.assertTrue(st.region_of("chr1", 451, "C", "T"))           # first pad base
        self.assertTrue(st.region_of("chr1", 950, "C", "T"))           # last pad base
        self.assertFalse(st.region_of("chr1", 951, "C", "T"))          # one after (intron)
        self.assertTrue(st.region_of("chr1", 1051, "C", "T"))         # first pad base of exon 2

    def test_pad_edges_minus_strand(self):
        # TESTM exons 2001-2500 and 2701-3200, pad 50: regions 1951-2550 and 2651-3250
        st = self.stage_list()
        self.assertFalse(st.region_of("chr1", 1950, "C", "T"))
        self.assertTrue(st.region_of("chr1", 1951, "C", "T"))
        self.assertTrue(st.region_of("chr1", 2550, "C", "T"))
        self.assertFalse(st.region_of("chr1", 2551, "C", "T"))
        self.assertTrue(st.region_of("chr1", 2651, "C", "T"))
        self.assertTrue(st.region_of("chr1", 3250, "C", "T"))
        self.assertFalse(st.region_of("chr1", 3251, "C", "T"))

    def test_pad_0(self):
        # only the exons themselves; the intron (901-1100 for TESTP) is outside
        st = self.stage_list(pad=0)
        self.assertTrue(st.region_of("chr1", 501, "C", "T"))
        self.assertTrue(st.region_of("chr1", 900, "C", "T"))
        self.assertFalse(st.region_of("chr1", 901, "C", "T"))
        self.assertFalse(st.region_of("chr1", 500, "C", "T"))

    def test_insertion_at_edge(self):
        # insertion at the pad edge: bases pos and pos+1 must be in the region
        st = self.stage_list(pad=50)                     # region 451-950
        # anchor rule: ref C, alt CGG -> start = pos+1 (first bases equal), end < start -> pos, pos+1
        self.assertTrue(st.region_of("chr1", 949, "C", "CGG"))     # bases 949+950 inside
        self.assertFalse(st.region_of("chr1", 951, "C", "CGG"))   # bases 951+952 outside
        self.assertTrue(st.region_of("chr1", 450, "C", "CGG"))     # bases 451 inside
        self.assertFalse(st.region_of("chr1", 449, "C", "CGG"))    # bases 449+450 outside

    def test_insertion_between_pads(self):
        st = self.stage_list(pad=50)
        # between the two TESTP exon regions (950 and 1051): an insertion at 1000 covers
        # bases 1000+1001, both outside
        self.assertFalse(st.region_of("chr1", 1000, "C", "CGG"))

    def test_deletion_reaching_in(self):
        st = self.stage_list(pad=50)                     # region 451-950
        # deletion 400-460 (pos 400, ref 61 bp): reaches into the region with its end
        self.assertTrue(st.region_of("chr1", 400, "C" * 61, "C"))
        # deletion entirely before the region: 380-440 outside
        self.assertFalse(st.region_of("chr1", 380, "C" * 61, "C"))
        # deletion starting inside: 460-469 inside since 460 <= 950
        self.assertTrue(st.region_of("chr1", 460, "C" * 10, "C"))

    def test_mnv(self):
        st = self.stage_list(pad=50)
        # ref and alt of equal length: start = pos+1 (first bases equal after normalize);
        # here unnormalized input: ref AC alt GT -> start = pos (first bases differ)
        self.assertTrue(st.region_of("chr1", 450, "AC", "GT"))       # bases 450+451, 451 inside
        self.assertFalse(st.region_of("chr1", 449, "AC", "GT"))      # bases 449+450 outside

    def test_gene_list_value_in_scope(self):
        st = self.stage_list()
        r = self.values("chr1", 700, self.fx.seq[699], other(self.fx.seq[699]), stage=st)
        self.assertEqual(r["gene_list"], "in scope")

    def test_gene_list_value_outside(self):
        st = self.stage(gene_list=self.gene_list("TESTE\n"))
        r = self.values("chr1", 9400, b(self.fx.seq, 9400), other(b(self.fx.seq, 9400)), stage=st)
        self.assertEqual(r["gene_list"], "outside")

    def test_gene_list_value_known_position(self):
        st = self.stage(gene_list=self.gene_list("TESTE\n"))
        cv = {"gene": "TESTE", "germline": "Pathogenic"}
        r = self.values("chr1", 9400, b(self.fx.seq, 9400), other(b(self.fx.seq, 9400)), cv=cv, stage=st)
        self.assertEqual(r["gene_list"], "in scope (known position)")

    def test_no_gene_list_no_value(self):
        st = self.stage()                                       # without a gene list
        r = self.values("chr1", 700, self.fx.seq[699], other(self.fx.seq[699]), stage=st)
        self.assertIsNone(r["gene_list"])


class TestKnownPosition(unittest.TestCase):
    """Known-position rule on the clinvar dict: germline P/LP, ONC, SCI Tier I and II,
    not Tier III, gene not listed. Pure function tests, no genome needed."""

    def cv(self, gene, germline="", onc="", sci=""):
        return {"gene": gene, "germline": germline, "onc": onc, "sci": sci}

    def test_germline(self):
        genes = {"GENA"}
        self.assertTrue(MS._known_position(self.cv("GENA", germline="Pathogenic"), genes))
        self.assertTrue(MS._known_position(self.cv("GENA", germline="Likely pathogenic"), genes))
        self.assertTrue(MS._known_position(self.cv("GENA", germline="Pathogenic/Likely pathogenic"), genes))
        self.assertTrue(MS._known_position(self.cv("GENA", germline="Pathogenic; Uncertain significance"), genes))
        self.assertTrue(MS._known_position(self.cv("GENA", germline="Pathogenic|Likely pathogenic"), genes))
        self.assertFalse(MS._known_position(self.cv("GENA", germline="Uncertain significance"), genes))
        self.assertFalse(MS._known_position(self.cv("GENA", germline="Benign"), genes))

    def test_onc(self):
        genes = {"GENA"}
        self.assertTrue(MS._known_position(self.cv("GENA", onc="Oncogenic"), genes))
        self.assertTrue(MS._known_position(self.cv("GENA", onc="Likely oncogenic"), genes))
        self.assertFalse(MS._known_position(self.cv("GENA", onc="Unknown significance"), genes))

    def test_sci_tiers(self):
        genes = {"GENA"}
        self.assertTrue(MS._known_position(self.cv("GENA", sci="Tier I - strong"), genes))
        self.assertTrue(MS._known_position(self.cv("GENA", sci="Tier II - potential"), genes))
        self.assertFalse(MS._known_position(self.cv("GENA", sci="Tier III - unknown"), genes))
        self.assertFalse(MS._known_position(self.cv("GENA", sci="Tier IIII"), genes))
        self.assertFalse(MS._known_position(self.cv("GENA", sci="Tier X"), genes))

    def test_gene_not_listed(self):
        genes = {"GENA"}
        self.assertFalse(MS._known_position(self.cv("GENB", germline="Pathogenic"), genes))
        # several genes, one of them listed -> known
        self.assertTrue(MS._known_position(self.cv("GENB, GENA", germline="Pathogenic"), genes))
        self.assertTrue(MS._known_position(self.cv("GENA, GENB", germline="Pathogenic"), genes))
        self.assertFalse(MS._known_position(self.cv("", germline="Pathogenic"), genes))
        self.assertFalse(MS._known_position(None, genes))


class TestAnnotationError(StageBase):
    """MANE_Status "annotation error" when a shown transcript has consequence ==
    ["annotation_error"]: the six value columns are filled exactly like for "annotated"."""

    def error_annotation(self):
        return M.Annotation(gene="TESTP", hgnc_id="HGNC:1", transcript="ENST00000000001.1",
                            refseq="NM_000001.1", mane_status="MANE_Select",
                            consequence=["annotation_error"], hgvsc="", hgvsp="",
                            protein_start=None, protein_end=None, amino_acids="",
                            exon="", intron="", splice_distance=None)

    def test_annotation_error(self):
        stage = self.stage()
        calls = {"n": 0}

        def broken(db, genome, chrom, pos, ref, alt):
            calls["n"] += 1
            return [self.error_annotation()]

        with unittest.mock.patch.object(M, "annotate", broken):
            with K.TwoBit(self.genome_folder / "hg38.2bit") as zb:
                a = self.allele("chr1", 700, b(self.fx.seq, 700), other(b(self.fx.seq, 700)))
                r = stage.for_allele(a, zb, "hg38")
        self.assertEqual(calls["n"], 1)                 # cached per allele
        self.assertEqual(r["status"], "annotation error")
        self.assertEqual(r["gene"], "TESTP")
        self.assertEqual(r["transcript"], "ENST00000000001.1")
        self.assertEqual(r["refseq"], "NM_000001.1")
        self.assertEqual(r["consequence"], "annotation_error")
        self.assertIsNone(r["hgvsc"])        # all-empty column stays empty
        self.assertIsNone(r["hgvsp"])

    def test_annotation_error_mixed_with_real(self):
        # a real transcript next to the errored one: the columns are joined with "; ",
        # the errored entry contributes "-" where it has no value (like in real data,
        # where the identity fields of the error entry are kept)
        stage = self.stage()
        real = M.annotate

        def broken(db, genome, chrom, pos, ref, alt):
            return [self.error_annotation()] + real(db, genome, chrom, pos, ref, alt)

        with unittest.mock.patch.object(M, "annotate", broken):
            with K.TwoBit(self.genome_folder / "hg38.2bit") as zb:
                a = self.allele("chr1", 7505, b(self.fx.seq, 7505), other(b(self.fx.seq, 7505)))
                r = stage.for_allele(a, zb, "hg38")
        self.assertEqual(r["status"], "annotation error")
        self.assertEqual(r["gene"], "TESTP; TESTY")
        self.assertEqual(r["transcript"], "ENST00000000001.1; ENST00000000005.1")
        self.assertEqual(r["refseq"], "NM_000001.1; NM_000005.1")
        self.assertEqual(r["consequence"], "annotation_error; 3_prime_UTR_variant")
        self.assertEqual(r["hgvsc"], "-; c.*4G>T")
        self.assertIsNone(r["hgvsp"])        # all-empty column stays empty

    def test_annotation_error_far_away_dropped(self):
        # the error transcript is far away and a near one exists -> it is dropped, no error
        stage = self.stage()
        real = M.annotate

        def broken(db, genome, chrom, pos, ref, alt):
            # TESTP (ends at 1650) is far away from 7505; the near TESTY comes from real()
            return [M.Annotation(gene="TESTP", hgnc_id="HGNC:1", transcript="ENST00000000001.1",
                                 refseq="NM_000001.1", mane_status="MANE_Select",
                                 consequence=["upstream_gene_variant"], hgvsc="", hgvsp="",
                                 protein_start=None, protein_end=None, amino_acids="",
                                 exon="", intron="", splice_distance=None)] + real(db, genome, chrom, pos, ref, alt)

        with unittest.mock.patch.object(M, "annotate", broken):
            with K.TwoBit(self.genome_folder / "hg38.2bit") as zb:
                a = self.allele("chr1", 7505, b(self.fx.seq, 7505), other(b(self.fx.seq, 7505)))
                r = stage.for_allele(a, zb, "hg38")
        self.assertEqual(r["status"], "annotated")      # far-away entry is not shown
        self.assertEqual(r["gene"], "TESTY")


class TestRun(unittest.TestCase):
    """Full runs against the fake server, like test_clinvar_stage.TestRunClinVar: the mini
    genome of ManeFixture (MANE transcripts painted on chr1) plus a ClinVar index of
    test_clinvar_stage's helper when the known-position rule is tested end to end."""

    SCOPE_TEXT = ("Gene_List = in scope when any base of the normalized allele lies in an exon of a listed gene, "
                  "widened by {} bp on each side; in scope (known position) when ClinVar assigns a "
                  "pathogenic/Likely pathogenic germline classification, an Oncogenic/Likely oncogenic ONC value or "
                  "an SCI value from Tier I or II to a listed gene of the allele; otherwise outside")

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmp.name)
        cls.genome = cls.tmp / "genome"
        cls.genome.mkdir()
        fx = ManeFixture(cls.tmp)
        write_2bit(cls.genome / "hg38.2bit", {"chr1": "".join(fx.seq)})
        write_2bit(cls.genome / "hg19.2bit", {"chr1": GEN19["chr1"]})
        cls.fx = fx
        cls.mane_dir = fx.mane_dir
        cls.gene_list = cls.tmp / "list.txt"
        cls.gene_list.write_text("# c\nTESTP\nNOTAGENE\nTESTM\n", encoding="utf-8")
        cls.srv, cls.url = E.start_server()

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()
        cls.srv.server_close()
        cls._tmp.cleanup()

    def runner(self, name, vcf=None, **kw):
        kw.setdefault("window", 50)
        kw.setdefault("mane", str(self.mane_dir))
        gene_list = kw.pop("gene_list", str(self.gene_list))
        e = K.Settings(vcf=vcf or self.vcf(), genome_folder=str(self.genome),
                       output_folder=str(self.tmp / name), device="CPU",
                       gene_list=gene_list, **kw)
        runner = K.Run(e, K.Client(self.url), report=lambda s: None)
        runner.pause = 0
        return runner

    @staticmethod
    def excel(fpath):
        from openpyxl import load_workbook
        wb = load_workbook(fpath)
        ws = wb["Variants"]
        lines = list(ws.iter_rows(values_only=True))
        return wb, lines[0], [dict(zip(lines[0], z)) for z in lines[1:]]

    def vcf(self) -> str:
        seq = self.fx.seq
        lines = [
            f"chr1\t700\t.\t{b(seq, 700)}\t{other(b(seq, 700))}\t50\tPASS\tDP=10\tGT\t0/1",       # TESTP exon 1
            f"chr1\t2500\t.\t{b(seq, 2500)}\t{other(b(seq, 2500))}\t50\tPASS\tDP=10\tGT\t0/1",  # TESTM exon 1
            f"chr1\t9400\t.\t{b(seq, 9400)}\t{other(b(seq, 9400))}\t50\tPASS\tDP=10\tGT\t0/1",  # far from TESTE
        ]
        return write_vcf(self.tmp / "mane_k.vcf", HEADER38, lines)

    def lines_dict(self, res):
        _, _, z = self.excel(res["excel"])
        return {(r["CHROM"], r["POS"], r["ALT_Allele"]): r for r in z}

    def run_rows(self, res):
        from openpyxl import load_workbook
        wb = load_workbook(res["excel"])
        ws = wb["Run"]
        return {r[0]: r[1] for r in ws.iter_rows(values_only=True) if r[0]}

    def test_run_columns(self):
        runner = self.runner("cols")
        v = runner.precheck_result()
        self.assertEqual(v["mane"]["folder"], self.mane_dir.name)
        self.assertEqual(v["mane"]["symbols"], 3)
        self.assertEqual(v["mane"]["found"], 2)
        self.assertEqual(v["mane"]["not_found"], ["NOTAGENE"])
        self.assertIn("Gene list, not in MANE: NOTAGENE", v["warnings"])
        self.assertEqual(v["mane"]["status"], {})          # filled by write_excel, not by the pre-check
        self.assertEqual(v["mane"]["gene_list"], {})
        res = runner.run_all()
        self.assertEqual(runner.v["mane"]["status"], {"annotated": 3})
        self.assertEqual(runner.v["mane"]["gene_list"], {"in scope": 2, "outside": 1})
        r = self.lines_dict(res)
        exonic = r[("chr1", 700, other(self.fx.seq[699]))]
        self.assertEqual(exonic["MANE_Status"], "annotated")
        self.assertEqual(exonic["MANE_Gene"], "TESTP")
        self.assertEqual(exonic["MANE_Transcript"], "ENST00000000001.1")
        self.assertEqual(exonic["MANE_RefSeq"], "NM_000001.1")
        self.assertEqual(exonic["Gene_List"], "in scope")
        far = r[("chr1", 9400, other(self.fx.seq[9399]))]
        self.assertEqual(far["MANE_Status"], "annotated")
        self.assertEqual(far["MANE_Consequence"], "downstream_gene_variant; downstream_gene_variant; "
                                                  "upstream_gene_variant; downstream_gene_variant; "
                                                  "upstream_gene_variant")
        self.assertIsNone(far["MANE_HGVS_c"])          # all-empty column stays empty
        self.assertIsNone(far["MANE_HGVS_p"])
        self.assertEqual(far["Gene_List"], "outside")

    def test_column_order(self):
        runner = self.runner("order")
        res = runner.run_all()
        _, header, _ = self.excel(res["excel"])
        i = header.index("Normalized_Variant")
        self.assertEqual(list(header[i + 1:i + 9]),
                         ["MANE_Status", "MANE_Gene", "MANE_Transcript", "MANE_RefSeq",
                          "MANE_Consequence", "MANE_HGVS_c", "MANE_HGVS_p", "Gene_List"])
        self.assertEqual(header[i + 9], "VAF")

    def test_run_sheet_rows(self):
        """Exact text of every new Run row, expected sha digits computed from the fixture
        files, and the exact place: directly after "ClinVar license"."""
        runner = self.runner("runsheet")
        res = runner.run_all()
        rows = self.run_rows(res)
        gff_sha = K.file_sha256(self.mane_dir / MS.GFF_NAME)[:12]
        list_sha = K.file_sha256(self.gene_list)[:12]
        self.assertEqual(rows["MANE"], f"mane, MANE v1.5 GRCh38, sha256 {gff_sha}")
        self.assertEqual(rows["MANE transcripts shown"],
                         'per allele the MANE transcripts within 5000 bp of the variant, without '
                         'upstream/downstream entries unless nothing else remains, MANE Select '
                         'first, then sorted by gene and transcript; joined with "; ", empty '
                         'values as "-"')
        self.assertEqual(rows["MANE status: annotated"], 3)
        self.assertEqual(rows["Gene list"], f"list.txt, sha256 {list_sha}, 3 symbols, 2 genes in MANE, "
                         f"1 not found")
        self.assertEqual(rows["Gene list not found"], "NOTAGENE")
        self.assertEqual(rows["Gene list scope"], self.SCOPE_TEXT.format(50))
        self.assertEqual(rows["Gene list: in scope"], 2)
        self.assertEqual(rows["Gene list: outside"], 1)
        # exact place: the whole new block directly after "ClinVar license"
        from openpyxl import load_workbook
        ws = load_workbook(res["excel"])["Run"]
        keys = [r[0] for r in ws.iter_rows(values_only=True) if r[0]]
        expected_block = ["MANE", "MANE transcripts shown", "MANE status: annotated",
                          "Gene list", "Gene list not found", "Gene list names",
                          "Gene list scope", "Gene list: in scope", "Gene list: outside"]
        i = keys.index("ClinVar license")
        self.assertEqual(keys[i + 1:i + 1 + len(expected_block)], expected_block)
        self.assertEqual(keys[i + 1 + len(expected_block)], "Model")

    def test_run_sheet_rows_pad_0(self):
        """--gene-pad 0 is visible in the Run sheet and moves a variant that is only in
        the pad, not in the exon, out of scope."""
        runner = self.runner("runsheet_pad0", gene_pad=0)
        res = runner.run_all()
        rows = self.run_rows(res)
        self.assertEqual(rows["Gene list scope"], self.SCOPE_TEXT.format(0))
        self.assertEqual(rows["Gene list: in scope"], 2)     # chr1:700 and chr1:2500 stay inside
        self.assertEqual(rows["Gene list: outside"], 1)

    def test_gene_pad_boundary_variant(self):
        # chr1:950 is in the pad of TESTP exon 1 (50 bp, exon ends at 900): in scope with
        # the default pad, outside with --gene-pad 0
        seq = self.fx.seq
        lines = [f"chr1\t950\t.\t{b(seq, 950)}\t{other(b(seq, 950))}\t50\tPASS\tDP=10\tGT\t0/1"]
        vcf = write_vcf(self.tmp / "pad.vcf", HEADER38, lines)
        r1 = self.lines_dict(self.runner("pad_default", vcf=vcf).run_all())
        self.assertEqual(r1[("chr1", 950, other(b(seq, 950)))]["Gene_List"], "in scope")
        r2 = self.lines_dict(self.runner("pad_zero", vcf=vcf, gene_pad=0).run_all())
        self.assertEqual(r2[("chr1", 950, other(b(seq, 950)))]["Gene_List"], "outside")

    def test_control_run_window(self):
        """Control run window: several rows per allele, MANE values the same in each row,
        counted once in the Run sheet, and annotate called once per distinct allele."""
        runner = self.runner("control", control="window", window_list=(50, 100))
        calls = {"n": 0}
        real = M.annotate

        def counting(db, genome, chrom, pos, ref, alt):
            calls["n"] += 1
            return real(db, genome, chrom, pos, ref, alt)

        with unittest.mock.patch.object(M, "annotate", counting):
            res = runner.run_all()
        self.assertEqual(calls["n"], 3)                 # three alleles, two windows each
        _, header, z = self.excel(res["excel"])
        rows_700 = [r for r in z if r["POS"] == 700]
        self.assertEqual(len(rows_700), 2)              # one row per window
        self.assertEqual(rows_700[0]["MANE_Gene"], rows_700[1]["MANE_Gene"])
        self.assertEqual(rows_700[0]["MANE_Status"], "annotated")
        rows = self.run_rows(res)
        self.assertEqual(rows["MANE status: annotated"], 3)      # per allele, not per row

    def test_precheck_does_not_annotate(self):
        """The pre-check reads the VCF but does not look up any variant in MANE:
        annotate is not called at all; the counting happens in write_excel."""
        runner = self.runner("precheck")
        calls = {"n": 0}

        def counting(db, genome, chrom, pos, ref, alt):
            calls["n"] += 1
            return []

        with unittest.mock.patch.object(M, "annotate", counting):
            v = runner.precheck_result()
        self.assertEqual(calls["n"], 0)
        self.assertEqual(v["mane"]["status"], {})
        self.assertEqual(v["mane"]["gene_list"], {})

    def test_run_annotates_once_per_allele(self):
        """A whole run calls annotate exactly once per distinct allele (three here)."""
        runner = self.runner("oncerun")
        calls = {"n": 0}
        real = M.annotate

        def counting(db, genome, chrom, pos, ref, alt):
            calls["n"] += 1
            return real(db, genome, chrom, pos, ref, alt)

        with unittest.mock.patch.object(M, "annotate", counting):
            runner.run_all()
        self.assertEqual(calls["n"], 3)

    def test_second_excel_counts_the_same(self):
        """The GUI can write the Excel file again with the same pre-check (Start after a finished run): the counts
        in the Run sheet stay the same, with and without MANE data."""
        cases = (("again", {}, {"MANE status: annotated": 3, "Gene list: in scope": 2, "Gene list: outside": 1}),
                 ("again_nomane", {"mane": "", "gene_list": ""}, {"MANE status: not looked up: no MANE data": 3}))
        for name, kw, expected in cases:
            with self.subTest(name):
                runner = self.runner(name, **kw)
                for _ in range(2):
                    rows = self.run_rows(runner.run_all())
                    self.assertEqual({k: n for k, n in rows.items()
                                      if k.startswith(("MANE status: ", "Gene list: "))}, expected)

    @contextmanager
    def open_sources(self):
        """List of the ClinVar indexes and MANE stages that are open at the moment."""
        opened = []

        def tracked(cls):
            class Tracked(cls):
                def __init__(self, *args, **kw):
                    super().__init__(*args, **kw)
                    opened.append(self)

                def close(self):
                    super().close()
                    if self in opened:
                        opened.remove(self)
            return Tracked

        with unittest.mock.patch.object(KC, "ClinVarIndex", tracked(KC.ClinVarIndex)), \
                unittest.mock.patch.object(MS, "Stage", tracked(MS.Stage)):
            yield opened

    def clinvar_index(self, name) -> Path:
        """ClinVar index with one entry (chr1:9400), an own file per test."""
        ref = b(self.fx.seq, 9400)
        gz = self.tmp / f"{name}.vcf.gz"
        write_gz(gz, HEADER_CLINVAR + f"1\t9400\t900003\t{ref}\t{other(ref)}\t.\t.\t"
                 "CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter;GENEINFO=TESTE:7\n")
        return Path(KC.build_index(str(gz), self.tmp / f"sources_{name}", assembly=str(self.genome / "hg38.2bit")))

    def test_sources_closed_after_run(self):
        with self.open_sources() as opened:
            self.runner("closed", clinvar=str(self.clinvar_index("closed"))).run_all()
            self.assertEqual(opened, [])

    def test_source_gone_before_excel(self):
        """The ClinVar index disappears while the model runs (that can take hours): writing
        the Excel file fails with the message of that source, and the other source is closed.
        The gene list is read into memory once at the pre-check, so a gene list that
        disappears later no longer breaks the run."""
        write_excel = K.write_excel
        for name in ("gene list", "index"):
            with self.subTest(name), self.open_sources() as opened:
                short = name.replace(" ", "_")
                index = self.clinvar_index(f"gone_{short}")
                gene_list = self.tmp / f"gone_{short}.txt"
                gene_list.write_text("TESTP\n", encoding="utf-8")
                gone = gene_list if name == "gene list" else index
                list_sha = K.file_sha256(gene_list)[:12]    # read before the file is deleted

                def without_source(*args, **kw):
                    gone.unlink()
                    return write_excel(*args, **kw)

                runner = self.runner(f"gone_{short}", clinvar=str(index), gene_list=str(gene_list))
                with unittest.mock.patch.object(K, "write_excel", without_source):
                    if name == "gene list":
                        res = runner.run_all()          # the list was read at the pre-check: no error
                        rows = self.run_rows(res)
                        self.assertEqual(rows["Gene list"],
                                         f"gone_gene_list.txt, sha256 {list_sha}, "
                                         "1 symbols, 1 genes in MANE, 0 not found")
                    else:
                        with self.assertRaises(K.CoreError) as cm:
                            runner.run_all()
                        self.assertTrue(str(cm.exception).startswith("ClinVar index cannot be opened: "))
                self.assertEqual(opened, [])

    def test_precheck_error_closes_clinvar(self):
        missing = self.tmp / "missing_list.txt"
        with self.open_sources() as opened:
            runner = self.runner("precheck_err", clinvar=str(self.clinvar_index("precheck_err")),
                                 gene_list=str(missing))
            with self.assertRaises(K.CoreError) as cm:
                runner.precheck_result()
            self.assertEqual(str(cm.exception), f"gene list not found: {missing}")
            self.assertEqual(opened, [])

    def test_without_mane(self):
        runner = self.runner("nomane", mane="", gene_list="")
        res = runner.run_all()
        r = self.lines_dict(res)
        exonic = r[("chr1", 700, other(self.fx.seq[699]))]
        self.assertEqual(exonic["MANE_Status"], "not looked up: no MANE data")
        self.assertIsNone(exonic["MANE_Gene"])
        self.assertIsNone(exonic["Gene_List"])
        rows = self.run_rows(res)
        self.assertEqual(rows["MANE"], "not used (no MANE data)")
        self.assertEqual(rows["Gene list"], "not used")

    def test_gene_list_without_mane_error(self):
        runner = self.runner("gl_err", mane="", gene_list=str(self.gene_list))
        with self.assertRaises(K.CoreError) as cm:
            runner.precheck_result()
        self.assertIn("gene list without MANE data", str(cm.exception))

    def test_hg19_run(self):
        # GEN19 chr1 differs from the hg38 fixture, so the REF bases come from GEN19
        def vcf19(self_) -> str:
            s = GEN19["chr1"]
            lines = [
                f"chr1\t700\t.\t{b(s, 700)}\t{other(b(s, 700))}\t50\tPASS\tDP=10\tGT\t0/1",
                f"chr1\t1000\t.\t{b(s, 1000)}\t{other(b(s, 1000))}\t50\tPASS\tDP=10\tGT\t0/1",
            ]
            return write_vcf(self.tmp / "hg19_k.vcf", HEADER38, lines)

        e = K.Settings(vcf=vcf19(self), genome_folder=str(self.genome),
                       output_folder=str(self.tmp / "hg19run"), device="CPU",
                       mane=str(self.mane_dir), gene_list=str(self.gene_list), assembly="hg19")
        runner = K.Run(e, K.Client(self.url), report=lambda s: None)
        runner.pause = 0
        v = runner.precheck_result()
        self.assertEqual(v["warnings"], [
            "Gene list, not in MANE: NOTAGENE",
            "MANE data are for GRCh38; this VCF is hg19, so no variant was looked up in MANE "
            "and the gene list region was not checked"])
        self.assertEqual(v["mane"]["status"], {})      # counted in write_excel, not in the pre-check
        self.assertEqual(v["mane"]["gene_list"], {})
        res = runner.run_all()
        self.assertEqual(runner.v["mane"]["status"],
                         {"not looked up: genome hg19 (MANE data are GRCh38)": 2})
        self.assertEqual(runner.v["mane"]["gene_list"], {})
        r = self.lines_dict(res)
        exonic = r[("chr1", 700, other(GEN19["chr1"][699:700]))]
        self.assertEqual(exonic["MANE_Status"], "not looked up: genome hg19 (MANE data are GRCh38)")
        self.assertIsNone(exonic["MANE_Gene"])
        self.assertIsNone(exonic["Gene_List"])
        rows = self.run_rows(res)
        self.assertEqual(rows["MANE"], "not used (genome hg19; MANE data are GRCh38)")
        self.assertEqual(rows["MANE status: not looked up: genome hg19 (MANE data are GRCh38)"], 2)

    def test_hg19_run_without_gene_list(self):
        # hg19 without a gene list: the same single warning, without the gene list sentence
        def vcf19(self_) -> str:
            s = GEN19["chr1"]
            lines = [
                f"chr1\t700\t.\t{b(s, 700)}\t{other(b(s, 700))}\t50\tPASS\tDP=10\tGT\t0/1",
                f"chr1\t1000\t.\t{b(s, 1000)}\t{other(b(s, 1000))}\t50\tPASS\tDP=10\tGT\t0/1",
            ]
            return write_vcf(self.tmp / "hg19_k2.vcf", HEADER38, lines)

        e = K.Settings(vcf=vcf19(self), genome_folder=str(self.genome),
                       output_folder=str(self.tmp / "hg19run2"), device="CPU",
                       mane=str(self.mane_dir), assembly="hg19")
        runner = K.Run(e, K.Client(self.url), report=lambda s: None)
        runner.pause = 0
        v = runner.precheck_result()
        self.assertEqual(v["warnings"], [
            "MANE data are for GRCh38; this VCF is hg19, so no variant was looked up in MANE"])

    def test_known_position_end_to_end(self):
        # chr1:9400 is outside the TESTE region (pad 50); ClinVar has a pathogenic entry
        # for TESTE there -> "in scope (known position)"
        lines = [f"chr1\t9400\t.\t{b(self.fx.seq, 9400)}\t{other(b(self.fx.seq, 9400))}\t50\tPASS\tDP=10\tGT\t0/1"]
        vcf = write_vcf(self.tmp / "kp.vcf", HEADER38, lines)
        cv_text = (HEADER_CLINVAR +
                   "1\t9400\t900001\t" + b(self.fx.seq, 9400) + "\t" + other(b(self.fx.seq, 9400)) +
                   "\t.\t.\tCLNSIG=Pathogenic;"
                   "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;GENEINFO=TESTE:7\n")
        gz = self.tmp / "kp_clinvar.vcf.gz"
        with open(gz, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
            f.write(cv_text.encode())
        index = KC.build_index(str(gz), self.tmp / "sources", assembly=str(self.genome / "hg38.2bit"))
        kp_list = self.tmp / "kp_list.txt"
        kp_list.write_text("TESTE\n", encoding="utf-8")
        runner = self.runner("known", vcf=vcf, clinvar=str(index), gene_list=str(kp_list))
        res = runner.run_all()
        r = self.lines_dict(res)
        self.assertEqual(r[("chr1", 9400, other(self.fx.seq[9399]))]["Gene_List"], "in scope (known position)")

    def test_known_position_not_pathogenic(self):
        # same setup, but the ClinVar entry is a VUS -> outside (gene listed, not known)
        lines = [f"chr1\t9400\t.\t{b(self.fx.seq, 9400)}\t{other(b(self.fx.seq, 9400))}\t50\tPASS\tDP=10\tGT\t0/1"]
        vcf = write_vcf(self.tmp / "kp2.vcf", HEADER38, lines)
        cv_text = (HEADER_CLINVAR +
                   "1\t9400\t900002\t" + b(self.fx.seq, 9400) + "\t" + other(b(self.fx.seq, 9400)) +
                   "\t.\t.\tCLNSIG=Uncertain_significance;"
                   "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;GENEINFO=TESTE:7\n")
        gz = self.tmp / "kp2_clinvar.vcf.gz"
        with open(gz, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
            f.write(cv_text.encode())
        index = KC.build_index(str(gz), self.tmp / "sources2", assembly=str(self.genome / "hg38.2bit"))
        kp_list = self.tmp / "kp_list.txt"
        runner = self.runner("known2", vcf=vcf, clinvar=str(index), gene_list=str(kp_list))
        res = runner.run_all()
        r = self.lines_dict(res)
        self.assertEqual(r[("chr1", 9400, other(self.fx.seq[9399]))]["Gene_List"], "outside")

    def test_progress_file_keys_unchanged(self):
        # the progress .jsonl header settings keep the old keys (no mane/gene_list added)
        runner = self.runner("progress")
        res = runner.run_all()
        header, _ = K.ProgressStore.read_data(Path(res["jsonl"]))
        self.assertEqual(sorted(header["settings"]),
                         sorted(["vcf", "vcf_sha256", "assembly", "window", "reasoning",
                                 "prompt", "control", "model_file", "quant"]))

    def _panel_book(self, name="panels.xlsx"):
        """A workbook over the fixture genes, for the run tests: the panels are on the second
        sheet, column C has no panel name; on the first sheet the panel names are missing."""
        from openpyxl import Workbook
        book = self.tmp / name
        wb = Workbook()
        wb.active.title = "No names"
        wb.active.append(["TESTP", "testm"])
        wb.active.append(["TESTS", "TESTS"])
        ws = wb.create_sheet("Panels")
        for row in (["Solid", "Blood"], ["TESTP", "TESTS", "TESTC"], ["testm", 12], ["NOTAGENE"]):
            ws.append(row)
        wb.save(book)
        return book

    def test_run_with_panels(self):
        """A whole run with an Excel gene list: Run rows at their place and in order,
        warnings, Gene_List values."""
        book = self._panel_book()
        runner = self.runner("panels", gene_list=str(book), panels=("Blood", "Solid"),
                             panel_sheet="Panels")
        v = runner.precheck_result()
        self.assertEqual(v["mane"]["label"], 'panels.xlsx, sheet "Panels", panels "Blood", "Solid"')
        self.assertEqual(v["mane"]["symbols"], 5)          # 4 entries + 1 cell
        self.assertEqual(v["mane"]["found"], 3)
        self.assertEqual(v["mane"]["not_found"], ["NOTAGENE", "B3 (number 12)"])
        self.assertEqual(v["mane"]["mapped"], ["testm -> TESTM (case)"])
        self.assertEqual(v["mane"]["names"], "HGNC 2026-12-01")
        self.assertEqual([w for w in v["warnings"] if w.startswith("Gene list")],
                         ['Gene list, sheet "Panels": columns without a panel name are not used: C',
                          "Gene list, not in MANE: NOTAGENE; B3 (number 12)"])
        res = runner.run_all()
        rows = self.run_rows(res)
        book_sha = K.file_sha256(book)[:12]
        self.assertEqual(rows["Gene list"],
                         f'panels.xlsx, sha256 {book_sha}, sheet "Panels", panels "Blood", "Solid", '
                         "5 symbols, 3 genes in MANE, 2 not found")
        self.assertEqual(rows["Gene list not found"], "NOTAGENE; B3 (number 12)")
        self.assertEqual(rows["Gene list mapped"], "testm -> TESTM (case)")
        self.assertEqual(rows["Gene list names"],
                         "MANE v1.5 symbols; previous and newer symbols from HGNC 2026-12-01")
        self.assertEqual(rows["Gene list scope"], self.SCOPE_TEXT.format(50))
        self.assertEqual(rows["Gene list: in scope"], 2)
        self.assertEqual(rows["Gene list: outside"], 1)
        from openpyxl import load_workbook
        keys = [r[0] for r in load_workbook(res["excel"])["Run"].iter_rows(values_only=True) if r[0]]
        expected_block = ["MANE", "MANE transcripts shown", "MANE status: annotated",
                          "Gene list", "Gene list not found", "Gene list mapped",
                          "Gene list names", "Gene list scope", "Gene list: in scope",
                          "Gene list: outside"]
        i = keys.index("ClinVar license")
        self.assertEqual(keys[i + 1:i + 1 + len(expected_block)], expected_block)
        self.assertEqual(keys[i + 1 + len(expected_block)], "Model")

    def test_panel_names_missing(self):
        """The row with the panel names is missing: the first gene of each column would be the
        panel name, so there is a warning."""
        runner = self.runner("no_names", gene_list=str(self._panel_book()), panels=("TESTP",), panel_sheet="No names")
        v = runner.precheck_result()
        self.assertEqual([w for w in v["warnings"] if w.startswith("Gene list")],
                         ['Gene list, sheet "No names": most panel names are gene symbols, is the row with the panel '
                          'names missing?'])

    def test_file_name_like_a_label(self):
        book = self._panel_book("panels, sheet 2.xlsx")
        res = self.runner("label", gene_list=str(book), panels=("Solid",), panel_sheet="Panels").run_all()
        self.assertEqual(self.run_rows(res)["Gene list"],
                         f'panels, sheet 2.xlsx, sha256 {K.file_sha256(book)[:12]}, sheet "Panels", panel "Solid", '
                         "3 symbols, 2 genes in MANE, 1 not found")

    def test_run_with_panels_default_sheet(self):
        # a workbook with one sheet: --panel-sheet is not needed
        book = self.tmp / "one_sheet.xlsx"
        from openpyxl import Workbook
        wb = Workbook()
        wb.active["A1"] = "Solid"
        wb.active["A2"] = "TESTP"
        wb.save(book)
        runner = self.runner("panels_default", gene_list=str(book), panels=("Solid",))
        res = runner.run_all()
        rows = self.run_rows(res)
        self.assertEqual(rows["Gene list"],
                         f'one_sheet.xlsx, sha256 {K.file_sha256(book)[:12]}, sheet "Sheet", '
                         'panel "Solid", 1 symbols, 1 genes in MANE, 0 not found')

    def test_run_hg19_with_panels(self):
        """An hg19 run with panels: no variant is looked up in MANE, but the gene list
        rows are written and the gene list is still read from the workbook."""
        book = self._panel_book()
        runner = self.runner("panels_hg19", gene_list=str(book), panels=("Solid",),
                             panel_sheet="Panels", assembly="hg19")
        v = runner.precheck_result()
        self.assertEqual(v["mane"]["found"], 2)
        self.assertEqual(v["warnings"][:2],
                         ['Gene list, sheet "Panels": columns without a panel name are not used: C',
                          "Gene list, not in MANE: NOTAGENE"])
        res = runner.run_all()
        self.assertEqual(self.run_rows(res)["Gene list"],
                         f'panels.xlsx, sha256 {K.file_sha256(book)[:12]}, sheet "Panels", panel "Solid", '
                         "3 symbols, 2 genes in MANE, 1 not found")
        self.assertEqual(runner.v["mane"]["gene_list"], {})
        r = self.lines_dict(res)
        self.assertIsNone(r[("chr1", 700, other(self.fx.seq[699]))]["Gene_List"])

    def test_list_file_changed_between_precheck_and_excel(self):
        """The Excel file is read once at the pre-check: when it is changed or deleted before
        the result is written, the result is still that of the pre-check."""
        write_excel = K.write_excel
        for what in ("changed", "deleted"):
            with self.subTest(what):
                book = self._panel_book(f"{what}.xlsx")
                book_sha = K.file_sha256(book)[:12]
                runner = self.runner(f"panels_{what}", gene_list=str(book), panels=("Solid",), panel_sheet="Panels")

                def write_later(*args, **kw):
                    if what == "deleted":
                        book.unlink()
                    else:
                        from openpyxl import load_workbook
                        wb = load_workbook(book)
                        wb["Panels"]["A2"] = "TESTS"          # another gene in the same panel
                        wb.save(book)
                        self.assertNotEqual(K.file_sha256(book)[:12], book_sha)
                    return write_excel(*args, **kw)

                with unittest.mock.patch.object(K, "write_excel", write_later):
                    res = runner.run_all()
                rows = self.run_rows(res)
                self.assertEqual(rows["Gene list"],
                                 f'{what}.xlsx, sha256 {book_sha}, sheet "Panels", panel "Solid", '
                                 "3 symbols, 2 genes in MANE, 1 not found")
                self.assertEqual((rows["Gene list: in scope"], rows["Gene list: outside"]), (2, 1))


class TestCommandLine(unittest.TestCase):
    """Command line arguments: --mane, --gene-list, --gene-pad (also -1 -> error), auto.

    The program folder is patched to a temporary folder for the auto tests, so the
    tests do not depend on the folder the tests run from. stdout is captured and the
    exact MANE line is checked in every case.
    """

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmp.name)
        fx = ManeFixture(cls.tmp)
        cls.fx = fx
        cls.genome = cls.tmp / "genome"
        cls.genome.mkdir()
        write_2bit(cls.genome / "hg38.2bit", {"chr1": "".join(fx.seq)})
        cls.vcf = write_vcf(cls.tmp / "cli.vcf", HEADER38, [
            f"chr1\t700\t.\t{fx.seq[699]}\t{other(fx.seq[699])}\t50\tPASS\tDP=10\tGT\t0/1"])
        cls.list = cls.tmp / "list.txt"
        cls.list.write_text("TESTP\n", encoding="utf-8")
        cls.genome19 = cls.tmp / "genome19"
        cls.genome19.mkdir()
        write_2bit(cls.genome19 / "hg19.2bit", {"chr1": GEN19["chr1"]})
        # a program folder with the fixture MANE files (for --mane auto with data)
        cls.prog_with = cls.tmp / "prog_with"
        (cls.prog_with / "mane").mkdir(parents=True)
        for name in (MS.GFF_NAME, MS.SUMMARY_NAME):
            (cls.prog_with / "mane" / name).write_bytes((fx.mane_dir / name).read_bytes())
        # an empty program folder (for --mane auto without data)
        cls.prog_without = cls.tmp / "prog_without"
        cls.prog_without.mkdir()

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def mane_line(self, argv, patch_root=None) -> tuple:
        """Run main() with stdout captured; return (return code, list of output lines)."""
        out = io.StringIO()
        if patch_root is None:
            with redirect_stdout(out):
                rc = K.main(argv)
        else:
            with unittest.mock.patch.object(K, "program_folder", lambda: patch_root):
                with redirect_stdout(out):
                    rc = K.main(argv)
        return rc, out.getvalue().splitlines()

    def test_cli(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", str(self.fx.mane_dir), "--gene-list", str(self.list)])
        self.assertEqual(rc, 0)
        self.assertIn("MANE v1.5 from mane; gene list list.txt: "
                      "1 symbols, 1 genes in MANE, 0 not found", lines)

    def test_cli_symbol_not_found(self):
        partly = self.tmp / "partly.txt"
        partly.write_text("TESTP\nNOTAGENE\n", encoding="utf-8")
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", str(self.fx.mane_dir), "--gene-list", str(partly)])
        self.assertEqual(rc, 0)
        self.assertIn("MANE v1.5 from mane; gene list partly.txt: "
                      "2 symbols, 1 genes in MANE, "
                      "1 not found (NOTAGENE)", lines)

    def test_cli_no_gene_list(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", str(self.fx.mane_dir)])
        self.assertEqual(rc, 0)
        self.assertIn("MANE v1.5 from mane", lines)

    def test_cli_gene_pad(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", str(self.fx.mane_dir), "--gene-list", str(self.list),
                                    "--gene-pad", "0"])
        self.assertEqual(rc, 0)
        self.assertIn("MANE v1.5 from mane; gene list list.txt: "
                      "1 symbols, 1 genes in MANE, 0 not found", lines)

    def test_cli_gene_pad_negative(self):
        with self.assertRaises(SystemExit) as cm:
            K.main([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                    "--mane", str(self.fx.mane_dir), "--gene-pad", "-1"])
        self.assertEqual(cm.exception.code, 2)

    def _panel_book(self):
        from openpyxl import Workbook
        book = self.tmp / "cli_panels.xlsx"
        wb = Workbook()
        wb.active.title = "Overview"         # several sheets: --panel-sheet is needed
        ws = wb.create_sheet("Panels")
        for row in (["Solid", "Blood"], ["TESTP", "testm"], [None, "NOTAGENE"], [None, "TESTP/TESTS"]):
            ws.append(row)                   # testm: case-insensitive match -> mapped line
        wb.save(book)
        return book

    def test_cli_panel_without_gene_list(self):
        for extra in (["--panel", "Solid"], ["--panel-sheet", "Panels"]):
            with self.subTest(extra=extra):
                out = io.StringIO()
                with redirect_stdout(out), redirect_stderr(io.StringIO()) as err:
                    with self.assertRaises(SystemExit) as cm:
                        K.main([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                "--mane", str(self.fx.mane_dir)] + extra)
                self.assertEqual(cm.exception.code, 2)
                self.assertIn("--panel and --panel-sheet need --gene-list", err.getvalue())

    def test_cli_panels(self):
        book = self._panel_book()
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", str(self.fx.mane_dir), "--gene-list", str(book),
                                    "--panel-sheet", "Panels", "--panel", "Solid"])
        self.assertEqual(rc, 0)
        self.assertIn('MANE v1.5 from mane; gene list cli_panels.xlsx, sheet "Panels", panel "Solid": '
                      '1 symbols, 1 genes in MANE, 0 not found', lines)
        self.assertFalse([z for z in lines if z.startswith("Gene list mapped")])

    def test_cli_panels_with_mapped_line(self):
        book = self._panel_book()
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", str(self.fx.mane_dir), "--gene-list", str(book),
                                    "--panel-sheet", "Panels", "--panel", "Blood",
                                    "--panel", "solid"])
        self.assertEqual(rc, 0)
        self.assertIn('MANE v1.5 from mane; gene list cli_panels.xlsx, sheet "Panels", panels "Blood", "Solid": '
                      '4 symbols, 2 genes in MANE, 2 not found (NOTAGENE; TESTP/TESTS (several genes in one '
                      'entry))', lines)
        self.assertIn("Gene list mapped: testm -> TESTM (case)", lines)

    def test_cli_panel_with_text_list(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", str(self.fx.mane_dir), "--gene-list", str(self.list),
                                    "--panel", "Solid"])
        self.assertEqual(rc, 1)
        self.assertIn("ERROR: panels need an Excel file as gene list: list.txt", lines)

    def test_cli_without_mane(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only"])
        self.assertEqual(rc, 0)
        self.assertIn("MANE: not used (no MANE data)", lines)

    def test_cli_hg19(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome19), "--check-only",
                                    "--mane", str(self.fx.mane_dir), "--gene-list", str(self.list),
                                    "--assembly", "hg19"])
        self.assertEqual(rc, 0)
        self.assertIn("MANE: not used (genome hg19; MANE data are GRCh38)", lines)
        self.assertIn("WARNING: MANE data are for GRCh38; this VCF is hg19, so no variant was "
                      "looked up in MANE and the gene list region was not checked", lines)

    def test_cli_auto_without_data(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", "auto"], patch_root=self.prog_without)
        self.assertEqual(rc, 0)
        self.assertIn(f"No MANE data found in {self.prog_without / 'mane'}; running without MANE",
                      lines)
        self.assertIn("MANE: not used (no MANE data)", lines)

    def test_cli_auto_without_data_with_gene_list(self):
        # a gene list without MANE data is an error (like a gene list without --mane)
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", "auto", "--gene-list", str(self.list)],
                                   patch_root=self.prog_without)
        self.assertEqual(rc, 1)
        self.assertIn(f"ERROR: gene list without MANE data: --mane auto found no MANE data in "
                      f"{self.prog_without / 'mane'}", lines)

    def test_cli_auto_with_data(self):
        rc, lines = self.mane_line([self.vcf, "--genome-folder", str(self.genome), "--check-only",
                                    "--mane", "auto", "--gene-list", str(self.list)],
                                   patch_root=self.prog_with)
        self.assertEqual(rc, 0)
        self.assertIn("MANE v1.5 from mane; gene list list.txt: "
                      "1 symbols, 1 genes in MANE, 0 not found", lines)

    def test_cli_auto_with_data_whole_run(self):
        # a whole run with --mane auto fills the MANE columns (fake server, one allele)
        srv, url = E.start_server()
        self.addCleanup(srv.shutdown)
        self.addCleanup(srv.server_close)
        out = io.StringIO()
        with unittest.mock.patch.object(K, "program_folder", lambda: self.prog_with):
            with redirect_stdout(out):
                rc = K.main([self.vcf, "--genome-folder", str(self.genome), "--server", url,
                             "--mane", "auto", "--gene-list", str(self.list)])
        self.assertEqual(rc, 0)
        from openpyxl import load_workbook
        wb = load_workbook(self.tmp / "cli.carbon-x.xlsx")
        ws = wb["Variants"]
        header = [c.value for c in ws[1]]
        rows = [dict(zip(header, [c.value for c in r])) for r in ws.iter_rows(min_row=2)]
        self.assertEqual(rows[0]["MANE_Status"], "annotated")
        self.assertEqual(rows[0]["MANE_Gene"], "TESTP")
        self.assertEqual(rows[0]["MANE_Transcript"], "ENST00000000001.1")
        self.assertEqual(rows[0]["MANE_RefSeq"], "NM_000001.1")
        self.assertEqual(rows[0]["MANE_Consequence"], "missense_variant")
        self.assertEqual(rows[0]["MANE_HGVS_c"], "c.100T>A")
        self.assertEqual(rows[0]["MANE_HGVS_p"], "p.Tyr34Asn")
        self.assertEqual(rows[0]["Gene_List"], "in scope")


class TestRealData(unittest.TestCase):
    """Real hg38 + real MANE: exact expected values of selected variants (like test_mane.py)."""

    @classmethod
    def setUpClass(cls):
        if REAL_GENOME is None:
            raise unittest.SkipTest(REAL_DATA_REASON)
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmp.name)
        cls.genome_folder = REAL_GENOME.parent
        cls.mane_dir = REAL_MANE_DIR

    @classmethod
    def tearDownClass(cls):
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()

    def stage(self, **kw) -> MS.Stage:
        kw.setdefault("mane_dir", self.mane_dir)
        kw.setdefault("genome_folder", self.genome_folder)
        kw.setdefault("assembly", "hg38")
        return MS.Stage(**kw)

    def values(self, chrom, pos, ref, alt, cv=None, stage=None):
        own = stage is None
        stage = stage or self.stage()
        if own:
            self.addCleanup(stage.close)
        with K.TwoBit(self.genome_folder / "hg38.2bit") as zb:
            a = K.Allele(1, 0, [chrom, str(pos), ".", ref, alt, "50", "PASS", "DP=10", "GT", "0/1"],
                         chrom, pos, ref, alt, alt, True, [])
            K.prepare(a, zb, "hg38")
            return stage.for_allele(a, zb, "hg38", cv)

    @realdata_only
    def test_tert_promoter(self):
        # TERT promoter, chr5:1295113 G>A (c228t-like): upstream of the TERT transcripts
        r = self.values("chr5", 1295113, "G", "A")
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["gene"], "TERT")
        self.assertEqual(r["consequence"], "upstream_gene_variant")

    @realdata_only
    def test_two_transcripts(self):
        # chr9:21971120 C>A: inside the CDKN2A MANE Select and MANE Plus Clinical
        # transcripts (the two_mane_transcripts stratum of edge_hg38.vcf); both shown,
        # MANE Select first
        r = self.values("chr9", 21971120, "C", "A")
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["gene"], "CDKN2A; CDKN2A")
        self.assertEqual(r["transcript"], "ENST00000304494.10; ENST00000579755.2")
        self.assertEqual(r["refseq"], "NM_000077.5; NM_058195.4")
        self.assertEqual(r["consequence"], "missense_variant; synonymous_variant")
        self.assertEqual(r["hgvsc"], "c.239G>T; c.282G>T")
        self.assertEqual(r["hgvsp"], "p.Arg80Leu; p.Pro94=")

    @realdata_only
    def test_two_transcripts_one_annotated_with_error(self):
        # the same chr9:21971120 C>A, but the MANE Plus Clinical transcript errored:
        # the values are filled like with "annotated", only MANE_Status differs; the
        # error entry is written the way mane.annotate writes one (identity fields kept,
        # consequence annotation_error, empty HGVS, no protein/splice values)
        st = self.stage()
        self.addCleanup(st.close)
        real = M.annotate

        def with_error(db, genome, chrom, pos, ref, alt):
            anns = real(db, genome, chrom, pos, ref, alt)
            out = []
            for x in anns:
                if x.transcript == "ENST00000579755.2":
                    out.append(M.Annotation(
                        gene=x.gene, hgnc_id=x.hgnc_id, transcript=x.transcript,
                        refseq=x.refseq, mane_status=x.mane_status,
                        consequence=["annotation_error"], hgvsc="", hgvsp="",
                        protein_start=None, protein_end=None, amino_acids="",
                        exon="", intron="", splice_distance=None))
                else:
                    out.append(x)
            return out

        with unittest.mock.patch.object(M, "annotate", with_error):
            r = self.values("chr9", 21971120, "C", "A", stage=st)
        self.assertEqual(r["status"], "annotation error")
        self.assertEqual(r["gene"], "CDKN2A; CDKN2A")
        self.assertEqual(r["transcript"], "ENST00000304494.10; ENST00000579755.2")
        self.assertEqual(r["refseq"], "NM_000077.5; NM_058195.4")
        self.assertEqual(r["consequence"], "missense_variant; annotation_error")
        self.assertEqual(r["hgvsc"], "c.239G>T; -")
        self.assertEqual(r["hgvsp"], "p.Arg80Leu; -")

    @realdata_only
    def test_no_transcript(self):
        # chr1:5000000 A>C: no MANE transcript within 5000 bp
        r = self.values("chr1", 5000000, "A", "C")
        self.assertEqual(r["status"], "no MANE transcript within 5000 bp")
        self.assertIsNone(r["gene"])

    @realdata_only
    def test_brca1_missense(self):
        # a BRCA1 exon 11 variant: known coordinates, exact consequence
        r = self.values("chr17", 43045711, "G", "A")
        self.assertEqual(r["status"], "annotated")
        self.assertEqual(r["gene"], "BRCA1")
        self.assertEqual(r["transcript"], "ENST00000357654.9")
        self.assertEqual(r["consequence"], "synonymous_variant")
        self.assertEqual(r["hgvsc"], "c.5559C>T")
        self.assertEqual(r["hgvsp"], "p.Tyr1853=")


if __name__ == "__main__":
    unittest.main(verbosity=2)
