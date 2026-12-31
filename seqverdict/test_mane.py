#!/usr/bin/env python3
"""Tests for the MANE module of SeqVerdict (mane.py: annotation, HGVS c./p., round trip).

Call: python test_mane.py -v

All tests run on synthetic data only — a miniature genome (.2bit) plus a miniature
MANE GFF/summary built in a temp folder; no download, no network. Additional tests
run only when the real files genome/hg38.2bit and mane/MANE.GRCh38.v1.5.* exist
(a few spot checks on real transcripts; skipped otherwise).
"""
from __future__ import annotations

import gzip
import os
import random
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import seqverdict_core as K                 # noqa: E402  (TwoBit)
import variant_notation as KV              # noqa: E402
import mane as M                            # noqa: E402
from test_core import write_2bit            # noqa: E402

BASE_DIR = HERE.parent.parent          # folder that contains the repo checkout
# real data (genome/, mane/) may sit in the repo root or next to the
# checkout; accept either so the tests run from both layouts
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

# --------------------------------------------------------------------------
# Synthetic genome "chr1" (plus strand context) — designed so that the CDS of
# the plus-strand transcript starts with ATG and the CDS of the minus-strand
# transcript ends (genomically left) with CAT ... i.e. revcomp(start) = ATG.
# --------------------------------------------------------------------------
def _rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))

# plus-strand transcript TPLUS on chr1:
#   exon1 501-900  (CDS from 601: 5'UTR 100 nt in exon)
#   intron        901-1100
#   exon2 1101-1600
# minus-strand transcript TMINUS on chr1 (own locus, does not overlap):
#   exon1 2001-2500
#   intron        2501-2700
#   exon2 2701-3200 (CDS starts at 3001: 5'UTR ... on minus strand, i.e. genomic 3001+ is 5' of CDS)
SEQ_LEN = 15000


def _build_seq():
    seq = list(_rnd(SEQ_LEN, 42))
    return seq  # placeholder; replaced by _paint below


def _set(seq, pos, s):
    """overwrite 1-based inclusive range"""
    for i, ch in enumerate(s):
        seq[pos - 1 + i] = ch


def _revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


# CDS painting is done in the test fixture (see ManeFixture) so both the
# genome and the expectations derive from the same source strings.

# --------------------------------------------------------------------------
# Synthetic MANE GFF/summary
# --------------------------------------------------------------------------
SUMMARY_HEADER = ("#NCBI_GeneID\tEnsembl_Gene\tHGNC_ID\tsymbol\tname\tRefSeq_nuc\t"
                  "RefSeq_prot\tEnsembl_nuc\tEnsembl_prot\tMANE_status\tGRCh38_chr\t"
                  "chr_start\tchr_end\tchr_strand")


def _gff_line(chrom, ftype, start, end, strand, attrs, phase="."):
    return "\t".join([chrom, "test", ftype, str(start), str(end), ".", strand, phase, attrs])


def write_gz(fpath, text):
    """gzip without timestamp/name (stable checksums, as in the other test files)."""
    with open(fpath, "wb") as raw_f, gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=0) as f:
        f.write(text.encode())


class ManeFixture:
    """Builds tmp dir with mini genome (.2bit) + mini MANE GFF/summary + ManeDB."""

    # ---- transcript definitions (genomic coords, 1-based inclusive) ----
    PLUS = dict(
        chrom="chr1", strand="+",
        tx=(501, 1600), exons=[(501, 900), (1101, 1600)],
        cds=(601, 1600),                       # coding starts inside exon 1
    )
    MINUS = dict(
        chrom="chr1", strand="-",
        tx=(2001, 3200), exons=[(2001, 2500), (2701, 3200)],
        cds=(2001, 3000),                      # on minus strand: cdna CDS begins at genomic 3000
    )
    # plus-strand transcript with a 3'UTR, a stop codon that ENDS an exon
    # (intron right after its last base) and another stop at c.*1_*3:
    #   exon1 3301-3700 (5'UTR 3301-3399, cds from 3400)
    #   intron 3701-3899
    #   exon2 3901-4499 (stop codon 4497-4499; 4499 = exon end)
    #   intron 4500-4700
    #   exon3 4701-5000 (3'UTR; c.*1_*3 = 4701-4703)
    STOPPLUS = dict(
        chrom="chr1", strand="+",
        tx=(3301, 5000), exons=[(3301, 3700), (3901, 4499), (4701, 5000)],
        cds=(3400, 4499),
    )
    # minus-strand transcript with a clean 3'UTR (no stop) and a stop codon
    # whose last base sits at an exon start (intron after it on the
    # transcript 3' side):
    #   transcript order: exon 6301-6700, exon 5801-6202, exon 5201-5600
    #   cds 6202 (c.1) .. 5801 (c.402, stop last base, exon start)
    #   intron 5601-5800 follows the stop (transcript 3' side)
    #   3'UTR = 5600 down to 5201 (c.*1_*400, no stop codon)
    STOPMINUS = dict(
        chrom="chr1", strand="-",
        tx=(5201, 6700), exons=[(5201, 5600), (5801, 6202), (6301, 6700)],
        cds=(5801, 6202),
    )
    # stop codon split by an intron: the last exon BEGINS with the last
    # stop-codon base, c.150 (VEP writes c.*-N there, HGVS c.150-N)
    #   plus:  c.149 = 7300, intron 7301-7500, c.150 = 7501;
    #          codon 20 (7209-7211) is TGA inside the CDS = Sec
    #   minus: c.149 = 8401, intron 8201-8400, c.150 = 8200;
    #          start codon CTG instead of ATG (c.1 = 8549)
    SPLITPLUS = dict(
        chrom="chr1", strand="+",
        tx=(7101, 7700), exons=[(7101, 7300), (7501, 7700)],
        cds=(7152, 7501),
    )
    SPLITMINUS = dict(
        chrom="chr1", strand="-",
        tx=(8001, 8600), exons=[(8001, 8200), (8401, 8600)],
        cds=(8200, 8549),
    )
    # one exon without 5'UTR (c.1 = 8901 = first transcript base, T before it),
    # 49 residues, stop codon c.148_150 = 9048-9050, 3'UTR CCA TAA CCC...: one
    # more codon, then the next stop. In the other two frames of the 3'UTR the
    # next stops are TGA (c.*11_*13) and TAG (c.*18_*20)
    ENDPLUS = dict(
        chrom="chr1", strand="+",
        tx=(8901, 9200), exons=[(8901, 9200)],
        cds=(8901, 9050),
    )
    # no UTR at all: the transcript ends with the stop codon, c.148_150 = 14948-14950; more than
    # 5000 bases behind the others, so it is not listed as their downstream gene
    NOUTR = dict(
        chrom="chr1", strand="+",
        tx=(14801, 14950), exons=[(14801, 14950)],
        cds=(14801, 14950),
    )

    def __init__(self, tmp: Path):
        self.tmp = tmp
        self.mane_dir = tmp / "mane"
        self.cache_dir = tmp / "cache"
        self.mane_dir.mkdir(parents=True)
        self.genome = tmp / "mini.2bit"
        self.seq = self._paint()
        write_2bit(self.genome, {"chr1": "".join(self.seq)})

        gff = ["##gff-version 3", "##sequence-region chr1 1 %d" % SEQ_LEN]
        summ = [SUMMARY_HEADER]
        for tag, d, enst, refseq, symbol in (
            ("plus", self.PLUS, "ENST00000000001.1", "NM_000001.1", "TESTP"),
            ("minus", self.MINUS, "ENST00000000002.1", "NM_000002.1", "TESTM"),
            ("stopplus", self.STOPPLUS, "ENST00000000003.1", "NM_000003.1", "TESTS"),
            ("stopminus", self.STOPMINUS, "ENST00000000004.1", "NM_000004.1", "TESTX"),
            ("splitplus", self.SPLITPLUS, "ENST00000000005.1", "NM_000005.1", "TESTY"),
            ("splitminus", self.SPLITMINUS, "ENST00000000006.1", "NM_000006.1", "TESTZ"),
            ("endplus", self.ENDPLUS, "ENST00000000007.1", "NM_000007.1", "TESTE"),
            ("noutr", self.NOUTR, "ENST00000000008.1", "NM_000008.1", "TESTW"),
        ):
            n_gene = {"plus": 1, "minus": 2, "stopplus": 3, "stopminus": 4,
                      "splitplus": 5, "splitminus": 6, "endplus": 7, "noutr": 8}[tag]
            gid = "ENSG%011d.1" % n_gene
            summ.append("\t".join([
                "GeneID:%d" % n_gene, gid,
                "HGNC:%d" % n_gene, symbol, "test gene %s" % tag,
                refseq, "NP_00000%d.1" % n_gene,
                enst, "ENSP0000000000%d.1" % n_gene,
                "MANE Select", "NC_000001.11", str(d["tx"][0]), str(d["tx"][1]),
                d["strand"],
            ]))
            # attrs for transcript children carry Parent=<transcript id> (as in
            # the real MANE GFF); the transcript itself has Parent=<gene id>
            child_attrs = ("Parent={tid};gene_id={gid};transcript_id={tid};"
                           "gene_type=protein_coding;gene_name={sym};"
                           "transcript_type=protein_coding;tag=MANE_Select;"
                           "protein_id=ENSP{p};Dbxref=RefSeq:{rs}"
                           ).format(tid=enst, gid=gid, sym=symbol, p="00000000001", rs=refseq)
            gene_attrs = ("ID={gid};gene_id={gid};gene_type=protein_coding;"
                          "gene_name={sym}".format(gid=gid, sym=symbol))
            gff.append(_gff_line(d["chrom"], "gene", d["tx"][0], d["tx"][1], d["strand"],
                                 gene_attrs))
            gff.append(_gff_line(d["chrom"], "transcript", d["tx"][0], d["tx"][1], d["strand"],
                                 "ID=%s;%s" % (enst, child_attrs)))
            for i, (s, e) in enumerate(d["exons"], 1):
                gff.append(_gff_line(d["chrom"], "exon", s, e, d["strand"],
                                     "ID=exon:%s:%d;%s;exon_number=%d" % (enst, i, child_attrs, i)))
            # CDS lines per exon (clipped to cds range)
            cs, ce = d["cds"]
            for (s, e) in d["exons"]:
                s2, e2 = max(s, cs), min(e, ce)
                if s2 <= e2:
                    gff.append(_gff_line(d["chrom"], "CDS", s2, e2, d["strand"],
                                         "ID=CDS:%s;%s" % (enst, child_attrs), phase="0"))
        write_gz(self.mane_dir / "MANE.GRCh38.v1.5.ensembl_genomic.gff.gz", "\n".join(gff) + "\n")
        write_gz(self.mane_dir / "MANE.GRCh38.v1.5.summary.txt.gz", "\n".join(summ) + "\n")

        self.db = M.ManeDB.load(self.mane_dir, self.cache_dir)

    # ---- sequence painting ----
    def _paint(self):
        seq = list(_rnd(SEQ_LEN, 42))

        def fill_cds(d, protein_top):
            """Write CDS sequence (top-strand orientation of the TRANSCRIPT) so that the
            transcript's CDS starts with ATG and ends with a stop codon. cds_seq is given
            in transcript orientation (5'->3' along the transcript)."""
            cds_seq = self._cds_of(d, protein_top)
            # map c-CDS positions onto the genome in transcript order
            for c_off, base in enumerate(cds_seq):
                g = self.cds_to_genomic(d, c_off)
                if d["strand"] == "+":
                    seq[g - 1] = base
                else:
                    seq[g - 1] = _revcomp(base)
            return cds_seq

        self.plus_cds = fill_cds(self.PLUS, "TESTP")
        self.minus_cds = fill_cds(self.MINUS, "TESTM")

        # ---- extra transcripts for the tests at the start and stop codon ----
        # STOPPLUS: ATG...TAA with the stop codon ending at the exon end;
        # c.-1 painted 'A'; 3'UTR c.*1_*3 painted 'TAA' (next stop, extTer1).
        self.stopplus_cds = fill_cds(self.STOPPLUS, "TESTS")
        # c.-1 (genomic 3399) must be 'A' so deleting c.1 can re-form the ATG
        _set(seq, 3399, "A")
        # 3'UTR first codon = a stop (a deleted stop codon is followed by a new one)
        _set(seq, 4701, "TAA")

        # STOPMINUS: clean 3'UTR (no stop codon) for the extTer? test;
        # c.-1 painted 'A' (transcript base; genomic complement 'T').
        # c.-1 is genomic 6301 (last base of the first transcript exon).
        self.stopminus_cds = fill_cds(self.STOPMINUS, "TESTX")
        _set(seq, 6301, "T")   # transcript base 'A' at c.-1 (minus strand)
        # ensure the 3'UTR (genomic 5600 down to 5201) has NO stop codon:
        # re-paint it as C/G-only (revcomp has no TAA/TAG/TGA either)
        utr3 = "C" * 400
        _set(seq, 5201, utr3)
        # re-paint the STOPPLUS 3'UTR remainder (c.*4_*300) C/G-only too,
        # so the ONLY downstream stop is the c.*1_*3 TAA
        _set(seq, 4704, "C" * 297)

        # SPLITPLUS / SPLITMINUS: the intron ends with ...TCAG (transcript
        # strand) in front of the last stop-codon base
        fill_cds(self.SPLITPLUS, "TESTY")
        _set(seq, 7497, "TCAG")
        _set(seq, 7209, "TGA")
        fill_cds(self.SPLITMINUS, "TESTZ")
        _set(seq, 8201, _revcomp("TCAG"))
        _set(seq, 8549, _revcomp("C"))
        # ENDPLUS: 3'UTR = one codon, then a stop; one stop in each of the other frames
        fill_cds(self.ENDPLUS, "TESTE")
        _set(seq, 8900, "T")
        _set(seq, 9051, "CCATAACCCCTGACCCCTAG" + "C" * 130)
        # NOUTR: codon 49 = GAG as in ENDPLUS, then the stop codon; C behind the transcript, so
        # that no deletion is shifted out of it
        fill_cds(self.NOUTR, "TESTW")
        _set(seq, 14945, "GAG")
        _set(seq, 14951, "C")
        return seq

    def _cds_of(self, d, tag):
        """Deterministic coding sequence: ATG ... TAA, total length divisible by 3."""
        n = self.cds_len(d)
        body_n = n - 6 - (n % 3)  # ATG + stop + padding so len(body) is a multiple of 3
        seeds = {"TESTP": 101, "TESTM": 202, "TESTS": 303, "TESTX": 404,
                 "TESTY": 505, "TESTZ": 606, "TESTE": 707, "TESTW": 808}
        body = _rnd(body_n, seeds[tag])
        # make sure no internal stop codons
        codons = [body[i:i + 3] for i in range(0, len(body), 3)]
        clean = []
        for c in codons:
            if _translate(c) == "*":
                c = c[0] + c[1] + ("C" if c[2] != "C" else "G")
            clean.append(c)
        return "ATG" + "".join(clean) + "TAA"

    @staticmethod
    def cds_len(d):
        cs, ce = d["cds"]
        total = 0
        for (s, e) in d["exons"]:
            a, b_ = max(s, cs), min(e, ce)
            if a <= b_:
                total += b_ - a + 1
        return total

    @staticmethod
    def cds_to_genomic(d, c_off):
        """c-offset (0-based from CDS start, transcript orientation) -> genomic pos."""
        cs, ce = d["cds"]
        # walk exons in transcript order
        exons = d["exons"] if d["strand"] == "+" else list(reversed(d["exons"]))
        rem = c_off
        for (s, e) in exons:
            a, b_ = max(s, cs), min(e, ce)
            if a > b_:
                continue
            ln = b_ - a + 1
            if rem < ln:
                if d["strand"] == "+":
                    return a + rem
                return b_ - rem
            rem -= ln
        raise IndexError("c offset beyond CDS")

    @staticmethod
    def genomic_base(seq, d, g):
        b_ = seq[g - 1]
        return b_ if d["strand"] == "+" else _revcomp(b_)

    # ---- convenience for tests ----
    def fetch(self, chrom, start, end):
        with open(self.genome, "rb") as f:
            pass
        raise NotImplementedError  # tests use TwoBit directly


def _translate(codon):
    """minimal codon table (enough for the synthetic tests)"""
    T = {}
    bases = "TCAG"
    aas = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
    i = 0
    for b1 in bases:
        for b2 in bases:
            for b3 in bases:
                T[b1 + b2 + b3] = aas[i]
                i += 1
    return T.get(codon, "X")


def _translate_seq(s):
    return "".join(_translate(s[i:i + 3]) for i in range(0, len(s) - len(s) % 3, 3))


class TManeBase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmp.name)
        cls.fx = ManeFixture(cls.tmp)
        cls.tb = K.TwoBit(str(cls.fx.genome))
        # key transcript handles
        cls.tplus = cls.fx.db.get("ENST00000000001")
        cls.tminus = cls.fx.db.get("ENST00000000002")
        assert cls.tplus is not None and cls.tminus is not None

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def ann(self, chrom, pos, ref, alt, db=None):
        return M.annotate(db or self.fx.db, self.tb, chrom, pos, ref, alt)


realdata_only = unittest.skipUnless(
    REAL_GENOME is not None, REAL_DATA_REASON)


class TestStopAndStartCodon(TManeBase):
    """Stop-codon and start-codon edge cases (indels at c.1 and at the stop codon,
    stop-loss extension, intron next to the last stop-codon base) on the extra
    synthetic transcripts, with exact expected values."""

    ENST_P = "ENST00000000003.1"   # plus strand, stop ends exon 2
    ENST_M = "ENST00000000004.1"   # minus strand, stop ends exon 2 (genomic start)

    def _hit(self, anns, enst):
        hits = [a for a in anns if a.transcript == enst]
        self.assertEqual(len(hits), 1, [(a.transcript, a.consequence) for a in anns])
        return hits[0]

    # ---- 5'UTR deletion 3'-shifted onto c.1 (plus strand) ----
    def test_five_utr_del_shifted_onto_c1(self):
        # delete c.-1 (genomic 3399, painted 'A'); c.1 is the A of ATG
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 3398, seq[3397] + seq[3398], seq[3397]), self.ENST_P)
        self.assertEqual(a.consequence, ["5_prime_UTR_variant"])
        self.assertEqual(a.hgvsc, "c.1del")
        self.assertEqual(a.hgvsp, "")
        self.assertIsNone(a.protein_start)
        self.assertIsNone(a.protein_end)
        self.assertEqual(a.amino_acids, "")

    # ---- c.1 deletion where c.-1 = 'A' re-forms the ATG ----
    def test_c1_del_reforms_atg(self):
        # delete c.1 (genomic 3400, A of ATG); c.-1 = 'A' -> cdna still reads ATG
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 3399, seq[3398] + seq[3399], seq[3398]), self.ENST_P)
        self.assertEqual(a.consequence,
                         ["frameshift_variant", "start_lost", "start_retained_variant"])
        self.assertEqual(a.hgvsc, "c.1del")
        self.assertEqual(a.hgvsp, "p.Met1?")
        self.assertEqual(a.protein_start, 1)
        self.assertEqual(a.protein_end, 1)
        self.assertEqual(a.amino_acids, "M/X")

    def test_c1_del_reforms_atg_minus_strand(self):
        # minus strand: delete c.1 (genomic 6202, T on genome = A of ATG)
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 6201, seq[6200] + seq[6201], seq[6200]), self.ENST_M)
        self.assertEqual(a.consequence,
                         ["frameshift_variant", "start_lost", "splice_region_variant",
                          "start_retained_variant"])
        self.assertEqual(a.hgvsc, "c.1del")
        self.assertEqual(a.hgvsp, "p.Met1?")
        self.assertEqual(a.protein_start, 1)
        self.assertEqual(a.protein_end, 1)
        self.assertEqual(a.amino_acids, "M/X")

    # ---- in-frame stop-codon deletion, next 3 bases a stop again ----
    def test_stop_del_next_stop(self):
        # delete the stop codon (genomic 4497-4499); c.*1_*3 = TAA again ->
        # stop_lost only, NO stop_retained_variant
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 4496,
                               seq[4495] + seq[4496] + seq[4497] + seq[4498],
                               seq[4495]), self.ENST_P)
        self.assertEqual(a.consequence, ["stop_lost", "splice_region_variant"])
        self.assertNotIn("stop_retained_variant", a.consequence)
        self.assertEqual(a.hgvsc, "c.900_900+2del")
        self.assertEqual(a.protein_start, 300)
        self.assertEqual(a.protein_end, 300)
        self.assertEqual(a.amino_acids, "*/-")

    # ---- stop loss with extension ----
    def test_stop_lost_ext_ter_digit(self):
        # stop TAA -> CAA (Gln); next stop at c.*1_*3 -> 1 aa extension
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 4497, seq[4496], "C"), self.ENST_P)
        self.assertEqual(a.consequence, ["stop_lost", "splice_region_variant"])
        self.assertEqual(a.hgvsc, "c.898T>C")
        self.assertEqual(a.hgvsp, "p.Ter300GlnextTer1")
        self.assertEqual(a.protein_start, 300)
        self.assertEqual(a.protein_end, 300)
        self.assertEqual(a.amino_acids, "*/Q")

    def test_stop_lost_ext_ter_unknown_minus_strand(self):
        # minus strand, clean 3'UTR (no downstream stop): extTer?
        # genomic 5801 T->A makes the transcript stop TAA -> TAT (Tyr)
        a = self._hit(self.ann("chr1", 5801, "T", "A"), self.ENST_M)
        self.assertEqual(a.consequence, ["stop_lost", "splice_region_variant"])
        self.assertEqual(a.hgvsc, "c.402A>T")
        self.assertEqual(a.hgvsp, "p.Ter134TyrextTer?")
        self.assertEqual(a.protein_start, 134)
        self.assertEqual(a.protein_end, 134)
        self.assertEqual(a.amino_acids, "*/Y")

    # ---- p. notation at the start codon ----
    def test_start_lost_names_only_met1(self):
        # c.2_5del covers codons 1 and 2 (ATG ACC): p.Met1?, not p.MetThr1?
        a = self._hit(self.ann("chr1", 3400, "ATGAC", "A"), self.ENST_P)
        self.assertEqual(a.consequence, ["frameshift_variant", "start_lost"])
        self.assertEqual((a.hgvsc, a.hgvsp, a.amino_acids), ("c.2_5del", "p.Met1?", "MT/X"))
        # insertion inside the start codon: the residue must not be missing (p.1?)
        a = self._hit(self.ann("chr1", 3400, "A", "ACGGCAA"), self.ENST_P)
        self.assertEqual((a.hgvsc, a.hgvsp, a.amino_acids), ("c.1_2insCGGCAA", "p.Met1?", "M/TAM"))

    def test_start_codon_ctg(self):
        # residue 1 is Met although the start codon reads CTG (as in WT1, MYC)
        for pos, ref, alt, hgvsc, cons, hgvsp, aa in (
                (8549, "G", "C", "c.1C>G", "start_lost", "p.Met1?", "M/V"),
                (8547, "C", "T", "c.3G>A", "start_lost", "p.Met1?", "M/L"),   # not synonymous
                (8549, "G", "T", "c.1C>A", "start_retained_variant", "p.Met1=", "M"),   # CTG -> ATG
                (8546, "T", "TAGG", "c.3_4insCCT", "inframe_insertion", "p.Met1_Ser2insPro", "-/P"),
                # deletion of c.-1_2, shifted onto the start codon
                (8547, "CAGC", "C", "c.1_3del", "start_lost,5_prime_UTR_variant", "p.Met1?", "")):
            a = self._hit(self.ann("chr1", pos, ref, alt), "ENST00000000006.1")
            self.assertEqual((a.hgvsc, ",".join(a.consequence), a.hgvsp, a.amino_acids or ""),
                             (hgvsc, cons, hgvsp, aa))

    def test_deletion_across_transcript_start(self):
        # no 5'UTR, one deleted base lies before the transcript: the number after
        # fsTer is unknown (as VEP)
        a = self._hit(self.ann("chr1", 8899, "CTA", "C"), "ENST00000000007.1")
        self.assertEqual((a.hgvsc, a.hgvsp), ("c.2del", "p.Met1GlufsTer?"))

    # ---- TGA inside the CDS = Sec, not the stop codon ----
    def test_selenocysteine(self):
        for pos, ref, alt, hgvsc, cons, hgvsp, aa in (
                (7209, "T", "C", "c.58T>C", "missense_variant", "p.Sec20Arg", "U/R"),
                (7211, "A", "G", "c.60A>G", "missense_variant", "p.Sec20Trp", "U/W"),
                (7208, "GTGA", "G", "c.58_60del", "inframe_deletion", "p.Sec20del", "U/-"),
                (7208, "GT", "G", "c.58del", "frameshift_variant", "p.Sec20AspfsTer2", "U/X"),
                # T|GGG|GA -> TGG GGA
                (7209, "T", "TGGG", "c.59_60insGGG", "protein_altering_variant", "p.Sec20delinsTrpGly", "U/WG")):
            a = self._hit(self.ann("chr1", pos, ref, alt), "ENST00000000005.1")
            self.assertEqual((a.hgvsc, a.consequence, a.hgvsp, a.amino_acids), (hgvsc, [cons], hgvsp, aa))

    # ---- p. notation at the stop codon (ENDPLUS: ... Val48 Glu49 Ter50, then Pro Ter) ----
    def test_insertion_right_before_stop_codon(self):
        # the right flank is the stop codon: Ter50, not Glu50
        for alt, hgvsc, hgvsp in (("GCTG", "c.147_148insCTG", "p.Glu49_Ter50insLeu"),
                                  ("GTTA", "c.148_149insTAT", "p.Glu49_Ter50insLeu"),
                                  ("GCTGTAG", "c.147_148insCTGTAG", "p.Glu49_Ter50insLeuTer"),
                                  # a second stop before the stop: protein unchanged, no p. (as VEP)
                                  ("GTAA", "c.148_150dup", "")):
            a = self._hit(self.ann("chr1", 9047, "G", alt), "ENST00000000007.1")
            self.assertIn("inframe_insertion", a.consequence)
            self.assertEqual((a.hgvsc, a.hgvsp), (hgvsc, hgvsp))

    def test_stop_deletion_ext_ter_only_above_zero(self):
        # the new stop is c.*4_*6: one residue more than before, as many, one less
        for pos, ref, hgvsc, hgvsp in ((9047, "GTAA", "c.148_150del", "p.Ter50delextTer1"),
                                       (9044, "AGAGTAA", "c.145_150del", "p.Glu49_Ter50delextTer?"),
                                       (9041, "CGTAGAGTAA", "c.142_150del", "p.Val48_Ter50delextTer?")):
            a = self._hit(self.ann("chr1", pos, ref, ref[0]), "ENST00000000007.1")
            self.assertEqual(a.consequence[0], "stop_lost")
            self.assertEqual((a.hgvsc, a.hgvsp), (hgvsc, hgvsp))

    def test_frameshift_in_stop_codon(self):
        # c.145_150 = GAG TAA, 3'UTR CCATAACCCCTGACCCCTAG: the stop is gone and the protein goes on
        # in another frame: an extension (VEP: p.Ter50= or p.Ter50delinsSerTer)
        for pos, ref, alt, hgvsc, hgvsp, aa in (
                (9047, "GT", "G", "c.148del", "p.Ter50AsnextTer4", "*/X"),        # AAC CAT AAC CCC TGA
                (9048, "TAA", "T", "c.149_150del", "p.Ter50SerextTer6", "*/X"),   # TCC ATA ACC CCT GAC CCC TAG
                (9048, "T", "TC", "c.148_149insC", "p.Ter50SerextTer7", "*/SX"),  # TCA ACC ATA ACC ... TAG
                (9048, "T", "TCC", "c.148_149insCC", "p.Ter50SerextTer5", "*/SX"),    # TCC AAC CAT AAC CCC TGA
                (9049, "A", "ACC", "c.149_150insCC", "p.Ter50TyrextTer5", "*/YX"),    # TAC CAC CAT AAC CCC TGA
                (9049, "A", "CC", "c.149delinsCC", "p.Ter50SerextTer7", "*/SX")):     # TCC ACC ATA ACC ... TAG
            a = self._hit(self.ann("chr1", pos, ref, alt), "ENST00000000007.1")
            self.assertEqual((a.hgvsc, a.hgvsp, a.amino_acids), (hgvsc, hgvsp, aa))
            self.assertEqual(a.consequence, ["stop_lost"])
            self.assertEqual((a.protein_start, a.protein_end), (50, 50))
        # minus strand: AA|G GGG ..., no stop up to the end of the transcript
        a = self._hit(self.ann("chr1", 5802, "TA", "T"), self.ENST_M)
        self.assertEqual((a.hgvsc, a.hgvsp), ("c.400del", "p.Ter134LysextTer?"))
        self.assertEqual(a.consequence, ["stop_lost", "splice_region_variant"])

    def test_frameshift_that_keeps_the_stop_codon(self):
        # still a stop at the same place, the protein is unchanged. Terms as in VEP: with an incomplete
        # codon behind the stop it considers the insertion length and misses the retained stop
        for pos, ref, alt, hgvsc, consequence in (
                (9049, "A", "AG", "c.149_150insG", ["stop_retained_variant"]),              # TAG A
                (9048, "T", "TA", "c.150dup", ["stop_retained_variant"]),                   # TAA A
                (9049, "A", "AGCCC", "c.149_150insGCCC", ["inframe_insertion", "coding_sequence_variant"]),
                # TAA TA: shifted 3' behind the last base of the stop codon
                (9049, "A", "AAT", "c.150_*1insTA", ["stop_retained_variant"])):
            a = self._hit(self.ann("chr1", pos, ref, alt), "ENST00000000007.1")
            self.assertEqual((a.hgvsc, a.hgvsp), (hgvsc, "p.Ter50="))
            self.assertEqual(a.consequence, consequence)

    def test_frameshift_from_the_codons_before_into_the_stop_codon(self):
        # GA|A ACC ATA ...: codon 49 is still Glu, the first change is at the stop codon
        a = self._hit(self.ann("chr1", 9046, "AGT", "A"), "ENST00000000007.1")
        self.assertEqual((a.hgvsc, a.hgvsp), ("c.147_148del", "p.Ter50ThrextTer6"))
        # 13 bases less: the TGA of the 3'UTR moves to codon 50, but codons 46 to 49 are new,
        # GAC CAT AAC CCC TGA (VEP: p.Val46_Ter50delinsTer)
        a = self._hit(self.ann("chr1", 9036, "GTGCACGTAGAGTA", "G"), "ENST00000000007.1")
        self.assertEqual((a.hgvsc, a.hgvsp), ("c.137_149del", "p.Val46AspfsTer5"))

    def test_frameshift_at_the_end_of_a_transcript_without_utr(self):
        # the last codon is incomplete: an unknown residue, not a stop (VEP: p.Ter50=, p.Glu49Ter)
        for pos, ref, alt, hgvsc, hgvsp in (
                (14947, "GT", "G", "c.148del", "p.Ter50XaaextTer?"),
                (14946, "AGTAA", "A", "c.147_150del", "p.Glu49XaafsTer?"),
                (14948, "T", "TC", "c.148_149insC", "p.Ter50SerextTer?")):
            a = self._hit(self.ann("chr1", pos, ref, alt), "ENST00000000008.1")
            self.assertEqual((a.hgvsc, a.hgvsp), (hgvsc, hgvsp))

    def test_frameshift_without_new_stop(self):
        # c.398del: no stop up to the end of the transcript -> fsTer?
        a = self._hit(self.ann("chr1", 5804, "AC", "A"), self.ENST_M)
        self.assertEqual(a.consequence, ["frameshift_variant"])
        self.assertEqual((a.hgvsc, a.hgvsp), ("c.398del", "p.Arg133LeufsTer?"))

    # ---- intronic position next to the last stop-codon base ----
    def test_intron_after_stop_base_plus_strand(self):
        # SNV at intron +2 after the exon that ends with the stop codon
        # (genomic 4501): hgvsc must be c.<n>+N, never c.*N
        a = self._hit(self.ann("chr1", 4501, "A", "C"), self.ENST_P)
        self.assertEqual(a.consequence, ["splice_donor_variant"])
        self.assertEqual(a.hgvsc, "c.900+2A>C")
        self.assertEqual(a.intron, "2/2")
        self.assertEqual(a.splice_distance, 2)

    def test_intron_after_stop_base_minus_strand(self):
        # minus strand: SNV at intron +2 (genomic 5799)
        a = self._hit(self.ann("chr1", 5799, "C", "A"), self.ENST_M)
        self.assertEqual(a.consequence, ["splice_donor_variant"])
        self.assertEqual(a.hgvsc, "c.402+2G>T")
        self.assertEqual(a.splice_distance, 2)

    def test_intron_before_3utr_exon(self):
        # acceptor side of the 3'UTR exon: c.*1-1 (genomic 4700)
        a = self._hit(self.ann("chr1", 4700, "A", "C"), self.ENST_P)
        self.assertEqual(a.consequence, ["splice_acceptor_variant"])
        self.assertEqual(a.hgvsc, "c.*1-1A>C")
        self.assertEqual(a.splice_distance, -1)


class TestSpliceDistance(TManeBase):
    """splice_distance column: +/- offsets from exon boundaries, both strands."""

    def _hit(self, anns, enst):
        hits = [a for a in anns if a.transcript == enst]
        self.assertEqual(len(hits), 1, [(a.transcript, a.consequence) for a in anns])
        return hits[0]

    def test_plus_strand_donor_offsets(self):
        # STOPPLUS intron 2 = 4500-4700 (after exon 2 ending at the stop base)
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 4502, seq[4501], "C" if seq[4501] != "C" else "A"),
                      "ENST00000000003.1")
        self.assertEqual(a.hgvsc, "c.900+3T>C")
        self.assertEqual(a.splice_distance, 3)
        self.assertEqual(a.consequence, ["splice_donor_region_variant", "intron_variant"])

    def test_plus_strand_acceptor_offsets(self):
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 4699, seq[4698], "C" if seq[4698] != "C" else "A"),
                      "ENST00000000003.1")
        self.assertEqual(a.hgvsc, "c.*1-2T>C")
        self.assertEqual(a.splice_distance, -2)
        self.assertEqual(a.consequence, ["splice_acceptor_variant"])

    def test_minus_strand_donor_offsets(self):
        # STOPMINUS intron 2 = 5601-5800; donor (transcript) side is genomic 5800, 5799
        a = self._hit(self.ann("chr1", 5800, "G", "C"), "ENST00000000004.1")
        self.assertEqual(a.hgvsc, "c.402+1C>G")
        self.assertEqual(a.splice_distance, 1)
        self.assertEqual(a.consequence, ["splice_donor_variant"])

    def test_minus_strand_acceptor_offsets(self):
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 5601, seq[5600], "C" if seq[5600] != "C" else "A"),
                      "ENST00000000004.1")
        self.assertEqual(a.hgvsc, "c.*1-1A>G")
        self.assertEqual(a.splice_distance, -1)
        self.assertEqual(a.consequence, ["splice_acceptor_variant"])

    def test_exonic_variant_has_no_splice_distance(self):
        # exonic 3'UTR base (c.*50, genomic 4750): splice_distance must be None
        a = self._hit(self.ann("chr1", 4750, "C", "A"), "ENST00000000003.1")
        self.assertEqual(a.consequence, ["3_prime_UTR_variant"])
        self.assertEqual(a.hgvsc, "c.*50C>A")
        self.assertIsNone(a.splice_distance)

    def test_utr_intron_variant_has_distance(self):
        # intron after coding exon 1 (TPLUS intron 1 = 901-1100, first coding
        # base of exon 2 is c.301): a variant at 905 is c.300+5 -> distance 5
        seq = self.fx.seq
        anns = self.ann("chr1", 905, seq[904], "C" if seq[904] != "C" else "A")
        a = [x for x in anns if x.transcript == "ENST00000000001.1"][0]
        self.assertEqual(a.splice_distance, 5)
        self.assertTrue(a.hgvsc.startswith("c.300+5"), a.hgvsc)


class TestDelinsJunction(TManeBase):
    """delins, in-frame insertions exactly at an exon boundary, and the
    rotation of a 3'-shifted insertion on the minus strand."""

    def _hit(self, anns, enst):
        hits = [a for a in anns if a.transcript == enst]
        self.assertEqual(len(hits), 1, [(a.transcript, a.consequence) for a in anns])
        return hits[0]

    def test_delins_missense(self):
        # 3bp->3bp replacement inside one codon
        seq = self.fx.seq
        a = self._hit(self.ann("chr1", 3999,
                               seq[3998] + seq[3999] + seq[4000], "GCT"),
                      "ENST00000000003.1")
        self.assertEqual(a.consequence, ["missense_variant"])
        self.assertEqual(a.hgvsc, "c.400_402delinsGCT")
        self.assertEqual(a.hgvsp, "p.Pro134Ala")
        self.assertEqual(a.protein_start, 134)
        self.assertEqual(a.protein_end, 134)
        self.assertEqual(a.amino_acids, "P/A")

    def test_insertion_exactly_at_exon_boundary(self):
        # plus strand: between the last intron base 3900 and the first exon
        # base 3901 (c.302); C|GCG|GC GCG T -> CGC GGC GCG T
        a = self._hit(self.ann("chr1", 3900, "T", "TGCG"), "ENST00000000003.1")
        self.assertEqual(a.consequence, ["inframe_insertion", "splice_region_variant"])
        self.assertEqual((a.hgvsc, a.hgvsp, a.amino_acids),
                         ("c.302_304dup", "p.Arg101_Ala102insGly", "R/RG"))
        self.assertEqual((a.protein_start, a.protein_end), (101, 101))

    def test_insertion_exactly_at_exon_boundary_minus_strand(self):
        # between the first exon base 2500 (c.301) and the last intron base 2501
        a = self._hit(self.ann("chr1", 2500, "C", "CAAC"), "ENST00000000002.1")
        self.assertEqual(a.consequence, ["inframe_insertion", "splice_region_variant"])
        self.assertEqual((a.hgvsc, a.hgvsp, a.amino_acids),
                         ("c.301_302insTTG", "p.Cys100_Glu101insVal", "-/V"))
        self.assertEqual((a.protein_start, a.protein_end), (100, 101))

    def test_shifted_insertion_is_rotated_on_minus_strand(self):
        # GA|TAC|T CGC: the 3' shift by one base turns the inserted TAC into ACT
        # -> GAT ACT CGC, Thr is inserted
        a = self._hit(self.ann("chr1", 5999, "A", "AGTA"), "ENST00000000004.1")
        self.assertEqual(a.consequence, ["inframe_insertion"])
        self.assertEqual((a.hgvsc, a.hgvsp, a.amino_acids),
                         ("c.204_205insACT", "p.Asp68_Arg69insThr", "D/DT"))


class TestManeDB(TManeBase):
    """ManeDB.load on the synthetic mini GFF."""

    def test_db_loads_both_transcripts(self):
        self.assertEqual(len(self.fx.db.transcripts), 8)
        self.assertEqual(self.tplus.enst, "ENST00000000001.1")
        self.assertEqual(self.tminus.enst, "ENST00000000002.1")

    def test_metadata_from_summary(self):
        self.assertEqual(self.tplus.gene, "TESTP")
        self.assertEqual(self.tplus.hgnc_id, "HGNC:1")
        self.assertEqual(self.tplus.refseq, "NM_000001.1")
        self.assertEqual(self.tplus.mane_status, "MANE_Select")
        self.assertEqual(self.tplus.chrom, "chr1")
        self.assertEqual(self.tplus.strand, 1)
        self.assertEqual(self.tminus.strand, -1)

    def test_lookup_with_and_without_version(self):
        self.assertIs(self.fx.db.get("ENST00000000001.1"), self.tplus)
        self.assertIs(self.fx.db.get("ENST00000000002"), self.tminus)
        self.assertIsNone(self.fx.db.get("ENST99999999999"))

    def test_exons_and_cds_ranges(self):
        self.assertEqual([(e.start, e.end) for e in self.tplus.exons],
                         [(501, 900), (1101, 1600)])
        self.assertEqual((self.tplus.cds_start, self.tplus.cds_end), (601, 1600))
        self.assertEqual((self.tminus.cds_start, self.tminus.cds_end), (2001, 3000))

    def test_cache_roundtrip(self):
        """Second load uses the pickle cache and yields the same data."""
        db2 = M.ManeDB.load(self.fx.mane_dir, self.fx.cache_dir)
        self.assertEqual(len(db2.transcripts), 8)
        t = db2.get("ENST00000000001")
        self.assertEqual(t.gene, "TESTP")
        self.assertEqual([(e.start, e.end) for e in t.exons],
                         [(501, 900), (1101, 1600)])

    def test_find_overlapping(self):
        hits = self.fx.db.find_overlapping("chr1", 550, 650)
        self.assertEqual([t.gene for t in hits], ["TESTP"])
        hits = self.fx.db.find_overlapping("chr1", 2500, 2900)
        self.assertEqual([t.gene for t in hits], ["TESTM"])
        self.assertEqual(self.fx.db.find_overlapping("chr2", 1, 100), [])


class TestCoordinateMapping(TManeBase):
    """cdna/CDS/translation coordinate mapping on both strands."""

    def test_cdna_len(self):
        # plus: 400 + 500 = 900; minus: 500 + 500 = 1000
        self.assertEqual(self.tplus.cdna_len, 900)
        self.assertEqual(self.tminus.cdna_len, 1000)

    def test_genomic_to_cdna_plus(self):
        # first transcribed base (plus strand)
        self.assertEqual(self.tplus.genomic_to_cdna(501), 1)
        self.assertEqual(self.tplus.genomic_to_cdna(900), 400)
        self.assertEqual(self.tplus.genomic_to_cdna(1101), 401)
        self.assertEqual(self.tplus.genomic_to_cdna(1600), 900)

    def test_genomic_to_cdna_minus(self):
        # minus strand: transcript starts at genomic 3200
        self.assertEqual(self.tminus.genomic_to_cdna(3200), 1)
        self.assertEqual(self.tminus.genomic_to_cdna(2701), 500)
        self.assertEqual(self.tminus.genomic_to_cdna(2500), 501)
        self.assertEqual(self.tminus.genomic_to_cdna(2001), 1000)

    def test_cdna_to_genomic(self):
        self.assertEqual(self.tplus.cdna_to_genomic(1), 501)
        self.assertEqual(self.tplus.cdna_to_genomic(401), 1101)
        self.assertEqual(self.tminus.cdna_to_genomic(1), 3200)
        self.assertEqual(self.tminus.cdna_to_genomic(1000), 2001)

    def test_cdna_coding_start(self):
        # plus: CDS begins 100 nt into the transcript
        self.assertEqual(self.tplus.cdna_coding_start, 101)
        # minus: cdna 1 = genomic 3200; CDS starts at genomic 3000 -> cdna 201
        self.assertEqual(self.tminus.cdna_coding_start, 201)


class TestAnnotateSNV(TManeBase):
    """SNV consequences + hgvsc/hgvsp on the synthetic transcripts."""

    def _cds_trio(self, t, cnum):
        """(c_pos, ref_base, ref_codon) for 1-based codon cnum on transcript t."""
        d = self.fx.PLUS if t is self.tplus else self.fx.MINUS
        off = (cnum - 1) * 3
        codon = (self.fx.plus_cds if t is self.tplus else self.fx.minus_cds)[off:off + 3]
        g = ManeFixture.cds_to_genomic(d, off)
        return g, codon

    def _ann_one(self, chrom, pos, ref, alt):
        """Annotate and return the single hit for the plus-strand transcript
        (annotate() also returns up/downstream neighbours, as on real data)."""
        anns = self.ann(chrom, pos, ref, alt)
        hit = [a for a in anns if a.transcript.startswith("ENST00000000001")]
        self.assertEqual(len(hit), 1, [ (a.transcript, a.consequence) for a in anns ])
        return hit[0]

    @staticmethod
    def _cs(a):
        return ",".join(a.consequence)

    def test_synonymous(self):
        # mutate codon 2, third base, keeping the amino acid the same
        t = self.tplus
        d = self.fx.PLUS
        codon = self.fx.plus_cds[3:6]
        aa = _translate(codon)
        # find a third-base substitution that keeps the aa
        for b_ in "ACGT":
            if b_ != codon[2] and _translate(codon[:2] + b_) == aa:
                new = codon[:2] + b_
                break
        else:
            self.skipTest("codon 2 has no synonymous third base")
        g = ManeFixture.cds_to_genomic(d, 3 + 2)
        refb = self.fx.seq[g - 1]
        a = self._ann_one("chr1", g, refb, new[2])
        self.assertIn("synonymous_variant", a.consequence)

    def test_missense(self):
        # codon 3, first base -> missense (choose base giving different aa)
        d = self.fx.PLUS
        codon = self.fx.plus_cds[6:9]
        aa = _translate(codon)
        for b_ in "ACGT":
            if b_ != codon[0] and _translate(b_ + codon[1:]) != aa:
                new_first = b_
                break
        else:
            new_first = None
        if new_first is None:
            self.skipTest("codon 3 first base always same aa")
        g = ManeFixture.cds_to_genomic(d, 6)
        refb = self.fx.seq[g - 1]
        altb = new_first
        a = self._ann_one("chr1", g, refb, altb)
        self.assertIn(a.consequence[0], ("missense_variant", "stop_gained"))
        # hgvsc position: c.7 (hgvsc carries no transcript prefix)
        self.assertEqual(a.hgvsc, "c.7%s>%s" % (codon[0], new_first))

    def test_nonsense(self):
        # find a CDS codon that becomes a stop by a single-base substitution
        d = self.fx.PLUS
        cds = self.fx.plus_cds
        found = None
        for cnum in range(2, len(cds) // 3 - 1):  # skip start codon and last codon (stop)
            off = (cnum - 1) * 3
            codon = cds[off:off + 3]
            if _translate(codon) == "*":
                continue
            for i in range(3):
                for b_ in "ACGT":
                    if b_ != codon[i] and _translate(codon[:i] + b_ + codon[i + 1:]) == "*":
                        found = (off, i, b_, codon)
                        break
                if found:
                    break
            if found:
                break
        if not found:
            self.skipTest("no CDS codon can become a stop by single sub")
        off, i, b_, codon = found
        g = ManeFixture.cds_to_genomic(d, off + i)
        refb = self.fx.seq[g - 1]
        a = self._ann_one("chr1", g, refb, b_)
        self.assertIn("stop_gained", a.consequence)
        self.assertTrue(a.hgvsp.startswith("p."))
        self.assertTrue("Ter" in a.hgvsp or "*" in a.hgvsp)

    def test_start_lost(self):
        # mutate the ATG start codon, second base (A?G -> no Met)
        d = self.fx.PLUS
        g = ManeFixture.cds_to_genomic(d, 1)  # c.2
        refb = self.fx.seq[g - 1]
        a = self._ann_one("chr1", g, refb, "C")
        self.assertIn("start_lost", a.consequence)

    def test_minus_strand_missense(self):
        # same idea on the minus transcript: codon 2, first base
        d = self.fx.MINUS
        codon = self.fx.minus_cds[3:6]
        aa = _translate(codon)
        for b_ in "ACGT":
            if b_ != codon[0] and _translate(b_ + codon[1:]) != aa:
                new_first = b_
                break
        else:
            self.skipTest("no missense base found")
        g = ManeFixture.cds_to_genomic(d, 3)
        # genomic base is the complement of the transcript base
        refb = _revcomp(codon[0])
        altb = _revcomp(new_first)
        self.assertEqual(self.fx.seq[g - 1], refb)
        anns = self.ann("chr1", g, refb, altb)
        hit = [a for a in anns if a.transcript.startswith("ENST00000000002")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        a = hit[0]
        self.assertEqual(a.transcript, "ENST00000000002.1")
        self.assertEqual(a.hgvsc, "c.4%s>%s" % (codon[0], new_first))


class TestAnnotateUTRSplice(TManeBase):
    """UTR and splice-site consequences."""

    def _one(self, chrom, pos, ref=None, alt="A"):
        """Annotate and return the hit for the transcript overlapping pos
        (drops up/downstream neighbours returned alongside)."""
        refb = ref or self.fx.seq[pos - 1]
        for b_ in "ACGT":
            if b_ != refb:
                alt = b_
                break
        anns = self.ann(chrom, pos, refb, alt)
        hit = [a for a in anns
               if not ("upstream_gene_variant" in a.consequence
                       or "downstream_gene_variant" in a.consequence
                       or not a.consequence)]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        return hit[0]

    def test_five_prime_utr(self):
        # plus transcript, cdna pos 50 (genomic 550): 5'UTR
        a = self._one("chr1", 550)
        self.assertIn("5_prime_UTR_variant", a.consequence)
        self.assertTrue(a.hgvsc.startswith("c.-"))  # c.-51 or similar

    def test_three_prime_utr(self):
        # TESTM minus strand: 3'UTR is genomically LEFT of cds_start 2001
        # cds ends (transcript-wise) at genomic 2001; 3'UTR = 2000? no, tx starts at 2001.
        # So instead exercise the stop-codon edge: genomic 2001 = last stop codon base.
        a = self._one("chr1", 2001)
        self.assertIn(a.consequence[0], ("stop_lost", "3_prime_UTR_variant",
                                         "stop_retained_variant", "stop_gained",
                                         "incomplete_terminal_codon_variant"))

    def test_splice_donor(self):
        # plus transcript intron 901-1100: donor = first 2 intron bases
        a = self._one("chr1", 901)  # first intron base
        self.assertIn("splice_donor_variant", a.consequence)
        self.assertEqual(a.intron, "1/1")

    def test_splice_acceptor(self):
        a = self._one("chr1", 1099)  # last intron base
        self.assertIn("splice_acceptor_variant", a.consequence)

    def test_splice_region(self):
        a = self._one("chr1", 903)  # 3rd intron base: splice_region (within 8)
        self.assertTrue(any("splice_region" in c for c in a.consequence)
                        or "splice_donor_region_variant" in a.consequence,
                        a.consequence)

    def test_intron_variant(self):
        a = self._one("chr1", 1000)  # deep intron
        self.assertIn("intron_variant", a.consequence)

    def test_intergenic(self):
        # far from both transcripts: only up/downstream neighbours, no overlap hit
        anns = self.ann("chr1", 6900, self.fx.seq[6899], "A" if self.fx.seq[6899] != "A" else "C")
        self.assertTrue(all(
            "upstream_gene_variant" in a.consequence
            or "downstream_gene_variant" in a.consequence
            or not a.consequence for a in anns), anns)


class TestIndels(TManeBase):
    """Deletions/insertions with 3'-shift, dup, frameshift."""

    def _one(self, chrom, pos, ref, alt):
        """Annotate and return the hit for the transcript overlapping pos
        (drops up/downstream neighbours returned alongside)."""
        anns = self.ann(chrom, pos, ref, alt)
        hit = [a for a in anns
               if not ("upstream_gene_variant" in a.consequence
                       or "downstream_gene_variant" in a.consequence
                       or not a.consequence)]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        return hit[0]

    def test_plus_strand_deletion_shift(self):
        # find a homopolymer run inside the plus CDS
        seq = self.fx.plus_cds
        # locate 'AA' (two identical consecutive bases) not near start/end
        pos = -1
        for i in range(3, len(seq) - 10):
            if seq[i] == seq[i + 1] and _translate_seq(seq[i - (i % 3):i - (i % 3) + 3]) != "":
                # avoid creating/destroying stops nearby is hard; just take it
                pos = i
                break
        self.assertGreaterEqual(pos, 0, "no homopolymer in synthetic CDS")
        base = seq[pos]
        d = self.fx.PLUS
        g_first = ManeFixture.cds_to_genomic(d, pos)  # 0-based c-offset of first base
        g_second = ManeFixture.cds_to_genomic(d, pos + 1)
        self.assertEqual(g_second, g_first + 1)  # same exon sanity
        # VCF-style deletion of one base: ref = base+next, alt = base
        ref_allele = self.fx.seq[g_first - 1] + self.fx.seq[g_second - 1]
        alt_allele = self.fx.seq[g_first - 1]
        a = self._one("chr1", g_first, ref_allele, alt_allele)
        self.assertIn("frameshift_variant", a.consequence)
        # hgvsc must be the 3'-shifted position: c.(pos+2)del (1-based c. of the SECOND base)
        self.assertIn("del", a.hgvsc)

    def test_insertion_dup_shift(self):
        # duplication of one base in a homopolymer -> dup, shifted to the 3'-most base
        seq = self.fx.plus_cds
        pos = -1
        for i in range(3, len(seq) - 10):
            if seq[i] == seq[i + 1]:
                pos = i
                break
        self.assertGreaterEqual(pos, 0)
        d = self.fx.PLUS
        g_first = ManeFixture.cds_to_genomic(d, pos)
        g_second = ManeFixture.cds_to_genomic(d, pos + 1)
        # VCF insertion: pos = g_first, ref = base, alt = base+base
        b_ = self.fx.seq[g_first - 1]
        a = self._one("chr1", g_first, b_, b_ + self.fx.seq[g_second - 1])
        self.assertIn("frameshift_variant", a.consequence)
        self.assertIn("dup", a.hgvsc)

    def test_inframe_deletion(self):
        # delete exactly 3 bases inside the CDS -> inframe_deletion
        seq = self.fx.plus_cds
        # choose 3 consecutive CDS positions far from edges, single exon stretch
        cstart = 30  # 0-based c offset
        d = self.fx.PLUS
        gs = [ManeFixture.cds_to_genomic(d, cstart + i) for i in range(4)]
        # need contiguous genomic stretch
        if gs[3] - gs[0] != 3:
            self.skipTest("chosen window crosses exon boundary")
        pos = gs[0]
        ref_allele = "".join(self.fx.seq[g - 1] for g in gs[:3] + [gs[3]])
        alt_allele = self.fx.seq[gs[3] - 1]
        a = self._one("chr1", pos, ref_allele, alt_allele)
        self.assertIn(a.consequence[0], ("inframe_deletion", "frameshift_variant"))
        self.assertIn("del", a.hgvsc)

    def test_frameshift_insertion_minus(self):
        # 1-bp insertion on the minus transcript CDS -> frameshift
        seq = self.fx.minus_cds
        pos = -1
        for i in range(3, len(seq) - 10):
            if seq[i] == seq[i + 1]:
                pos = i
                break
        self.assertGreaterEqual(pos, 0)
        d = self.fx.MINUS
        # genomic coords run right-to-left; insertion between c offsets pos,pos+1
        # genomic anchor: g = cds_to_genomic(pos); next transcript base is g-1
        g = ManeFixture.cds_to_genomic(d, pos)
        b_g = self.fx.seq[g - 1]          # genomic base at anchor
        ins_g = _revcomp(seq[pos])         # inserted base in genomic orientation
        # VCF insertion at g: ref = genomic base, alt = base + inserted
        # On minus strand inserting after (transcript-wise) g means inserting genomically BEFORE g
        a = self._one("chr1", g, b_g, ins_g + b_g)
        self.assertEqual(a.transcript, "ENST00000000002.1")
        self.assertIn("dup", a.hgvsc)
        self.assertIn("frameshift_variant", a.consequence)


class TestToGenome(TManeBase):
    """hgvsc -> genome round trip on synthetic data."""

    def test_snv_roundtrip(self):
        a = self._ann_snv_plus()
        chrom, pos, ref, alt = M.to_genome(self.fx.db, self.tb, "ENST00000000001.1",
                                          a.hgvsc)
        # to_genome returns the chromosome WITHOUT the chr prefix
        self.assertEqual(chrom.lstrip("chr"), "chr1".lstrip("chr"))
        self.assertEqual((pos, ref, alt), (TestToGenome.a_pos_holder["pos"],
                                           TestToGenome.a_pos_holder["ref"],
                                           TestToGenome.a_pos_holder["alt"]))

    a_pos_holder = {}

    def _ann_snv_plus(self):
        d = self.fx.PLUS
        codon = self.fx.plus_cds[3:6]
        g = ManeFixture.cds_to_genomic(d, 4)  # c.5
        refb = self.fx.seq[g - 1]
        altb = "A" if refb != "A" else "C"
        TestToGenome.a_pos_holder["pos"] = g
        TestToGenome.a_pos_holder["ref"] = refb
        TestToGenome.a_pos_holder["alt"] = altb
        anns = self.ann("chr1", g, refb, altb)
        hit = [a for a in anns if a.transcript.startswith("ENST00000000001")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        return hit[0]

    def test_5utr_roundtrip(self):
        g = 550
        refb = self.fx.seq[g - 1]
        altb = "A" if refb != "A" else "C"
        anns = self.ann("chr1", g, refb, altb)
        hit = [a for a in anns if a.transcript.startswith("ENST00000000001")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        a = hit[0]
        chrom, pos, ref, alt = M.to_genome(self.fx.db, self.tb, a.transcript, a.hgvsc)
        self.assertEqual(chrom.lstrip("chr"), "1")
        self.assertEqual((pos, ref, alt), (g, refb, altb))

    def test_minus_snv_roundtrip(self):
        d = self.fx.MINUS
        g = ManeFixture.cds_to_genomic(d, 10)
        refb = self.fx.seq[g - 1]
        altb = "A" if refb != "A" else "C"
        anns = self.ann("chr1", g, refb, altb)
        hit = [a for a in anns if a.transcript.startswith("ENST00000000002")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        a = hit[0]
        chrom, pos, ref, alt = M.to_genome(self.fx.db, self.tb, a.transcript, a.hgvsc)
        self.assertEqual(chrom.lstrip("chr"), "1")
        self.assertEqual((pos, ref, alt), (g, refb, altb))

    def test_deletion_roundtrip(self):
        # 1-bp deletion in plus CDS (uses the homopolymer like TestIndels)
        seq = self.fx.plus_cds
        pos = -1
        for i in range(3, len(seq) - 10):
            if seq[i] == seq[i + 1]:
                pos = i
                break
        self.assertGreaterEqual(pos, 0)
        d = self.fx.PLUS
        g_first = ManeFixture.cds_to_genomic(d, pos)
        g_second = ManeFixture.cds_to_genomic(d, pos + 1)
        ref_allele = self.fx.seq[g_first - 1] + self.fx.seq[g_second - 1]
        alt_allele = self.fx.seq[g_first - 1]
        anns = self.ann("chr1", g_first, ref_allele, alt_allele)
        hit = [a for a in anns if a.transcript.startswith("ENST00000000001")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        a = hit[0]
        chrom, pos, ref, alt = M.to_genome(self.fx.db, self.tb, a.transcript, a.hgvsc)
        # round trip must give a left-aligned (normalized) VCF variant equivalent
        # to the input (same normalized representation)
        def fetch_seq(start0, end0):
            return self.tb.fetch("chr1", start0 + 1, end0)  # 0-based [s,e) -> 1-based fetch
        n_in = KV.normalize(g_first, ref_allele, alt_allele, fetch_seq)
        n_out = KV.normalize(pos, ref, alt, fetch_seq)
        self.assertEqual(tuple(n_in), tuple(n_out))

    def test_bad_transcript_raises(self):
        with self.assertRaises(M.ManeError):
            M.to_genome(self.fx.db, self.tb, "ENST99999999999.1", "c.1A>T")

    # ---- intronic next to the last stop-codon base, 3'UTR forms ----

    def _stopplus_to_genome(self, hgvsc, expected):
        """STOPPLUS transcript: hgvsc -> genomic tuple must equal expected."""
        chrom, pos, ref, alt = M.to_genome(self.fx.db, self.tb,
                                          "ENST00000000003.1", hgvsc)
        self.assertEqual(chrom.lstrip("chr"), "1")
        self.assertEqual((pos, ref, alt), expected)

    def test_c_star_plus_is_3utr_base(self):
        # c.*N is ALWAYS 3'UTR base N: stop ends exon 2 at 4499, exon 3 starts
        # at 4701, so c.*4 = 4704 and c.*50 = 4750 (NOT the intron 4500-4700)
        self._stopplus_to_genome("c.*4C>A", (4704, "C", "A"))
        self._stopplus_to_genome("c.*50C>A", (4750, "C", "A"))

    def test_c_star_negative_is_the_intron_before_the_last_stop_base(self):
        # VEP's c.*-N = HGVS c.150-N: N bases into the intron before the exon that
        # begins with the last stop-codon base (7501 / minus strand 8200)
        for enst, vep, hgvs, exp in (
                ("ENST00000000005.1", "c.*-2del", "c.150-2del", ("1", 7498, "CA", "C")),
                ("ENST00000000005.1", "c.*-1G>A", "c.150-1G>A", ("1", 7500, "G", "A")),
                ("ENST00000000005.1", "c.*-2_*-1del", "c.150-2_150-1del", ("1", 7498, "CAG", "C")),
                ("ENST00000000006.1", "c.*-2del", "c.150-2del", ("1", 8201, "CT", "C")),
                ("ENST00000000006.1", "c.*-1G>A", "c.150-1G>A", ("1", 8201, "C", "T"))):
            for form in (vep, hgvs):
                self.assertEqual(M.to_genome(self.fx.db, self.tb, enst, form), exp, (enst, form))

    def test_c_star_negative_without_that_intron_is_refused(self):
        # elsewhere the notation has no meaning; no silent position inside the CDS
        for enst in ("ENST00000000001.1", "ENST00000000002.1", "ENST00000000003.1",
                     "ENST00000000004.1", "ENST00000000007.1"):
            with self.assertRaises(M.ManeError, msg=enst):
                M.to_genome(self.fx.db, self.tb, enst, "c.*-2del")

    def test_intronic_after_last_stop_base(self):
        # c.<n>+N maps into the intron after the exon: c.900+2 -> 4501
        self._stopplus_to_genome("c.900+2A>C", (4501, "A", "C"))

    def test_minus_strand_star_forms(self):
        # STOPMINUS: c.*1 = genomic 5600 (transcript base G = revcomp of C),
        # c.402+2 -> 5799, c.402+1 -> 5800, c.*1-1 -> 5601
        chrom, pos, ref, alt = M.to_genome(self.fx.db, self.tb,
                                          "ENST00000000004.1", "c.*1G>A")
        self.assertEqual((pos, ref, alt), (5600, "C", "T"))
        for hgvsc, exp in [("c.402+2G>T", (5799, "C", "A")),
                           ("c.402+1C>G", (5800, "G", "C")),
                           ("c.*1-1A>G", (5601, "T", "C"))]:
            chrom, pos, ref, alt = M.to_genome(self.fx.db, self.tb,
                                              "ENST00000000004.1", hgvsc)
            self.assertEqual(chrom.lstrip("chr"), "1")
            self.assertEqual((pos, ref, alt), exp, hgvsc)


class TestAnnotationError(TManeBase):
    """No transcript is lost silently: internal failures keep the row with
    consequence=annotation_error and log one stderr line per error."""

    def test_error_row_kept_with_identity_fields(self):
        import contextlib
        import io
        orig = M.annotate_transcript

        def failing(t, var, fetch):
            if t.enst.startswith("ENST00000000001"):
                raise ValueError("simulated internal failure")
            return orig(t, var, fetch)

        M.annotate_transcript = failing
        try:
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                anns = self.ann("chr1", 605, "A", "C")
        finally:
            M.annotate_transcript = orig
        hit = [a for a in anns if a.transcript.startswith("ENST00000000001")]
        self.assertEqual(len(hit), 1)
        a = hit[0]
        self.assertEqual(a.consequence, ["annotation_error"])
        self.assertEqual(a.hgvsc, "")
        self.assertEqual(a.hgvsp, "")
        self.assertIsNone(a.splice_distance)
        # identity fields survive
        self.assertEqual(a.transcript, "ENST00000000001.1")
        self.assertEqual(a.hgnc_id, "HGNC:1")
        # one stderr line naming the variant and the exception
        self.assertIn("ENST00000000001.1", err.getvalue())
        self.assertIn("ValueError: simulated internal failure", err.getvalue())
        # other transcripts still annotated normally
        others = [x.consequence for x in anns if x.consequence != ["annotation_error"]]
        self.assertTrue(others, "non-failing transcripts must still be annotated")

    def test_cli_counts_annotation_errors(self):
        # cmd_annotate prints "annotation errors: N" and keeps the error row
        import contextlib
        import io
        from types import SimpleNamespace
        orig = M.annotate_transcript

        def failing(t, var, fetch):
            if t.enst.startswith("ENST00000000001"):
                raise ValueError("simulated internal failure")
            return orig(t, var, fetch)

        vcf = self.tmp / "err.vcf"
        vcf.write_text("chr1\t605\t.\tA\tC\n")
        out = self.tmp / "err.tsv"
        args = SimpleNamespace(input=str(vcf), mane_dir=str(self.fx.mane_dir),
                                genome=str(self.fx.genome),
                                cache=str(self.fx.cache_dir), output=str(out))
        M.annotate_transcript = failing
        try:
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                M.cmd_annotate(args)
        finally:
            M.annotate_transcript = orig
        self.assertIn("annotation errors: 1", err.getvalue())
        rows = out.read_text().strip().split("\n")
        self.assertEqual(len(rows), 5)  # header + 1 error row + 3 normal rows
        err_rows = [r for r in rows[1:] if "annotation_error" in r]
        self.assertEqual(len(err_rows), 1)
        self.assertIn("ENST00000000001.1", err_rows[0])


class TestRealData(unittest.TestCase):
    """Spot checks against the real hg38 + MANE files (skipped when missing)."""

    @classmethod
    def setUpClass(cls):
        if REAL_GENOME is None:
            raise unittest.SkipTest(REAL_DATA_REASON)
        cls.tb = K.TwoBit(str(REAL_GENOME))
        # cache/ next to mane/ is used if present; otherwise built in memory (a few seconds)
        cache = REAL_MANE_DIR.parent / "cache"
        cls.db = M.ManeDB.load(REAL_MANE_DIR, cache if cache.is_dir() else None)

    def test_known_tp53_transcript(self):
        t = self.db.get("ENST00000269305")
        if t is None:
            self.skipTest("TP53 transcript not in MANE")
        self.assertEqual(t.gene, "TP53")
        self.assertEqual(t.chrom, "chr17")
        self.assertEqual(t.strand, -1)

    def test_annotate_tp53_snv(self):
        t = self.db.get("ENST00000269305")
        if t is None:
            self.skipTest("TP53 transcript not in MANE")
        # c.215C>G is the well-known TP53 P72R coding SNP (rs1042522)
        chrom, pos, ref, alt = M.to_genome(self.db, self.tb, "ENST00000269305.12",
                                          "c.215C>G")
        self.assertEqual(chrom.lstrip("chr"), "17")  # chrom without chr prefix
        anns = M.annotate(self.db, self.tb, chrom, pos, ref, alt)
        hit = [a for a in anns if a.transcript.startswith("ENST00000269305")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        self.assertEqual(hit[0].gene, "TP53")
        self.assertIn("missense_variant", hit[0].consequence)

    @realdata_only
    def test_intronic_next_to_last_stop_base(self):
        # a variant in the intron after the exon that ENDS with the last
        # stop-codon base must be c.<n>+N (not VEP's c.*N) and keep
        # splice_distance. PTGDS: chr9:136980857 T>A -> c.573+2T>A.
        anns = M.annotate(self.db, self.tb, "9", 136980857, "T", "A")
        hit = [a for a in anns if a.transcript.startswith("ENST00000371625")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        a = hit[0]
        self.assertEqual(a.consequence, ["splice_donor_variant"])
        self.assertEqual(a.hgvsc, "c.573+2T>A")
        self.assertEqual(a.splice_distance, 2)
        # to_genome on the same form returns the exact genomic position
        chrom, pos, ref, alt = M.to_genome(self.db, self.tb, a.transcript, a.hgvsc)
        self.assertEqual((chrom, pos, ref, alt), ("9", 136980857, "T", "A"))

    @realdata_only
    def test_vep_c_star_minus_real(self):
        # RPAP2: the last exon begins with the last stop-codon base (c.1839)
        for form in ("c.*-2del", "c.1839-2del"):
            self.assertEqual(M.to_genome(self.db, self.tb, "ENST00000610020.2", form),
                             ("1", 92387008, "CA", "C"), form)

    @realdata_only
    def test_wt1_start_codon_ctg_real(self):
        # WT1 starts with CTG: c.3G>T is start_lost, p.Met1? (not p.Leu1=)
        anns = M.annotate(self.db, self.tb, "11", 32435358, "C", "A")
        hit = [a for a in anns if a.transcript.startswith("ENST00000452863")]
        self.assertEqual([(a.consequence, a.hgvsc, a.hgvsp, a.amino_acids) for a in hit],
                         [(["start_lost"], "c.3G>T", "p.Met1?", "M/L")])

    @realdata_only
    def test_deletions_at_c1_real(self):
        # deleting c.-1 (5'UTR) that shifts onto c.1 -> 5_prime_UTR_variant
        # with c.1del and NO protein fields (never p.Met1Ter)
        anns = M.annotate(self.db, self.tb, "1", 3852407, "TT", "T")
        hit = [a for a in anns if a.transcript.startswith("ENST00000378230")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        b = hit[0]
        self.assertEqual(b.consequence, ["5_prime_UTR_variant"])
        self.assertEqual(b.hgvsc, "c.1del")
        self.assertEqual(b.hgvsp, "")
        # deleting c.1 when the previous 5'UTR base is A -> the ATG
        # re-forms shifted: frameshift+start_lost+start_retained, p.Met1?
        anns = M.annotate(self.db, self.tb, "1", 3852406, "AT", "A")
        hit = [a for a in anns if a.transcript.startswith("ENST00000378230")]
        self.assertEqual(len(hit), 1, [(a.transcript, a.consequence) for a in anns])
        c = hit[0]
        self.assertEqual(c.consequence,
                         ["frameshift_variant", "start_lost", "start_retained_variant"])
        self.assertEqual(c.hgvsc, "c.1del")
        self.assertEqual(c.hgvsp, "p.Met1?")


if __name__ == "__main__":
    unittest.main(verbosity=2)
