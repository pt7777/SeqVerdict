#!/usr/bin/env python3
"""Tests for the core of SeqVerdict (against the fake llama-server, synthetic genomes).
Call: python test_core.py -v
Real genomes under genome/ are additionally checked when present."""
from __future__ import annotations

import gzip
import json
import math
import os
import random
import struct
import sys
import tempfile
import threading
import time
import unittest
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import seqverdict_core as K          # noqa: E402
import seqverdict_server as S        # noqa: E402
import fake_server as E        # noqa: E402

BASE_DIR = HERE.parent
GENOMES = BASE_DIR / "genome"
KRAS_REF_60 = ("TATTCGTCCACAAAATGATTCTGAATTAGCTGTATCGTCAAGGCACTCTTGCCTACGCCACCAGCTCCAACTACCACAAGTTTATATTCAGTCATTTTC"
               "AGCAGGCCTTATAATAAAAATA")


def write_2bit(fpath, seqs: dict, endian="<", version=0):
    """Small .2bit writer only for tests (N/n = N-block, lowercase = mask)."""
    names = list(seqs)
    olen = 8 if version else 4
    off = 16 + sum(1 + len(n) + olen for n in names)
    index, payload = b"", b""
    for n in names:
        s = seqs[n]

        def blocks(pred):
            st, gr, i = [], [], 0
            while i < len(s):
                if pred(s[i]):
                    j = i
                    while j < len(s) and pred(s[j]):
                        j += 1
                    st.append(i)
                    gr.append(j - i)
                    i = j
                else:
                    i += 1
            return st, gr
        nst, ngr = blocks(lambda c: c in "Nn")
        mst, mgr = blocks(lambda c: c.islower())
        code = {"T": 0, "C": 1, "A": 2, "G": 3, "N": 0}
        packed = bytearray()
        for i in range(0, len(s), 4):
            b = 0
            for j in range(4):
                b = (b << 2) | (code[s[i + j].upper()] if i + j < len(s) else 0)
            packed.append(b)
        e = endian
        rec = (struct.pack(e + "II", len(s), len(nst)) + struct.pack(e + f"{len(nst)}I", *nst)
               + struct.pack(e + f"{len(ngr)}I", *ngr) + struct.pack(e + "I", len(mst))
               + struct.pack(e + f"{len(mst)}I", *mst) + struct.pack(e + f"{len(mgr)}I", *mgr)
               + struct.pack(e + "I", 0) + bytes(packed))
        index += bytes([len(n)]) + n.encode() + struct.pack(e + ("Q" if version else "I"), off + len(payload))
        payload += rec
    Path(fpath).write_bytes(struct.pack(endian + "IIII", 0x1A412743, version, len(names), 0) + index + payload)


RNG = random.Random(7)


def random_source(n, rng=RNG):
    return "".join(rng.choice("ACGT") for _ in range(n))


CHR1 = random_source(100) + "N" * 50 + random_source(50) + random_source(200).lower() + random_source(2600)      # 3000 bp
CHR2 = random_source(1200)
CHRM = random_source(500)
GEN38 = {"chr1": CHR1, "chr2": CHR2, "chrM": CHRM}
R19 = random.Random(19)
GEN19 = {"chr1": random_source(3000, R19), "chr2": random_source(1200, R19), "chrM": random_source(501, R19)}


def b(seq, pos):         # base at 1-based position
    return seq[pos - 1].upper()


def other(base):
    return {"A": "C", "C": "G", "G": "T", "T": "A"}[base]


HEADER38 = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"x\">\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n")


def lines_38():
    z = [
        ("chr1", 1000, b(CHR1, 1000), other(b(CHR1, 1000))),                                    # SNV
        ("chr1", 1500, b(CHR1, 1500), f"{other(b(CHR1, 1500))},{other(other(b(CHR1, 1500)))}"),  # 2 Allele
        ("chr1", 2000, CHR1[1999:2004].upper(), b(CHR1, 2000)),                                   # Deletion 4 bp
        ("chr1", 2500, b(CHR1, 2500), b(CHR1, 2500) + "GATTACA"),                                 # Insertion
        ("chr1", 2600, b(CHR1, 2600), "."),
        ("chr1", 2700, b(CHR1, 2700), "<DEL>"),
        ("chr2", 30, b(CHR2, 30), other(b(CHR2, 30))),                                           # edge
        ("chrUn_x", 5, "A", "C"),
        ("chr1", 1200, other(b(CHR1, 1200)), b(CHR1, 1200)),                                     # wrong REF
        ("1", 1100, b(CHR1, 1100), other(b(CHR1, 1100))),                                        # without chr
        ("chr1", 170, b(CHR1, 170), other(b(CHR1, 170))),                                        # N in the window
        ("MT", 100, b(CHRM, 100), other(b(CHRM, 100))),
    ]
    return [f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t{'SVTYPE=DEL;END=2800' if a == '<DEL>' else 'DP=10'}\tGT\t0/1"
            for c, p, r, a in z]


def write_vcf(fpath, header, lines, gz=False):
    text = header + "".join(z + "\n" for z in lines)
    if gz:
        with gzip.open(fpath, "wt", encoding="utf-8") as f:
            f.write(text)
    else:
        Path(fpath).write_text(text, encoding="utf-8")
    return str(fpath)


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmp.name)
        cls.genome = cls.tmp / "genome"
        cls.genome.mkdir()
        write_2bit(cls.genome / "hg38.2bit", GEN38)
        write_2bit(cls.genome / "hg19.2bit", GEN19)
        cls.vcf = write_vcf(cls.tmp / "sample.vcf", HEADER38, lines_38())
        cls.srv, cls.url = E.start_server()

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()
        cls.srv.server_close()
        cls._tmp.cleanup()

    def run_mode(self, **m):
        req = urllib.request.Request(self.url + "/_mode", data=json.dumps(m).encode(),
                                     headers={"Content-Type": "application/json"})
        urllib.request.build_opener(urllib.request.ProxyHandler({})).open(req).read()

    def requests(self):
        op = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        return json.load(op.open(self.url + "/_requests"))

    def runner(self, name, vcf=None, **kw):
        kw.setdefault("window", 50)
        e = K.Settings(vcf=vcf or self.vcf, genome_folder=str(self.genome), output_folder=str(self.tmp / name),
                            device="CPU", **kw)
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


class TestTwoBit(unittest.TestCase):
    def test_against_source(self):
        rng = random.Random(1)
        seqs = {"a": random_source(37, rng) + "NNNN" + random_source(9, rng).lower() + "nn" + random_source(50, rng), "b": "N" * 7,
                "c": random_source(4, rng), "chrLang": random_source(1001, rng)}
        with tempfile.TemporaryDirectory() as t:
            for endian in "<>":
                for version in (0, 1):
                    p = Path(t) / f"g{endian == '<'}{version}.2bit"
                    write_2bit(p, seqs, endian, version)
                    with K.TwoBit(p) as zb:
                        self.assertEqual(set(zb.index), set(seqs))
                        for name, s in seqs.items():
                            expected = s.upper()
                            self.assertEqual(zb.length(name), len(s))
                            for _ in range(200):
                                x, y = rng.randint(-5, len(s) + 5), rng.randint(-5, len(s) + 5)
                                self.assertEqual(zb.fetch(name, x, y), expected[max(0, x):max(0, min(len(s), y))])

    def test_no_2bit(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t) / "x.2bit"
            p.write_bytes(b"no genome" * 10)
            with self.assertRaises(K.CoreError):
                K.TwoBit(p)


class TestVcf(Base):
    def test_split(self):
        f = ["chr1", "10", "rs1", "a", "c,<DEL>,*,.,A,G]chr2:5],acgR", "9", "PASS", "X"]
        al = K.split_parts(1, f)
        self.assertEqual([a.alt for a in al], ["C", "<DEL>", "*", ".", "A", "G]CHR2:5]", "ACGR"])
        self.assertEqual([a.scorable for a in al], [True] + [False] * 6)
        self.assertEqual(al[4].cause, "ALT equals REF")
        self.assertEqual(al[0].alt_orig, "c")
        self.assertIn("invalid", al[6].cause)
        self.assertFalse(K.split_parts(2, ["chr1", "x", ".", "A", "C"])[0].scorable)
        self.assertFalse(K.split_parts(3, ["chr1", "5"])[0].scorable)
        self.assertEqual(K.split_parts(4, ["chr1", "0", ".", "A", "C"])[0].cause[:3], "POS")

    def test_gz_and_spaces(self):
        lines = lines_38()
        p1 = write_vcf(self.tmp / "z.vcf.gz", HEADER38, lines, gz=True)
        self.assertEqual([x[1] for x in K.records(p1)], [z.split("\t") for z in lines])
        p2 = write_vcf(self.tmp / "empty.vcf", HEADER38.replace("\t", " "), [z.replace("\t", " ") for z in lines[:2]])
        d = list(K.records(p2))
        self.assertEqual(d[0][2], "spaces instead of tabs")
        self.assertEqual(K.read_header(p2).columns_list[:2], ["CHROM", "POS"])
        # 0.5.8 (review B2): a short line separated by tabs is short, not separated by spaces
        p3 = write_vcf(self.tmp / "short_tab.vcf", HEADER38, ["chr1\t1000\t.\tA\tC"])
        self.assertEqual(list(K.records(p3)), [(1, ["chr1", "1000", ".", "A", "C"], "")])

    def test_header_missing(self):
        p = self.tmp / "broken.vcf"
        p.write_text("chr1\t5\t.\tA\tC\n")
        with self.assertRaises(K.CoreError):
            K.read_header(p)


class TestGenomeDetection(unittest.TestCase):
    def t(self, *meta):
        return K.detect_genome(list(meta))[0]

    def test_cases(self):
        self.assertEqual(self.t("##reference=file:///ref/GRCh38.fa"), "hg38")
        self.assertEqual(self.t("##reference=file:///ref/hs37d5.fa"), "hg19")
        self.assertEqual(self.t("##reference=/r/Homo_sapiens_assembly38.fasta"), "hg38")
        self.assertEqual(self.t("##contig=<ID=1,length=249250621>", "##contig=<ID=2,length=243199373>"), "hg19")
        self.assertEqual(self.t("##contig=<ID=chr1,length=248956422,assembly=hg38>"), "hg38")
        self.assertEqual(self.t("##contig=<ID=chrM,length=16569>"), None)          # same length, no hint
        self.assertIsNone(self.t("##contig=<ID=chr1,length=248956422>", "##contig=<ID=chr2,length=243199373>"))
        self.assertIsNone(self.t("##reference=hg19", "##contig=<ID=chr1,length=248956422>"))
        self.assertIsNone(self.t("##source=caller"))
        g, cause = K.detect_genome(["##reference=chm13v2.0.fa"])
        self.assertIsNone(g)
        self.assertIn("not supported", cause)


class TestWindowAndAnswer(Base):
    def test_window(self):
        with K.TwoBit(self.genome / "hg38.2bit") as zb:
            all_items = [a for no, f, h in K.records(self.vcf) for a in K.split_parts(no, f, h)]
            for a in all_items:
                K.prepare(a, zb, "hg38")
            snv, dele, ins, margin, foreign, wrong, without_chr, with_n, mt = (all_items[0], all_items[3], all_items[4], all_items[7], all_items[8],
                                                                         all_items[9], all_items[10], all_items[11], all_items[12])
            li, re_, h = K.flanks(zb, snv, 50)
            self.assertEqual(li + snv.ref + re_, CHR1[949:1050].upper())
            self.assertEqual(len(li), 50)
            li, re_, h = K.flanks(zb, dele, 50)
            self.assertEqual(li + dele.ref + re_, CHR1[1949:2054].upper())
            self.assertEqual(li + dele.alt + re_, (CHR1[1949:2000] + CHR1[2004:2054]).upper())
            li, re_, h = K.flanks(zb, ins, 50)
            self.assertEqual(li + ins.alt + re_, (CHR1[2449:2500] + "GATTACA" + CHR1[2500:2550]).upper())
            li, re_, h = K.flanks(zb, margin, 50)
            self.assertEqual(len(li), 29)
            self.assertIn("cut at chromosome end", h[0])
            self.assertFalse(foreign.scorable)
            self.assertIn("not in genome", foreign.cause)
            self.assertTrue(wrong.ref_check.startswith(K.REF_DIFFERENT))
            self.assertTrue(wrong.scorable)
            self.assertEqual((without_chr.gname, without_chr.ref_check), ("chr1", "ok"))
            self.assertIn("N in window", K.flanks(zb, with_n, 50)[2][0])
            self.assertEqual((mt.gname, mt.ref_check), ("chrM", "ok"))
            self.assertEqual(K.too_long(ins, 3), "allele longer than the window (7 bp)")
            self.assertIsNone(K.too_long(ins, 4))

    def test_read_verdict(self):
        f = K.read_verdict
        self.assertEqual(f("Pathogenic\nbecause"), ("pathogenic", ""))
        self.assertEqual(f("**Benign**")[0], "benign")
        self.assertEqual(f("\n\nbenign.")[0], "benign")
        self.assertEqual(f("Likely pathogenic")[0], "pathogenic")
        self.assertEqual(f("This variant is likely benign because")[0], "benign")
        self.assertEqual(f("This variant is not pathogenic")[0], K.UNCLEAR)
        self.assertEqual(f("Uncertain significance")[0], K.UNCLEAR)
        self.assertEqual(f("benign or pathogenic")[0], K.UNCLEAR)
        self.assertEqual(f("")[0], K.UNCLEAR)
        self.assertEqual(f("Pathogenic. Unlike benign polymorphisms")[0], "pathogenic")

    def test_p_pathogen(self):
        def tok(t, top):
            return {"token": t, "logprob": -0.1, "top_logprobs": [{"token": x, "logprob": lp} for x, lp in top]}
        p, h, _ = K.p_pathogenic([tok("Path", [("Path", math.log(0.6)), ("Ben", math.log(0.2)), ("The", -1)])])
        self.assertAlmostEqual(p, 0.75)
        p, h, _ = K.p_pathogenic([tok("**", [("**", -0.1), ("Ben", math.log(0.3))]),
                                tok("Ben", [("Ben", math.log(0.9)), ("Path", math.log(0.1)), (" ", -0.5)])])
        self.assertAlmostEqual(p, 0.1)
        p, h, _ = K.p_pathogenic([tok("Likely", [("Likely", -0.1)]),
                                tok(" path", [(" path", math.log(0.5)), (" ben", math.log(0.5))])])
        self.assertAlmostEqual(p, 0.5)
        p, h, _ = K.p_pathogenic([tok("Uncertain", [("Uncertain", -0.1), ("The", -2)])])
        self.assertIsNone(p)
        self.assertIn("not among", h)
        self.assertIsNone(K.p_pathogenic([])[0])


class TestRun(Base):
    def test_short_data_lines(self):
        """0.5.8 (review B1): data lines with fewer columns than the header (e.g. a cut-off last line) must not
        stop the Excel file; missing cells stay empty."""
        short = ["chr7",                                                     # 1 field
                "chr7\t100",                                               # 2 fields
                f"chr1\t1000\t.\t{b(CHR1, 1000)}\t{other(b(CHR1, 1000))}"]   # 5 fields: a variant
        vcf = write_vcf(self.tmp / "short.vcf", HEADER38, lines_38() + short)
        self.run_mode()
        res = self.runner("short", vcf=vcf).run_all()
        _, _, z = self.excel(res["excel"])
        self.assertEqual(len(z), 16)
        self.assertEqual((z[-3]["Note"], z[-3]["Verdict"], z[-3]["POS"]), ("line has only 1 fields", K.NOT_SCORABLE,
                                                                          None))
        self.assertEqual(z[-2]["Note"], "line has only 2 fields")
        self.assertIn(z[-1]["Verdict"], ("benign", "pathogenic"))
        self.assertIsNone(z[-1]["QUAL"])

    def test_excel_sheet_change(self):
        """0.5.8 (review, test gap): a new sheet after EXCEL_MAX_ROWS rows, each with the header row
        (mechanism with a lowered limit instead of a million rows)."""
        from unittest import mock
        from openpyxl import load_workbook
        self.run_mode()
        with mock.patch.object(K, "EXCEL_MAX_ROWS", 5):
            res = self.runner("sheets").run_all()
        wb = load_workbook(res["excel"])
        sheets = [n for n in wb.sheetnames if n.startswith("Variants")]
        self.assertEqual(sheets, ["Variants", "Variants (2)", "Variants (3)", "Variants (4)"])
        self.assertEqual([wb[n].max_row for n in sheets], [5, 5, 5, 2])
        self.assertTrue(all(wb[n]["A1"].value == "CHROM" for n in sheets))

    def test_end_to_end(self):
        self.run_mode()
        runner = self.runner("e2e")
        res = runner.run_all()
        wb, header, z = self.excel(res["excel"])
        self.assertEqual(list(header[:10]), ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                                           "TUMOR"])
        self.assertEqual(list(header[10:]), K.NEW_COLUMNS)
        self.assertEqual(len(z), 13)                              # 12 lines, one of them with 2 alleles
        self.assertEqual([r["POS"] for r in z][:3], [1000, 1500, 1500])
        self.assertEqual([r["ALT_Allele"] for r in z][1:3], lines_38()[1].split("\t")[4].split(","))
        verdicts = [r["Verdict"] for r in z]
        self.assertEqual(verdicts[5:7], [K.NOT_SCORABLE] * 2)  # ALT . and <DEL>
        self.assertEqual(verdicts[8], K.NOT_SCORABLE)          # chrUn
        self.assertEqual(verdicts.count(K.NOT_SCORABLE), 3)
        self.assertTrue(all(u in ("benign", "pathogenic") for i, u in enumerate(verdicts) if i not in (5, 6, 8)))
        self.assertEqual(z[3]["Verdict"], "pathogenic")   # indel in the fake server
        r0 = z[0]
        ref_f = CHR1[949:1050].upper()
        alt_f = ref_f[:50] + r0["ALT"] + ref_f[51:]
        self.assertAlmostEqual(r0["P_pathogenic"], E.verdict_for(ref_f, alt_f)[1], places=4)
        self.assertEqual((r0["Genome"], r0["Window_bp"], r0["Strand"], r0["Device"], r0["Quantization"],
                          r0["llama_cpp_Build"], r0["REF_Check"]), ("hg38", 50, "+", "CPU", "Q8_0", "b0-fake", "ok"))
        self.assertIsNone(r0["Reasoning"])
        self.assertIn("mismatch", z[9]["REF_Check"])
        self.assertIn("REF does not match", z[9]["Note"])
        self.assertEqual(z[10]["REF_Check"], "ok")
        a = self.requests()
        self.assertEqual(len(a), 10)
        q = a[0]
        self.assertEqual((q["temperature"], q["logprobs"], q["top_logprobs"], q["stop"], q["max_tokens"],
                          q["chat_template_kwargs"]), (0, True, 20, ["\n"], 8, {"enable_thinking": False}))
        self.assertEqual(q["messages"][0]["content"], K.PROMPTS["standard"].format(ref=ref_f, alt=alt_f))
        self.assertEqual(set(wb.sheetnames), {"Variants", "Run", "VCF header"})
        self.assertEqual(wb["VCF header"]["A2"].value, "##reference=GRCh38")
        # second run: everything from the progress file, no request
        self.run_mode()
        res2 = self.runner("e2e").run_all()
        self.assertEqual((res2["rescored"], len(self.requests())), (0, 0))

    def test_reasoning_and_answer_forms(self):
        self.run_mode(answer="markdown")
        res = self.runner("reas", reasoning=True).run_all()
        _, _, z = self.excel(res["excel"])
        self.assertTrue(z[0]["Reasoning"].startswith("Mock reasoning"))
        self.assertIsNotNone(z[0]["P_pathogenic"])
        q = self.requests()[0]
        self.assertNotIn("stop", q)
        self.assertEqual(q["max_tokens"], 400)
        for kind, verdict_ok, p_da in (("likely", True, True), ("newline_first", True, True), ("unclear", False, True)):
            self.run_mode(answer=kind)
            _, _, z = self.excel(self.runner("form-" + kind).run_all()["excel"])
            self.assertEqual(z[0]["Verdict"] in ("benign", "pathogenic"), verdict_ok, kind)
            self.assertEqual(z[0]["P_pathogenic"] is not None, p_da, kind)
        self.assertEqual(z[0]["Reasoning"], "Uncertain")      # raw text when unclear
        self.run_mode(logprobs="none")
        _, _, z = self.excel(self.runner("no-lp").run_all()["excel"])
        self.assertIsNone(z[0]["P_pathogenic"])
        self.assertIn("no token", z[0]["Note"])

    def test_continue_and_new_settings(self):
        self.run_mode()
        runner = self.runner("resume")
        counter = []

        def fs(d):
            counter.append(d)
            if len(counter) == 3:
                runner.cancel_event.set()
        runner.progress_cb = fs
        with self.assertRaises(K.Cancelled):
            runner.run_all()
        self.assertFalse(runner.file_path(".xlsx").exists())
        self.run_mode()
        res = self.runner("resume").run_all()
        self.assertEqual((res["rescored"], len(self.requests())), (7, 7))
        _, _, z = self.excel(res["excel"])
        self.assertEqual(sum(r["Verdict"] in ("benign", "pathogenic") for r in z), 10)
        self.run_mode()
        res = self.runner("resume", window=40).run_all()             # different setting -> recomputed
        self.assertEqual(res["rescored"], 10)
        self.assertEqual(len(list((self.tmp / "resume").glob("*.old-*.jsonl"))), 1)

    def test_run_sheet_device_and_build(self):
        """0.4.1: Run sheet names device and build from the results, not from the setting of this run."""
        from openpyxl import load_workbook
        self.assertEqual([K.build_uniform(b) for b in ("b12774 (171527522)", "b12774-171527522", "", "x (y)")],
                         ["b12774-171527522", "b12774-171527522", "", "x (y)"])
        self.assertEqual(K.origin_text({}, "device"), "none (no variant assessed)")

        def run(fpath):
            return {z[0]: z[1] for z in load_workbook(fpath)["Run"].iter_rows(values_only=True)}

        self.run_mode()
        res = self.runner("run-sheet").run_all()
        r = run(res["excel"])
        self.assertEqual((r["Device"], r["llama.cpp build"]), ("CPU", "b0-fake"))
        # 0.5.0: name, general purpose, columns without model names
        self.assertEqual((r["Program"], r["Purpose"]), (f"SeqVerdict {K.VERSION}", "Research tool for DNA variants "
                         "(germline or somatic). No diagnostics, not a medical device."))
        self.assertIn("P_pathogenic", r)
        header = next(load_workbook(res["excel"])["Variants"].iter_rows(values_only=True))
        # 0.5.6: new column order; without model names as since 0.5.0
        i = header.index("ALT_Allele")
        self.assertEqual(header[i:i + 4], ("ALT_Allele", "Class", "Decided_by", "Verdict"))
        self.assertFalse([k for k in header if "Carbon" in str(k)])
        # only rewrite like in the GUI: no server, build from --version, run setting "GPU X"
        info = K.Client(self.url).info()
        info["props"]["build_info"] = "b9 (abc123)"

        class Saved:
            def info(self):
                return info

            def chat(self, body):
                raise AssertionError("no request during rewrite")
        self.run_mode()
        runner = self.runner("run-sheet")
        runner.e.device, runner.client = "GPU X", Saved()
        res = runner.run_all()
        self.assertEqual((res["rescored"], runner.details["build"]), (0, "b9-abc123"))
        r = run(res["excel"])
        self.assertEqual((r["Device"], r["llama.cpp build"]),
                         ("CPU (from the saved progress)", "b0-fake (from the saved progress)"))
        _, _, z = self.excel(res["excel"])
        self.assertEqual({x["Device"] for x in z if x["Verdict"] != K.NOT_SCORABLE}, {"CPU"})
        # resume on a different device: both devices with count and origin
        self.run_mode()
        runner = self.runner("run-mix")
        runner.e.device = "GPU X"
        counter = []

        def fs(d):
            counter.append(d)
            if len(counter) == 3:
                runner.cancel_event.set()
        runner.progress_cb = fs
        with self.assertRaises(K.Cancelled):
            runner.run_all()
        self.run_mode()
        res = self.runner("run-mix").run_all()
        self.assertEqual(res["rescored"], 7)
        r = run(res["excel"])
        self.assertEqual((r["Device"], r["llama.cpp build"]),
                         ("GPU X: 3 variants (from the saved progress); CPU: 7 variants (this run)", "b0-fake"))

    def test_server_error(self):
        self.run_mode(status=500, count_n=2)
        res = self.runner("f500").run_all()                            # 2 errors, third attempt works
        self.assertEqual(res["rescored"], 10)
        self.run_mode(status=400, count_n=1)
        _, _, z = self.excel(self.runner("f400").run_all()["excel"])
        self.assertEqual(z[0]["Verdict"], K.NOT_SCORABLE)
        self.assertIn("server refused", z[0]["Note"])
        self.run_mode(status=503, count_n=99)
        runner = self.runner("f503")
        with self.assertRaises(K.ServerError):
            runner.run_all()
        self.assertTrue(runner.file_path(".jsonl").exists())
        self.assertFalse(runner.file_path(".xlsx").exists())

    def test_controls(self):
        self.run_mode()
        self.runner("k-normal").run_all()
        normal = self.requests()
        self.run_mode()
        res = self.runner("k-swap", control="swap").run_all()
        self.assertTrue(res["excel"].endswith("sample.carbon-x.control-swap.xlsx"))
        swap = self.requests()
        for n, t in zip(normal, swap):
            rn, switched_on = E.re.search(r"Reference: (\w*)\nVariant: (\w*)", n["messages"][0]["content"]).groups()
            rt, at = E.re.search(r"Reference: (\w*)\nVariant: (\w*)", t["messages"][0]["content"]).groups()
            self.assertEqual((rt, at), (switched_on, rn))
        _, header, z = self.excel(res["excel"])
        self.assertEqual(header[11], "Control")
        self.assertTrue(z[0]["Control"].startswith("swap"))
        runs = []
        for name, seed in (("k-m1", 1), ("k-m1b", 1), ("k-m2", 2)):
            self.run_mode()
            self.runner(name, control="shuffle", seed=seed).run_all()
            runs.append(self.requests())
        r1, a1 = E.re.search(r"Reference: (\w*)\nVariant: (\w*)", runs[0][0]["messages"][0]["content"]).groups()
        rn, switched_on = E.re.search(r"Reference: (\w*)\nVariant: (\w*)", normal[0]["messages"][0]["content"]).groups()
        self.assertEqual((r1[:50], r1[51:]), (a1[:50], a1[51:]))       # same flanks in Ref and Alt
        self.assertEqual((r1[50], a1[50]), (rn[50], switched_on[50]))             # variant at the same position
        self.assertNotEqual(r1, rn)
        self.assertEqual(sorted(r1[:50]), sorted(rn[:50]))
        self.assertEqual(runs[0], runs[1])                           # fixed seed
        self.assertNotEqual(runs[0], runs[2])
        self.run_mode()
        res = self.runner("k-window", control="window", window_list=(3, 10, 50)).run_all()
        _, _, z = self.excel(res["excel"])
        self.assertEqual(len(z), 3 + 3 * 10)                             # 3 not scorable + 10 alleles × 3
        ins = [r for r in z if r["ALT_Allele"].endswith("GATTACA")]
        self.assertEqual([r["Control"] for r in ins], ["window ±3", "window ±10", "window ±50"])
        self.assertEqual(ins[0]["Verdict"], K.NOT_SCORABLE)  # insertion longer than 7 bp
        self.assertEqual(len(self.requests()), 29)

    def test_excel_special_cases(self):
        z = lines_38()[:2]
        f = z[0].split("\t")
        f[7] = "=HYPERLINK(\"http://x\")"
        f[2] = "id\x07with\x01control"
        f[5] = "inf"
        f2 = z[1].split("\t")
        f2[7] = "LANG=" + "A" * 40000
        vcf = write_vcf(self.tmp / "special.vcf", HEADER38, ["\t".join(f), "\t".join(f2) + "\textra"])
        self.run_mode()
        wb, header, r = self.excel(self.runner("special", vcf=vcf).run_all()["excel"])
        self.assertEqual(r[0]["INFO"], f[7])
        self.assertEqual(wb["Variants"]["H2"].data_type, "s")
        self.assertEqual(r[0]["QUAL"], "inf")
        self.assertIn("control characters in ID", r[0]["Note"])
        self.assertEqual(len(r[1]["INFO"]), K.EXCEL_MAX_CHARS)
        self.assertIn("INFO truncated", r[1]["Note"])
        self.assertEqual(header[10], "Field_11")
        self.assertEqual(r[1]["Field_11"], "extra")

    def test_genome_unclear_and_ref_error(self):
        without = write_vcf(self.tmp / "without.vcf", HEADER38.replace("##reference=GRCh38\n", ""), lines_38())
        with self.assertRaises(K.GenomeUnclear) as cm:
            self.runner("unclear", vcf=without).precheck_result()
        ok, n = cm.exception.suggestion["hg38"]
        self.assertGreaterEqual(ok / n, 0.9)
        self.assertLess(cm.exception.suggestion["hg19"][0] / cm.exception.suggestion["hg19"][1], 0.6)
        wrong = write_vcf(self.tmp / "wrong.vcf", HEADER38.replace("GRCh38", "GRCh37"), lines_38())
        with self.assertRaises(K.CoreError) as cm:
            self.runner("ref", vcf=wrong).precheck_result()
        self.assertIn("Wrong genome version", str(cm.exception))
        self.assertIn("hg38:", str(cm.exception))
        self.assertIsInstance(cm.exception, K.RefError)
        self.assertEqual((cm.exception.assembly, cm.exception.other), ("hg19", "hg38"))
        self.assertGreaterEqual(cm.exception.suggestion["hg38"][0] / cm.exception.suggestion["hg38"][1], 0.9)
        v = self.runner("ref2", vcf=wrong, anyway=True).precheck_result()
        self.assertEqual(v["assembly"], "hg19")
        self.assertTrue(v["warnings"])

    def test_progress_preview(self):
        """GUI interface (S2): read the progress file without a server, alleles too long already in the pre-check."""
        self.run_mode()
        long_text = ("chr1", 2400, b(CHR1, 2400), b(CHR1, 2400) + "ACGT" * 30)                     # 121 bp > 2*50+1
        vcf = write_vcf(self.tmp / "preview.vcf", HEADER38,
                           lines_38() + [f"{long_text[0]}\t{long_text[1]}\t.\t{long_text[2]}\t{long_text[3]}\t50\tPASS\tDP=1\tGT\t0/1"])
        runner = self.runner("preview", vcf=vcf)
        v = runner.precheck_result()
        self.assertEqual((v["allele"], v["scorable"], v["to_score"]), (14, 10, 10))
        self.assertEqual(v["not_scorable"].get("allele longer than the window (101 bp)"), 1)
        model_file = "C:\\SeqVerdict\\models\\carbon-x-q8_0.gguf"                       # name as with the fake server
        self.assertEqual(runner.progress(model_file), {"file_path": str(runner.file_path(".jsonl")), "present": False,
                                                      "fits": False, "done": 0, "open_": 10})
        seen = []
        runner.progress_cb = lambda d: (seen.append(d), len(seen) == 4 and runner.cancel_event.set())
        with self.assertRaises(K.Cancelled):
            runner.run_all()
        z = runner.progress(model_file)
        self.assertEqual((z["present"], z["fits"], z["done"], z["open_"]), (True, True, 4, 6))
        self.assertEqual((seen[-1]["done"], seen[-1]["total"]), (4, 10))
        self.assertFalse(runner.progress("carbon-x-q4_k_m.gguf")["fits"])
        runner.e.reasoning = True
        self.assertFalse(runner.progress(model_file)["fits"])
        runner.e.reasoning = False
        runner.cancel_event.clear()
        res = runner.run_all()
        self.assertEqual((res["rescored"], seen[-1]["done"]), (6, 10))
        self.assertEqual(runner.progress(model_file)["open_"], 0)
        _, _, z = self.excel(res["excel"])
        self.assertEqual(z[-1]["Verdict"], K.NOT_SCORABLE)
        self.assertIn("allele longer than the window", z[-1]["Note"])
        self.assertEqual(K.model_info("/x/Carbon-X-Q4_K_M.gguf"), ("Carbon-X-Q4_K_M.gguf", "Q4_K_M"))

    def test_cli(self):
        self.run_mode()
        rc = K.main([self.vcf, "--genome-folder", str(self.genome), "--check-only"])
        self.assertEqual(rc, 0)
        rc = K.main([self.vcf, "--genome-folder", str(self.genome), "--server", self.url, "--window", "50",
                     "--output-folder", str(self.tmp / "cli"), "--device", "CPU"])
        self.assertEqual(rc, 0)
        self.assertTrue((self.tmp / "cli" / "sample.carbon-x.xlsx").exists())


class TestServerStart(unittest.TestCase):
    def test_start_stop(self):
        with tempfile.TemporaryDirectory() as t:
            model_file = Path(t) / "carbon-x-q4_k_m.gguf"
            model_file.write_bytes(b"x")
            os.environ["FAKE_LOAD_TIME"] = "1"
            try:
                srv = S.LlamaServer([sys.executable, str(HERE / "fake_server.py")], model_file, log=Path(t) / "s.log")
                with srv:
                    info = K.server_info(K.Client(srv.url).info())
                    self.assertEqual((info["model_file"], info["quant"]), ("carbon-x-q4_k_m.gguf", "Q4_K_M"))
                    proc = srv.proc
                self.assertIsNotNone(proc.poll())
            finally:
                os.environ.pop("FAKE_LOAD_TIME", None)
            # Cancel button while the model loads: start() ends immediately, llama-server is terminated
            os.environ["FAKE_LOAD_TIME"] = "30"
            try:
                srv = S.LlamaServer([sys.executable, str(HERE / "fake_server.py")], model_file)
                halt = threading.Event()
                threading.Timer(1.0, halt.set).start()
                t0 = time.monotonic()
                with self.assertRaises(S.ServerStartError) as cm:
                    srv.start(cancel_event=halt)
                self.assertIn("cancelled", str(cm.exception))
                self.assertLess(time.monotonic() - t0, 10)
                self.assertIsNotNone(srv.proc.poll())
            finally:
                os.environ.pop("FAKE_LOAD_TIME", None)
            with self.assertRaises(S.ServerStartError):
                S.LlamaServer([sys.executable, "-c", "import sys; sys.exit(3)"], model_file).start(wait_s=10)
            with self.assertRaises(S.ServerStartError):
                S.LlamaServer([sys.executable], Path(t) / "missing.gguf").start()
            self.assertEqual(S.build_text([sys.executable, str(HERE / "fake_server.py")]), "b1 (abc1234)")


@unittest.skipUnless((GENOMES / "hg38.2bit").exists() and (GENOMES / "hg19.2bit").exists(), "real genomes missing")
class TestRealGenomes(unittest.TestCase):
    def test_length_table(self):
        for g in ("hg38", "hg19"):
            with K.TwoBit(GENOMES / f"{g}.2bit") as zb:
                for k, length in K.LENGTHS[g].items():
                    self.assertEqual(zb.length(K.genome_name(k, zb)), length, f"{g} {k}")

    def test_kras_window(self):
        with K.TwoBit(GENOMES / "hg38.2bit") as zb:
            self.assertEqual(zb.fetch("chr12", 25245350 - 61, 25245350 + 60), KRAS_REF_60)

    def test_testdata_ref(self):
        files_list = sorted((BASE_DIR / "out" / "testdata").glob("test*_hg*.vcf"))
        if not files_list:
            self.skipTest("no test data generated")
        for p in files_list:
            e = K.Settings(vcf=str(p), genome_folder=str(GENOMES))
            if "without_genome" in p.name:
                with self.assertRaises(K.GenomeUnclear):
                    K.Run(e).precheck_result()
                continue
            v = K.Run(e).precheck_result()
            self.assertEqual(v["ref"][K.REF_DIFFERENT], 0, p.name)
            self.assertEqual(v["assembly"], "hg19" if "hg19" in p.name else "hg38", p.name)


# A training line from Carbon-X (FineDNA sft_variant_effect_prediction, layout "instruction, answer format,
# position, sequence"), only the 8192 bp replaced by a short sequence and matching Position/Allele. 13 of 13
# lines of this layout in a sample of 300 were byte-for-byte equal to build_prompt("position", …).
TRAINING_P = ("Given a human single-nucleotide variant and its surrounding reference DNA sequence, classify the variant "
              "as either benign or pathogenic.\n\nProvide your final answer enclosed in XML tags exactly as:\n\n"
              "<answer>TYPE</answer>\n\nwhere TYPE is exactly one of:\n\n* benign\n* pathogenic\n\n"
              "The variant is at position 8 in the reference sequence, using 1-based indexing. At this position, the "
              "reference allele C is changed to the alternate allele T.\n\nReference DNA sequence:\n\nACGTACGCGGATCCA")


class TestFormsPM(Base):
    """Forms P (position) and M (marked) of measurement series A1."""

    def test_build_prompt(self):
        li, re_ = "ACGTACG", "GGATCCA"
        self.assertEqual(K.build_prompt("position", li, "C", "T", re_), TRAINING_P)
        m = K.build_prompt("marked", li, "C", "T", re_)
        self.assertTrue(m.endswith("Reference DNA sequence:\n\n<dna>CGTACG</dna>[C>T]<dna>GGATCC</dna>"),
                        m[-60:])                                              # shortened to 6 on the outside, marked as DNA
        self.assertTrue(K.build_prompt("marked", "ACG", "C", "T", "").endswith("sequence:\n\n[C>T]"))   # empty: without tags
        self.assertIn("marked in the reference sequence as [C>T]: the reference allele C is changed", m)
        self.assertTrue(m.startswith("Given a human single-nucleotide variant and"))
        self.assertEqual(K.build_prompt("standard", li, "C", "T", re_),
                         K.PROMPTS["standard"].format(ref=li + "C" + re_, alt=li + "T" + re_))
        p = K.build_prompt("position", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", "CT", "C", "GG")      # Deletion, 30 bp links
        self.assertTrue(p.startswith("Given a human variant and its surrounding"))
        self.assertIn("position 31 in the reference sequence", p)
        self.assertIn("reference allele CT is changed to the alternate allele C.", p)
        self.assertEqual(K.six_cases("A" * 13, "C" * 13), ("A" * 12, "C" * 12))
        self.assertEqual(K.six_cases("A" * 5, ""), ("", ""))
        # The fake server reads all forms back (M with the shortened flanks)
        for kind, expected in (("standard", (li + "C" + re_, li + "T" + re_)), ("position", (li + "C" + re_, li + "T" + re_)),
                              ("marked", ("CGTACGCGGATCC", "CGTACGTGGATCC"))):
            self.assertEqual(E.sequences(K.build_prompt(kind, li, "C", "T", re_)), expected, kind)
        self.assertEqual(E.sequences(K.build_prompt("position", "GGG", "CTT", "C", "AAA")), ("GGGCTTAAA", "GGGCAAA"))

    def test_run_position_and_marked(self):
        for kind, s, e in (("position", 949, 1050), ("marked", 951, 1048)):     # M: 50 -> 48 bases per side
            self.run_mode()
            res = self.runner("pm-" + kind, prompt=kind).run_all()
            self.assertTrue(res["excel"].endswith(f"sample.carbon-x.prompt-{kind}.xlsx"), res["excel"])
            wb, _, z = self.excel(res["excel"])
            verdicts = [r["Verdict"] for r in z]
            self.assertEqual(verdicts.count(K.NOT_SCORABLE), 3, kind)
            self.assertTrue(all(u in ("benign", "pathogenic") for i, u in enumerate(verdicts) if i not in (5, 6, 8)))
            ref_f = CHR1[s:e].upper()
            pos = 999 - s                              # SNV at POS 1000 (0-based 999) -> Index in ref_f
            alt_f = ref_f[:pos] + z[0]["ALT"] + ref_f[pos + 1:]
            self.assertAlmostEqual(z[0]["P_pathogenic"], E.verdict_for(ref_f, alt_f)[1], places=4, msg=kind)
            self.assertIsNone(z[0]["Reasoning"])
            a = self.requests()
            self.assertEqual(len(a), 10)
            q = a[0]
            self.assertEqual(q["messages"][1:], [{"role": "assistant", "content": "<answer>"}])
            self.assertEqual((q["stop"], q["max_tokens"]), (["\n"], 8))
            self.assertEqual(q["messages"][0]["content"],
                             K.build_prompt(kind, ref_f[:pos], z[0]["REF"], z[0]["ALT"], ref_f[pos + 1:]))
            ins = [x["messages"][0]["content"] for x in a if "GATTACA" in x["messages"][0]["content"]]
            self.assertTrue(ins and ins[0].startswith("Given a human variant and"), kind)
            run = {r[0]: r[1] for r in wb["Run"].iter_rows(values_only=True)}
            self.assertIn("[answer starts with <answer>]", run["Prompt"])

    def test_swap_and_without_reasoning(self):
        self.run_mode()
        self.runner("pm-swap", prompt="position", control="swap").run_all()
        q = self.requests()[0]["messages"][0]["content"]
        ref_f = CHR1[949:1050].upper()
        self.assertIn(f"reference allele {lines_38()[0].split(chr(9))[4]} is changed to the alternate allele "
                      f"{ref_f[50]}.", q)
        self.assertEqual(E.sequences(q)[1], ref_f)                  # swapped: the variant becomes the reference
        with self.assertRaises(K.CoreError):
            self.runner("pm-reason", prompt="position", reasoning=True)
        self.assertIsNone(K.ask_server("x", prompt_kind="standard")["messages"][1:] or None)


if __name__ == "__main__":
    unittest.main()
