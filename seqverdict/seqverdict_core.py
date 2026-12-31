#!/usr/bin/env python3
"""SeqVerdict, core (S1; S2: interfaces for the GUI; S3: request text,
name suffix, --gpu; 0.4.0: all visible texts in English; 0.5.0: name SeqVerdict, columns Verdict/
P_pathogenic/Reasoning without model names, file name always <VCF>.<model file without .gguf>; 0.5.4: default window
±2000 instead of ±500 (window measurement series); 0.5.6: cheap pre-stage via
a local ClinVar index (clinvar_stage.py): unambiguous variants get the class from ClinVar and
no model request, plus display columns ClinVar_*, Normalized_Variant, VAF, Depth; 0.5.7: sheet "Run" counts
as skipped only lines without a model verdict, verdicts from an earlier run are named;
0.5.8: findings of the cloud review: short data lines no longer stop the Excel file, no "spaces instead of
tabs" note for short tab-separated lines, Run sheet line "Excel rows"; 0.5.9: all names, texts and file keys
in English, ClinVar index schema 2; progress files of earlier versions are not continued; 0.5.10: optional MANE
columns and gene list (mane_stage.py)).

Unfiltered VCF in -> every variant as a sequence pair (plus strand, window from the genome) to the
DNA language model Carbon-X (llama-server, /v1/chat/completions) -> Excel out (all VCF lines + verdict).
Pure research tool for DNA variants (germline or somatic): no diagnostics, no medical product.

Examples:
  python seqverdict_core.py sample.vcf.gz --check-only
  python seqverdict_core.py sample.vcf.gz --server http://127.0.0.1:8080 --device CPU
  python seqverdict_core.py sample.vcf.gz --llama-server llama/cpu/llama-server --model-file models/carbon-x-q8_0.gguf
  python seqverdict_core.py sample.vcf.gz --llama-server llama/vulkan/llama-server --gpu --model-file …   (graphics card)
  python seqverdict_core.py sample.vcf.gz --server URL --control swap     (also: shuffle, window)
"""
from __future__ import annotations

import argparse
import bisect
import datetime as dt
import gzip
import hashlib
import json
import math
import os
import random
import re
import struct
import sys
import threading
import time
import urllib.error
import urllib.request
from array import array
from dataclasses import asdict, dataclass, field
from pathlib import Path

PROGRAM = "SeqVerdict"
VERSION = "0.5.10"
CLINVAR_LIST_MAX = 1000        # 0.5.7 (B3): ClinVar decisions for the GUI result list (progress file)
PURPOSE = "research tool for DNA variants (germline or somatic)"
WINDOW_DEFAULT = 2000         # bases per side (until 0.5.3: 500; ±2000 hit 75 percent instead of 69 in the window measurement series)
TOP_LOGPROBS = 20
EXCEL_MAX_CHARS = 32767
EXCEL_MAX_ROWS = 1_048_576    # including the header row

# Model-specific (Carbon-X): request texts and answer lengths here; the answer words benign/pathogenic in
# read_verdict(), _candidate_text() and p_pathogenic() are the terms of the ACMG/AMP classes, so not model-bound.
PROMPTS = {
    # Format specification (last line) from Claude, the rest as on the model card.
    "standard": ("Reference: {ref}\nVariant: {alt}\n\n"
                 "Is this variant likely to be benign or pathogenic?\n"
                 "Answer on the first line with exactly one word: benign or pathogenic. "
                 "Then explain your reasoning in at most 3 sentences."),
    # Free question as in the example of the model card (only for comparison).
    "free": ("Reference: {ref}\nVariant: {alt}\n\n"
             "Is this variant likely to be benign or pathogenic? Explain your reasoning."),
    # Form P (measurement series A1): wording of the training data of Carbon-X (HuggingFaceBio/FineDNA,
    # sft_variant_effect_prediction = task vepqa; there 8192 bp, SNV only; one of the arrangements there): only the
    # reference, plus position (1-based) and allele change. The fixed part comes first, llama-server then computes it
    # only once (cache_prompt). For non-SNV it says "variant" instead of "single-nucleotide variant".
    "position": ("Given a human {kind} and its surrounding reference DNA sequence, classify the variant as either "
                 "benign or pathogenic.\n\n"
                 "Provide your final answer enclosed in XML tags exactly as:\n\n<answer>TYPE</answer>\n\n"
                 "where TYPE is exactly one of:\n\n* benign\n* pathogenic\n\n"
                 "The variant is at position {pos} in the reference sequence, using 1-based indexing. "
                 "At this position, the reference allele {r} is changed to the alternate allele {a}.\n\n"
                 "Reference DNA sequence:\n\n{ref}"),
    # Form M: like P, but the variant stands marked in the sequence (left flank + [REF>ALT] + right flank), the
    # model does not have to count. Flanks trimmed outside to multiples of 6 (six_cases()). Not in the training data.
    "marked": ("Given a human {kind} and its surrounding reference DNA sequence, classify the variant as either "
                 "benign or pathogenic.\n\n"
                 "Provide your final answer enclosed in XML tags exactly as:\n\n<answer>TYPE</answer>\n\n"
                 "where TYPE is exactly one of:\n\n* benign\n* pathogenic\n\n"
                 "The variant is marked in the reference sequence as [{r}>{a}]: the reference allele {r} is "
                 "changed to the alternate allele {a}.\n\n"
                 "Reference DNA sequence:\n\n{left}[{r}>{a}]{right}"),
}
# Forms whose answer we start (llama-server continues a last assistant message): In training, after
# "<answer>" always benign or pathogenic; that way the verdict comes immediately, without the reasoning before it (CPU speed).
ANSWER_START = {"position": "<answer>", "marked": "<answer>"}
MAX_TOKENS = {"verdict": 8, "reasoning": 400, "free": 600}

VCF_COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
NEW_COLUMNS = ["ALT_Allele", "Class", "Decided_by", "Verdict", "P_pathogenic", "Reasoning", "ClinVar_Status",
                "ClinVar_Germline", "ClinVar_Stars", "ClinVar_ONC", "ClinVar_ONC_Stars", "ClinVar_SCI",
                "ClinVar_SCI_Stars", "ClinVar_ID", "ClinVar_Gene", "Normalized_Variant", "MANE_Status",
                "MANE_Gene", "MANE_Transcript", "MANE_RefSeq", "MANE_Consequence", "MANE_HGVS_c",
                "MANE_HGVS_p", "Gene_List", "VAF", "Depth",
                "REF_Check", "Note", "Genome", "Window_bp", "Strand", "Model", "Quantization", "Device",
                "llama_cpp_Build", "Seconds"]
# Note if an allele was decided by ClinVar alone (no model request)
SKIPPED_NOTE = "DNA model skipped (ClinVar clear)"
# Verdicts next to benign/pathogenic and values of the REF_Check column
NOT_SCORABLE, UNCLEAR = "not assessable", "unclear"
REF_OK, REF_DIFFERENT, REF_UNCHECKED = "ok", "mismatch", "not checkable"

# Chromosome lengths (UCSC chrom.sizes) for the detection via ##contig.
LENGTHS = {
    "hg38": {"1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259,
             "6": 170805979, "7": 159345973, "8": 145138636, "9": 138394717, "10": 133797422,
             "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718, "15": 101991189,
             "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
             "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415, "M": 16569},
    "hg19": {"1": 249250621, "2": 243199373, "3": 198022430, "4": 191154276, "5": 180915260,
             "6": 171115067, "7": 159138663, "8": 146364022, "9": 141213431, "10": 135534747,
             "11": 135006516, "12": 133851895, "13": 115169878, "14": 107349540, "15": 102531392,
             "16": 90354753, "17": 81195210, "18": 78077248, "19": 59128983, "20": 63025520,
             "21": 48129895, "22": 51304566, "X": 155270560, "Y": 59373566, "M": 16571},
}


class CoreError(Exception):
    """Error with an understandable message (cancel of the run)."""


class GenomeUnclear(CoreError):
    def __init__(self, message, suggestion=None):
        super().__init__(message)
        self.suggestion = suggestion      # z. B. {"hg38": (98, 100), "hg19": (31, 100)}


FORCE = " (to override: --force)"      # addition to the REF-error message for the command line (the GUI asks)


class RefError(CoreError):
    """Too many REF do not match the genome version: probably the wrong one (the GUI asks)."""
    def __init__(self, message, assembly, other, suggestion=None):
        super().__init__(message)
        self.assembly, self.other = assembly, other
        self.suggestion = suggestion      # REF check with the other genome, e.g. {"hg38": (12, 12)}


class ServerError(CoreError):
    """llama-server not reachable or 5xx: pause the run, progress file stays."""


class RequestError(Exception):
    """4xx for a single request: only this variant is not scorable."""


class Cancelled(Exception):
    pass


def program_folder() -> Path:
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parent.parent


# --------------------------------------------------------------------------------------------- .2bit
_TAB = [("".join("TCAG"[(b >> s) & 3] for s in (6, 4, 2, 0))).encode("ascii") for b in range(256)]


class TwoBit:
    """Reader for UCSC-.2bit (version 0/1, both byte orders). Returns uppercase letters, N-blocks as N.
    Mask blocks (lowercase) are skipped, because the model always gets uppercase."""

    def __init__(self, fpath):
        self.fpath = Path(fpath)
        self._f = open(self.fpath, "rb")
        self._lock = threading.Lock()
        self._header = {}
        try:
            header = self._f.read(16)
            if len(header) < 16:
                raise ValueError
            if struct.unpack("<I", header[:4])[0] == 0x1A412743:
                self._e = "<"
            elif struct.unpack(">I", header[:4])[0] == 0x1A412743:
                self._e = ">"
            else:
                raise ValueError
            version, count_n, _ = struct.unpack(self._e + "III", header[4:])
            if version not in (0, 1):
                raise ValueError
            ofmt, olen = (self._e + "Q", 8) if version else (self._e + "I", 4)
            self.index = {}
            for _ in range(count_n):
                n = self._f.read(1)[0]
                name = self._f.read(n).decode("ascii")
                self.index[name] = struct.unpack(ofmt, self._f.read(olen))[0]
        except (ValueError, IndexError, struct.error, UnicodeDecodeError):
            self._f.close()
            raise CoreError(f"{self.fpath.name}: not a valid .2bit file") from None
        self._swap = (self._e == "<") != (sys.byteorder == "little")

    def close(self):
        self._f.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    def _numbers(self, n):
        a = array("I")
        assert a.itemsize == 4
        a.frombytes(self._f.read(4 * n))
        if self._swap:
            a.byteswap()
        return a

    def _seq(self, name):
        k = self._header.get(name)
        if k is None:
            off = self.index[name]
            self._f.seek(off)
            length, nb = struct.unpack(self._e + "II", self._f.read(8))
            starts = list(self._numbers(nb))
            sizes = self._numbers(nb)
            mb = struct.unpack(self._e + "I", self._f.read(4))[0]
            dna = off + 8 + 8 * nb + 4 + 8 * mb + 4
            k = (length, starts, [s + g for s, g in zip(starts, sizes)], dna)
            self._header[name] = k
        return k

    def length(self, name) -> int:
        with self._lock:
            return self._seq(name)[0]

    def fetch(self, name, start, end_pos) -> str:
        """Bases [start, end), 0-based, trimmed at the chromosome borders."""
        with self._lock:
            length, starts, ends, dna = self._seq(name)
            start, end_pos = max(0, start), min(length, end_pos)
            if end_pos <= start:
                return ""
            b0, b1 = start // 4, (end_pos + 3) // 4
            self._f.seek(dna + b0)
            raw_b = self._f.read(b1 - b0)
        v = start - 4 * b0
        s = bytearray(b"".join(_TAB[b] for b in raw_b)[v:v + end_pos - start])
        i = max(0, bisect.bisect_right(starts, start) - 1)
        while i < len(starts) and starts[i] < end_pos:
            a, b = max(starts[i], start), min(ends[i], end_pos)
            if a < b:
                s[a - start:b - start] = b"N" * (b - a)
            i += 1
        return s.decode("ascii")


def genome_name(chrom: str, zb: TwoBit):
    """VCF chromosome -> name in the genome (1 <-> chr1, MT <-> chrM)."""
    if chrom in zb.index:
        return chrom
    k = chrom[3:] if chrom.lower().startswith("chr") else chrom
    candidates = ["chrM"] if k.upper() in ("M", "MT") else ["chr" + k, k, "chr" + k.upper()]
    for cand in candidates:
        if cand in zb.index:
            return cand
    return None


# ----------------------------------------------------------------------------------------------- VCF
def _open(fpath):
    with open(fpath, "rb") as f:
        magic = f.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(fpath, "rt", encoding="utf-8", errors="replace", newline="")
    return open(fpath, "rt", encoding="utf-8", errors="replace", newline="")


@dataclass
class VcfHeader:
    meta: list
    columns_list: list


def read_header(fpath) -> VcfHeader:
    meta = []
    try:
        with _open(fpath) as f:
            for line in f:
                z = line.rstrip("\r\n")
                if z.startswith("##"):
                    meta.append(z)
                elif z.startswith("#"):
                    sp = z[1:].split("\t")
                    if len(sp) < 8 and len(z[1:].split()) >= 8:
                        sp = z[1:].split()
                    return VcfHeader(meta, sp)
                elif z.strip():
                    break
    except (OSError, EOFError, gzip.BadGzipFile) as ex:
        raise CoreError(f"VCF not readable: {ex}") from None
    raise CoreError('not a VCF file: the header line "#CHROM …" is missing')


def records(fpath):
    """(nr, fields, note) per data line; nr counts the data lines from 1."""
    no = 0
    try:
        with _open(fpath) as f:
            for line in f:
                z = line.rstrip("\r\n")
                if not z.strip() or z.startswith("#"):
                    continue
                no += 1
                fields, note = z.split("\t"), ""
                words = z.split()
                # 0.5.8 (review B2): only when splitting on spaces gives more columns than tabs (not a short tab line)
                if len(fields) < 8 and len(words) >= 5 and len(words) > len(fields):
                    fields, note = words, "spaces instead of tabs"
                yield no, fields, note
    except (OSError, EOFError, gzip.BadGzipFile) as ex:
        raise CoreError(f"VCF not completely readable (after data line {no}): {ex}") from None


_BASES_OK = re.compile(r"^[ACGTN]+$")


@dataclass
class Allele:
    no: int
    index: int
    fields: list
    chrom: str
    pos: int | None
    ref: str
    alt: str
    alt_orig: str
    scorable: bool
    note: list = field(default_factory=list)
    ref_check: str = ""
    gname: str | None = None
    cause: str = ""

    def not_scorable(self, cause):
        self.scorable, self.cause = False, cause
        self.note.append(cause)

    def key_str(self, w):
        return f"{self.no}|{self.index}|{self.chrom}|{self.pos}|{self.ref}|{self.alt}|{w}"

    def short(self):
        return f"{self.chrom}:{self.pos} {self.ref[:12]}>{self.alt[:12]}"


def key_parts(k: str) -> tuple:
    """Progress-file key (Allele.key_str) -> ((nr, index, window), short text like Allele.short())."""
    no, index, remainder = k.split("|", 2)
    chrom, pos, ref, alt, w = remainder.rsplit("|", 4)
    return (int(no), int(index), int(w)), f"{chrom}:{pos} {ref[:12]}>{alt[:12]}"


def _reason_not_scorable(ref, alt):
    if alt in ("", "."):
        return 'no variant (ALT ".")'
    if alt == "*":
        return 'overlapping deletion (ALT "*")'
    if alt.startswith("<"):
        return f"symbolic allele {alt}"
    if "[" in alt or "]" in alt or alt.startswith(".") or alt.endswith("."):
        return "breakend notation (BND)"
    if not ref or not _BASES_OK.match(ref):
        return "REF contains invalid characters"
    if not _BASES_OK.match(alt):
        return "ALT contains invalid characters"
    if alt == ref:
        return "ALT equals REF"
    return None


def split_parts(no, fields, lines_note="") -> list:
    """One VCF line -> one allele per ALT (multiallelic lines are split)."""
    h = [lines_note] if lines_note else []
    chrom = fields[0] if fields else ""
    if len(fields) < 5:
        g = f"line has only {len(fields)} fields"
        return [Allele(no, 0, fields, chrom, None, "", "", "", False, h + [g], cause=g)]
    pos_s, ref, alt = fields[1], fields[3], fields[4]
    try:
        pos = int(pos_s)
        if pos < 1:
            raise ValueError
    except ValueError:
        g = f'POS "{pos_s[:20]}" is not a valid position'
        return [Allele(no, 0, fields, chrom, None, ref.upper(), alt.upper(), alt, False, h + [g], cause=g)]
    ref_u, out_dir = ref.strip().upper(), []
    for i, a in enumerate(alt.split(",") if alt else ["."]):
        au = a.strip().upper()
        cause = _reason_not_scorable(ref_u, au)
        out_dir.append(Allele(no, i, fields, chrom, pos, ref_u, au, a, cause is None, h + ([cause] if cause else []),
                         cause=cause or ""))
    return out_dir


def prepare(a: Allele, zb: TwoBit, assembly: str):
    """Search the chromosome in the genome and check REF (sets gname, ref_check, notes)."""
    if a.pos is None:
        a.ref_check = REF_UNCHECKED
        return
    g = genome_name(a.chrom, zb)
    if g is None:
        a.ref_check = REF_UNCHECKED
        a.not_scorable(f"chromosome {a.chrom} not in genome {assembly}")
        return
    a.gname = g
    if assembly == "hg19" and g == "chrM":
        a.note.append("hg19 chrM (UCSC) is not the rCRS (MT in GRCh37)")
    length = zb.length(g)
    if not a.ref or not _BASES_OK.match(a.ref):
        a.ref_check = REF_UNCHECKED
        return
    if a.pos - 1 + len(a.ref) > length:
        a.ref_check = REF_UNCHECKED
        a.not_scorable(f"position outside {g} (length {length})")
        return
    gen = zb.fetch(g, a.pos - 1, a.pos - 1 + len(a.ref))
    if all(r == "N" or r == x for r, x in zip(a.ref, gen)):
        a.ref_check = REF_OK
    else:
        a.ref_check = f"{REF_DIFFERENT} (genome: {gen if len(gen) <= 20 else gen[:20] + '…'})"
        a.note.append("REF does not match the genome: verdict uncertain")


def flanks(zb: TwoBit, a: Allele, w: int):
    s = a.pos - 1
    e = s + len(a.ref)
    left, right = zb.fetch(a.gname, s - w, s), zb.fetch(a.gname, e, e + w)
    h = []
    if len(left) < w or len(right) < w:
        h.append(f"window cut at chromosome end ({len(left)}/{len(right)} bp)")
    n = left.count("N") + right.count("N")
    if n:
        h.append(f"N in window: {n} bases")
    return left, right, h


def six_cases(left: str, right: str):
    """Trim flanks outside to multiples of 6: The 6-mer tokens then end directly before the variant and begin
    directly after it (no end-piece token at the variant). Form M."""
    return left[len(left) % 6:], right[:len(right) - len(right) % 6]


def build_prompt(kind: str, left: str, r: str, a: str, right: str) -> str:
    """Request text of form art (PROMPTS) for the change r>a between the flanks (plus strand)."""
    fields = {"kind": "single-nucleotide variant" if len(r) == len(a) == 1 else "variant", "r": r, "a": a}
    if kind == "marked":
        # Mark flanks explicitly as DNA: same tokens as the automatic detection, but also DNA then,
        # if a flank has over 20 % N (otherwise text; 12:7085916 at ±2000/±4000, 1000 N left).
        left, right = (f"<dna>{s}</dna>" if s else "" for s in six_cases(left, right))
        return PROMPTS[kind].format(left=left, right=right, **fields)
    if kind == "position":
        return PROMPTS[kind].format(ref=left + r + right, pos=len(left) + 1, **fields)
    return PROMPTS[kind].format(ref=left + r + right, alt=left + a + right)


def too_long(a: Allele, w: int):
    if max(len(a.ref), len(a.alt)) > 2 * w + 1:
        return f"allele longer than the window ({2 * w + 1} bp)"
    return None


def scramble(left, right, seed, key_str):
    rng = random.Random(f"{seed}:{key_str}")
    l_, r_ = list(left), list(right)
    rng.shuffle(l_)
    rng.shuffle(r_)
    return "".join(l_), "".join(r_)


# ------------------------------------------------------------------------------------ Genome version
_RE_HG38 = re.compile(r"hg38|grch38|hs38|assembly38|gca_000001405\.(?:1[5-9]|2\d)\b|\bb38\b")
_RE_HG19 = re.compile(r"hg19|grch37|hs37|assembly19|g1k_v37|\bb37\b|gca_000001405\.(?:[1-9]|1[0-4])\b")
_RE_OTHER = re.compile(r"hg18|ncbi36|\bb36\b|chm13|t2t|\bhs1\b")


def _build_from_text(t: str):
    t = t.lower()
    a38, a19 = bool(_RE_HG38.search(t)), bool(_RE_HG19.search(t))
    if a38 != a19:
        return "hg38" if a38 else "hg19"
    if not a38 and _RE_OTHER.search(t):
        return "others"
    return None


def _short(chrom):
    k = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return "M" if k.upper() in ("M", "MT") else k.upper() if k.upper() in ("X", "Y") else k


def detect_genome(meta) -> tuple:
    """(hg19|hg38|None, reasoning) from ##reference/##assembly and ##contig lengths."""
    names_it, others, contig = set(), [], {"hg19": 0, "hg38": 0}
    for z in meta:
        zl = z.lower()
        if zl.startswith(("##reference=", "##assembly=")):
            b = _build_from_text(zl.split("=", 1)[1])
            if b == "others":
                others.append(z[2:80])
            elif b:
                names_it.add(b)
        elif zl.startswith("##contig=<"):
            mid = re.search(r"[<,]\s*ID=([^,>]+)", z)
            mlen = re.search(r"[<,]\s*length=(\d+)", z)
            if mid and mlen:
                k, length = _short(mid.group(1)), int(mlen.group(1))
                if k == "M":            # MT in GRCh37 (rCRS) is as long as chrM in hg38
                    continue
                p38, p19 = LENGTHS["hg38"].get(k) == length, LENGTHS["hg19"].get(k) == length
                if p38 != p19:
                    contig["hg38" if p38 else "hg19"] += 1
            mas = re.search(r"[<,]\s*assembly=([^,>]+)", z)
            if mas and _build_from_text(mas.group(1)) in ("hg19", "hg38"):
                names_it.add(_build_from_text(mas.group(1)))
    matching = [g for g in ("hg19", "hg38") if contig[g]]
    if len(matching) == 2:
        return None, f"contig lengths contradict each other (hg19: {contig['hg19']}, hg38: {contig['hg38']})"
    if len(matching) == 1:
        g = matching[0]
        if names_it - {g}:
            return None, f"header contradicts itself: contig lengths match {g}, ##reference/##assembly names {(names_it - {g}).pop()}"
        return g, f"{contig[g]} contig lengths match {g}" + (", ##reference/##assembly too" if g in names_it else "")
    if len(names_it) == 1:
        g = next(iter(names_it))
        return g, f"##reference/##assembly names {g}"
    if len(names_it) == 2:
        return None, "header names hg19 and hg38"
    if others:
        return None, f"genome version not supported ({others[0]})"
    return None, "header gives no hint of the genome version"


def ref_match(vcf, genome_folder, max_n=200, only=None) -> dict:
    """REF of the first max_n checkable alleles against both genomes: {assembly: (matching, checked)}."""
    out_dir = {}
    for g in only or ("hg38", "hg19"):
        fpath = Path(genome_folder) / f"{g}.2bit"
        if not fpath.exists():
            continue
        ok = n = 0
        with TwoBit(fpath) as zb:
            for no, fields, h in records(vcf):
                for a in split_parts(no, fields, h):
                    if a.index:
                        continue
                    prepare(a, zb, g)
                    if a.ref_check == REF_OK:
                        ok, n = ok + 1, n + 1
                    elif a.ref_check.startswith(REF_DIFFERENT):
                        n += 1
                if n >= max_n:
                    break
        out_dir[g] = (ok, n)
    return out_dir


def _suggestion_text(suggestion):
    if not suggestion:
        return ""
    parts = [f"{g}: {ok} of {n} REF match" for g, (ok, n) in suggestion.items()]
    return " REF check: " + ", ".join(parts) + "."


# ---------------------------------------------------------------------------------- read answer
_NEGATION = {"not", "no", "unlikely", "non", "neither", "nor", "uncertain"}


def read_verdict(text: str):
    """(benign|pathogenic|unclear, note) from the first non-empty line."""
    lines = [z.strip() for z in (text or "").strip().splitlines() if z.strip()]
    if not lines:
        return UNCLEAR, "empty answer"
    w = re.sub(r"[^a-z]+", " ", lines[0].lower()).split()
    echo = len(w) > 2 and w[1] in ("or", "and") and w[2] in ("pathogenic", "benign")
    if w and w[0] in ("pathogenic", "benign") and not echo:
        return w[0], ""
    if len(w) >= 2 and w[0] in ("likely", "probably", "possibly") and w[1] in ("pathogenic", "benign"):
        return w[1], f'answer starts with "{w[0]} {w[1]}"'
    has_p, has_b = "pathogenic" in w, "benign" in w
    if has_p != has_b and not (_NEGATION & set(w)):
        return ("pathogenic" if has_p else "benign"), "verdict read from the first sentence"
    return UNCLEAR, "answer without a clear benign/pathogenic"


def _candidate_text(t):
    return (t or "").strip().strip("*_`\"'.,:;!").lower()


def _class_label(t):
    k = _candidate_text(t)
    if not k:
        return None
    if "pathogenic".startswith(k):
        return "p"
    if "benign".startswith(k):
        return "b"
    return None


def p_pathogenic(content):
    """P = pathogen / (pathogen + benign) from the top_logprobs of the first answer word.
    Return (P or None, note, candidate list of the position used)."""
    alpha = [t for t in (content or [])[:8] if re.search(r"[A-Za-z]", t.get("token", ""))]
    if not alpha:
        return None, "no token probabilities", []
    picked = next((t for t in alpha if _class_label(t.get("token")) is not None), alpha[0])
    p = b = 0.0
    cand = []
    for k in picked.get("top_logprobs") or []:
        lp = k.get("logprob")
        if lp is None:
            continue
        cand.append([k.get("token", ""), round(lp, 4)])
        kl = _class_label(k.get("token"))
        if kl == "p":
            p += math.exp(lp)
        elif kl == "b":
            b += math.exp(lp)
    if p + b <= 0:
        return None, "benign/pathogenic not among the top candidates of the first word", cand
    return p / (p + b), "", cand


# ---------------------------------------------------------------------------------------- Server
class Client:
    """Talks to llama-server (or the fake server), without proxy."""

    def __init__(self, url, timeout=900):
        self.url = url.rstrip("/")
        self.timeout = timeout
        self._op = urllib.request.build_opener(urllib.request.ProxyHandler({}))

    def _get(self, fpath, timeout=30):
        with self._op.open(self.url + fpath, timeout=timeout) as r:
            return json.load(r)

    def info(self) -> dict:
        out_dir = {}
        for name, fpath in (("props", "/props"), ("models", "/v1/models")):
            try:
                out_dir[name] = self._get(fpath)
            except Exception:
                out_dir[name] = {}
        return out_dir

    def chat(self, body) -> dict:
        req = urllib.request.Request(self.url + "/v1/chat/completions", data=json.dumps(body).encode(),
                                     headers={"Content-Type": "application/json"})
        try:
            with self._op.open(req, timeout=self.timeout) as r:
                return json.load(r)
        except urllib.error.HTTPError as ex:
            text = ex.read()[:400].decode("utf-8", "replace")
            ex.close()
            if 400 <= ex.code < 500:
                raise RequestError(f"HTTP {ex.code}: {text}") from None
            raise ServerError(f"HTTP {ex.code}: {text}") from None
        except (urllib.error.URLError, OSError, ValueError) as ex:
            raise ServerError(f"llama-server does not respond ({ex})") from None


def ask_server(prompt: str, reasoning=False, prompt_kind="standard") -> dict:
    """Body for /v1/chat/completions: temperature 0, thinking off, logprobs. Without reasoning the answer ends
    after the first line (stop at the line break, max_tokens 8)."""
    free_prompt = prompt_kind == "free"
    messages = [{"role": "user", "content": prompt}]
    if prompt_kind in ANSWER_START:
        messages.append({"role": "assistant", "content": ANSWER_START[prompt_kind]})
    body = {"messages": messages, "temperature": 0, "seed": 0,
            "max_tokens": max_tokens_for(reasoning, prompt_kind),
            "logprobs": True, "top_logprobs": TOP_LOGPROBS, "cache_prompt": True,
            "chat_template_kwargs": {"enable_thinking": False}}
    if not free_prompt and not reasoning:
        body["stop"] = ["\n"]
    return body


def max_tokens_for(reasoning=False, prompt_kind="standard") -> int:
    return MAX_TOKENS["free" if prompt_kind == "free" else "reasoning" if reasoning else "verdict"]


def model_info(fpath) -> tuple:
    """(file name, quantization) from the model path, e.g. ("carbon-x-q8_0.gguf", "Q8_0")."""
    fpath = str(fpath or "")
    name = re.split(r"[\\/]", fpath)[-1] if fpath else "unknown"
    m = re.search(r"(?i)(iq\d_[a-z]+|q\d_k_[sml]|q\d_k|q\d_\d|bf16|f16|f32)", name)
    return name, m.group(1).upper() if m else "unknown"


def model_stem(fpath) -> str:
    """Model file without .gguf for the file name of the results (0.5.0), e.g. "carbon-x-q8_0"; "" without model."""
    name = re.split(r"[\\/]", str(fpath or ""))[-1]
    return name[:-5] if name.lower().endswith(".gguf") else name


def build_uniform(build) -> str:
    """Build as in /props of llama-server ('b12774-171527522'): `llama-server --version` gives for the GUI
    'b12774 (171527522)'."""
    s = str(build or "").strip()
    m = re.fullmatch(r"b(\d+) \(([0-9a-f]+)\)", s)
    return f"b{m.group(1)}-{m.group(2)}" if m else s


def origin_text(results: dict, field_name: str, fresh=None) -> str:
    """Sheet Run, rows Device and llama.cpp build: what the results say, not the setting of this run.
    new = the keys this run computed (None: all). One value: as it is, only from the progress file
    with "(from the saved progress)"; several: all with count and origin, in the order of the
    progress file."""
    cnt = {}
    for k, d in results.items():
        w = str(d.get(field_name) or "").strip()
        if field_name == "build":
            w = build_uniform(w)
        if not w:
            continue
        n_new, n_alt = cnt.get(w, (0, 0))
        cnt[w] = (n_new + 1, n_alt) if fresh is None or k in fresh else (n_new, n_alt + 1)
    if not cnt:
        return "none (no variant assessed)"
    if len(cnt) == 1:
        w, (n_new, _) = next(iter(cnt.items()))
        return w if n_new else f"{w} (from the saved progress)"
    parts = []
    for w, (n_new, n_alt) in cnt.items():
        source = ("this run" if not n_alt else "from the saved progress" if not n_new
                  else "this run and the saved progress")
        n = n_new + n_alt
        parts.append(f"{w}: {n} variant{'' if n == 1 else 's'} ({source})")
    return "; ".join(parts)


def server_info(info: dict) -> dict:
    props = info.get("props") or {}
    fpath = props.get("model_path") or ""
    if not fpath:
        payload = (info.get("models") or {}).get("data") or [{}]
        fpath = payload[0].get("id", "") if payload else ""
    name, quant = model_info(fpath)
    build = props.get("build_info") or ""
    return {"model_file": name, "quant": quant,
            "build": build_uniform(build) if build else "unknown",
            "n_ctx": (props.get("default_generation_settings") or {}).get("n_ctx")}


# ------------------------------------------------------------------------------- Progress file
class ProgressStore:
    """JSONL: first line settings, then one result per line. If the header does not fit, the old
    file is renamed (never deleted)."""

    def __init__(self, fpath: Path, settings: dict, fresh=False, report=print):
        self.fpath, self.results = Path(fpath), {}
        if self.fpath.exists():
            header, res = self.read_data(self.fpath)
            if fresh or header is None or header.get("settings") != settings:
                alt = self.fpath.with_name(self.fpath.stem + time.strftime(".old-%Y%m%d-%H%M%S") + self.fpath.suffix)
                self.fpath.rename(alt)
                report(f"Old saved progress does not match this run, renamed to {alt.name}")
            else:
                self.results = res
        create_new = not self.fpath.exists()
        self.fpath.parent.mkdir(parents=True, exist_ok=True)
        self._f = open(self.fpath, "a", encoding="utf-8", newline="\n")
        if create_new:
            self._line({"record": "header", "program": f"{PROGRAM} {VERSION}", "settings": settings})
        elif self.fpath.stat().st_size and not self._ends_with_newline():
            self._f.write("\n")

    def _ends_with_newline(self):
        with open(self.fpath, "rb") as f:
            f.seek(-1, os.SEEK_END)
            return f.read(1) == b"\n"

    @staticmethod
    def read_data(fpath):
        """(header, {key: result}) of a JSONL file; aborted lines are skipped."""
        header, res = None, {}
        with open(fpath, encoding="utf-8", errors="replace") as f:
            for z in f:
                try:
                    d = json.loads(z)
                except ValueError:
                    continue            # aborted last line
                if d.get("record") == "header" and header is None:
                    header = d
                elif d.get("record") == "result":
                    res[d["key_str"]] = d
        return header, res

    def _line(self, d):
        self._f.write(json.dumps(d, ensure_ascii=False) + "\n")
        self._f.flush()
        os.fsync(self._f.fileno())

    def write_out(self, key_str, payload):
        d = {"record": "result", "key_str": key_str, **payload}
        self._line(d)
        self.results[key_str] = d

    def close(self):
        self._f.close()


# -------------------------------------------------------------------------------------------- run
@dataclass
class Settings:
    vcf: str
    assembly: str = "auto"                 # auto | hg19 | hg38
    genome_folder: str = ""             # folder with hg19.2bit and hg38.2bit
    window: int = WINDOW_DEFAULT     # bases per side
    reasoning: bool = False
    prompt: str = "standard"            # standard | free | position | marked (PROMPTS)
    control: str = ""                 # "" | swap | shuffle | window
    window_list: tuple = (60, 250, 1000)
    seed: int = 1
    output_folder: str = ""
    max_ref_errors: float = 0.2
    anyway: bool = False
    fresh: bool = False
    device: str = "unknown"
    name_suffix: str = ""               # model file without .gguf, e.g. "carbon-x-q8_0" (GUI always, CLI with --model-file)
    clinvar: str = ""                    # path to the ClinVar index, empty = without pre-stage
    clinvar_decides: bool = True     # skip the model for ClinVar-unambiguous alleles (control run never)
    mane: str = ""                       # path to the MANE folder, empty = without the MANE columns
    gene_list: str = ""                  # path to the gene list file (text list or Excel), no Gene_List column if empty
    panels: tuple = ()                   # panel names for an Excel gene list, in the order given
    panel_sheet: str = ""               # sheet name for an Excel gene list, empty = the only sheet
    gene_pad: int = 50                   # bases each exon of a listed gene is widened by


def output_base(e: Settings) -> Path:
    vcf = Path(e.vcf)
    name = vcf.name
    for end in (".vcf.gz", ".vcf.bgz", ".vcf", ".gz"):
        if name.lower().endswith(end):
            name = name[: -len(end)]
            break
    suffix_text = (f".control-{e.control}" if e.control else "") + (f".prompt-{e.prompt}" if e.prompt != "standard" else "")
    model_file = e.name_suffix or "carbon-x"      # without model file (only --server): name as until 0.4.1
    return (Path(e.output_folder) if e.output_folder else vcf.parent) / f"{name}.{model_file}{suffix_text}"


def file_sha256(fpath) -> str:
    h = hashlib.sha256()
    with open(fpath, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _clinvar_index_for(runner):
    """Open the ClinVar index of this run for one pass; None if none is set.
    Each pass (pre-check, computing, Excel) opens and closes its own connection."""
    if not runner.e.clinvar:
        return None
    import clinvar_stage
    try:
        return clinvar_stage.ClinVarIndex(runner.e.clinvar)
    except clinvar_stage.ClinVarIndexError as ex:
        raise CoreError(f"ClinVar index cannot be opened: {ex}") from None


def _mane_stage_for(runner, v=None):
    """Open the MANE stage (database, genome, gene list) of this run for one pass; None if
    no MANE folder is set. Each pass (pre-check, run, Excel) opens and closes its own stage;
    the gene list is validated here (CoreError), the pre-check does not annotate. A gene
    list opened once (runner.gene_list_object, an Excel file read at the pre-check) is
    reused, so a file that changes or disappears later cannot change the result."""
    if not runner.e.mane:
        if runner.e.gene_list:
            raise CoreError("gene list without MANE data: --mane is not set")
        return None
    import mane_stage
    try:
        return mane_stage.open_stage(runner.e.mane, runner.folder, v["assembly"] if v else None,
                                     gene_list=runner.gene_list_object(),
                                     gene_pad=runner.e.gene_pad)
    except mane_stage.ManeStageError as ex:
        raise CoreError(str(ex)) from None


class Run:
    def __init__(self, e: Settings, client: Client | None = None, progress_cb=None, cancel_event=None, report=print):
        if e.prompt not in PROMPTS:
            raise CoreError(f"unknown prompt {e.prompt}")
        if e.control not in ("", "swap", "shuffle", "window"):
            raise CoreError(f"unknown control run {e.control}")
        if e.reasoning and e.prompt in ANSWER_START:
            raise CoreError(f"prompt {e.prompt} gives no reasoning (the answer starts with {ANSWER_START[e.prompt]})")
        self.e, self.client = e, client
        self.progress_cb = progress_cb or (lambda d: None)
        self.cancel_event = cancel_event or threading.Event()
        self.report = report
        self.folder = Path(e.genome_folder) if e.genome_folder else program_folder() / "genome"
        self.window = list(e.window_list) if e.control == "window" else [e.window]
        self.base = output_base(e)
        self.v = None
        self._sha = None                # sha256 of the VCF (for the progress file), see vcf_sha256()
        self._gene_list_object = None  # gene list opened once (Excel file), set by gene_list_object()
        self.pause = 2.0                # seconds between retries (× attempt)
        self.build_fallback = ""          # build text if /props gives none
        self.new_key = None      # GUI: set() per click on Start, collects over the fallback graphics card -> CPU
        self.index = None               # ClinVar index, opened in precheck_result() (clinvar_stage.ClinVarIndex)
        self.mane = None                # MANE stage, opened in precheck_result() (mane_stage.Stage)
        self.excel_count = {}        # 0.5.7 (B1): from write_excel(): ClinVar-unambiguous without/with earlier verdict

    def _clinvar_skip(self, cv: dict) -> bool:
        """Decides whether an allele is decided by ClinVar alone (no model request).
        In control runs nothing is skipped (they should check the model unchanged)."""
        return bool(cv.get("class_name")) and self.e.clinvar_decides and not self.e.control

    def file_path(self, file_suffix) -> Path:
        return Path(str(self.base) + file_suffix)

    # Pre-check: genome version, counting, REF check. Fast, without model.
    def precheck_result(self) -> dict:
        e = self.e
        if not Path(e.vcf).is_file():
            raise CoreError(f"VCF not found: {e.vcf}")
        header = read_header(e.vcf)
        if e.assembly in ("hg19", "hg38"):
            assembly, cause = e.assembly, "chosen"
        else:
            assembly, cause = detect_genome(header.meta)
            if assembly is None:
                suggestion = ref_match(e.vcf, self.folder)
                raise GenomeUnclear(f"Genome version unclear: {cause}. Please choose hg19 or hg38."
                                  + _suggestion_text(suggestion), suggestion)
        fpath = self.folder / f"{assembly}.2bit"
        if not fpath.exists():
            raise CoreError(f"Genome file missing: {fpath}")
        v = {"assembly": assembly, "genome_reason": cause, "lines": 0, "allele": 0, "scorable": 0, "to_score": 0,
             "not_scorable": {},
             "ref": {REF_OK: 0, REF_DIFFERENT: 0, REF_UNCHECKED: 0}, "max_fields": len(header.columns_list),
             "columns_list": header.columns_list, "meta": header.meta, "warnings": [],
             "clinvar": {"file_path": "", "version": "", "status": {}, "classes": {}, "skipped": 0},
             "mane": {"folder": "", "gff_sha": "", "list_name": "", "list_sha": "", "symbols": 0,
                      "found": 0, "not_found": [], "status": {}, "gene_list": {},
                      "label": "", "mapped": [], "names": ""}}
        cv_module = None
        if e.clinvar:
            import clinvar_stage as cv_module       # only inside the function (no circle import, rule 11)
            try:
                self.index = cv_module.ClinVarIndex(e.clinvar)
            except cv_module.ClinVarIndexError as ex:
                raise CoreError(f"ClinVar index cannot be opened: {ex}") from None
            v["clinvar"]["file_path"] = self.index.meta.get("file_path", "")
            v["clinvar"]["version"] = self.index.meta.get("version", "")
            if assembly == "hg19":
                v["warnings"].append("ClinVar data are for GRCh38; this VCF is hg19, so no variant was "
                                      "looked up in ClinVar")
        if cv_module is None:
            import clinvar_stage as cv_module       # also without index: status and normalization per allele
        try:
            self.mane = mane = _mane_stage_for(self, v)
            if mane is not None:
                v["mane"]["folder"] = mane.mane_dir.name
                v["mane"]["gff_sha"] = mane.gff_sha[:12]
                v["warnings"].extend(mane.notes)
                if mane.symbols:
                    v["mane"]["list_name"] = Path(e.gene_list).name
                    v["mane"]["list_sha"] = mane.list_sha
                    v["mane"]["symbols"] = len(mane.symbols)
                    v["mane"]["found"] = len(mane.found)
                    v["mane"]["not_found"] = list(mane.not_found)
                    v["mane"]["label"] = mane.label
                    v["mane"]["mapped"] = list(mane.mapped)
                    v["mane"]["names"] = mane.names
                    if mane.not_found:
                        v["warnings"].append("Gene list, not in MANE: " + "; ".join(mane.not_found))
            if mane is not None and assembly == "hg19":
                # with a gene list the region was not checked either (it never is on hg19)
                if mane.symbols:
                    v["warnings"].append("MANE data are for GRCh38; this VCF is hg19, so no variant was "
                                          "looked up in MANE and the gene list region was not checked")
                else:
                    v["warnings"].append("MANE data are for GRCh38; this VCF is hg19, so no variant was "
                                          "looked up in MANE")
            with TwoBit(fpath) as zb:
                for no, fields, h in records(e.vcf):
                    v["lines"] += 1
                    v["max_fields"] = max(v["max_fields"], len(fields))
                    for a in split_parts(no, fields, h):
                        v["allele"] += 1
                        prepare(a, zb, assembly)
                        rc = REF_DIFFERENT if a.ref_check.startswith(REF_DIFFERENT) else (a.ref_check or REF_UNCHECKED)
                        v["ref"][rc] += 1
                        cv = cv_module.for_allele(self.index, a, zb, assembly)
                        c = v["clinvar"]
                        c["status"][cv["status"]] = c["status"].get(cv["status"], 0) + 1
                        if cv["class_name"]:
                            c["classes"][cv["class_name"]] = c["classes"].get(cv["class_name"], 0) + 1
                        if self._clinvar_skip(cv):
                            c["skipped"] += 1
                        if a.scorable:
                            n_windows = sum(1 for w in self.window if not too_long(a, w))
                            if not n_windows:
                                a.not_scorable(too_long(a, max(self.window)))
                            elif not self._clinvar_skip(cv):
                                v["to_score"] += n_windows    # skipped alleles do not count
                        if a.scorable:
                            v["scorable"] += 1
                        else:
                            g = a.cause or NOT_SCORABLE
                            g = re.sub(r"symbolic allele .*", "symbolic allele", g)
                            v["not_scorable"][g] = v["not_scorable"].get(g, 0) + 1
        finally:
            if self.index is not None:
                self.index.close()
                self.index = None
            if self.mane is not None:
                self.mane.close()
                self.mane = None
        checked_n = v["ref"][REF_OK] + v["ref"][REF_DIFFERENT]
        if checked_n and v["ref"][REF_DIFFERENT]:
            share = v["ref"][REF_DIFFERENT] / checked_n
            text = f"REF does not match {assembly} for {v['ref'][REF_DIFFERENT]} of {checked_n} variants"
            if checked_n >= 5 and share > e.max_ref_errors:
                other = "hg19" if assembly == "hg38" else "hg38"
                suggestion = ref_match(e.vcf, self.folder, only=[other])
                text += ". Wrong genome version?" + _suggestion_text(suggestion)
                if not e.anyway:
                    raise RefError(text + FORCE, assembly, other, suggestion)
            v["warnings"].append(text)
        self.v = v
        return v

    def vcf_sha256(self, fresh=False) -> str:
        if fresh or self._sha is None:
            self._sha = file_sha256(self.e.vcf)
        return self._sha

    def gene_list_object(self):
        """The gene list of this run, read once: a gene_lists.GeneList (an Excel file or a
        text list), or "" without one. The pre-check opens the file, later passes reuse the
        object, so a file that changes, is moved or is locked later cannot break the run."""
        if not self.e.gene_list:
            return ""
        if self._gene_list_object is None:
            import gene_lists
            try:
                self._gene_list_object = gene_lists.load(self.e.gene_list, panels=self.e.panels,
                                                        sheet=self.e.panel_sheet)
            except gene_lists.GeneListError as ex:
                raise CoreError(str(ex)) from None
        return self._gene_list_object

    def progress(self, model_path) -> dict:
        """What a start with this model would take over from the progress file (after precheck_result(), without server):
        {"file_path", "present", "fits", "done", "open_"}. If it does not fit, run_all() renames it.
        open_ counts only allele windows the model should compute; results for skipped alleles
        from an earlier run do not count as done."""
        fpath = self.file_path(".jsonl")
        out_dir = {"file_path": str(fpath), "present": fpath.is_file(), "fits": False, "done": 0,
               "open_": self.v["to_score"]}
        if not out_dir["present"] or self.e.fresh:
            return out_dir
        name, quant = model_info(model_path)
        try:
            header, res = ProgressStore.read_data(fpath)
        except OSError:
            return out_dir
        if header and header.get("settings") == self._settings_for_store({"model_file": name, "quant": quant}):
            out_dir["fits"] = True
            if self.v["clinvar"]["skipped"]:
                out_dir.update(self._planned_windows(res))
            else:
                # nothing skipped: every stored conclusion belongs to a planned window
                out_dir["done"] = len(res)
                out_dir["open_"] = max(0, self.v["to_score"] - len(res))
        return out_dir

    def _planned_windows(self, res) -> dict:
        """{"done", "open_"} over the windows the model should compute, against the progress file results.
        The VCF is counted once more, because with skipped alleles stored results do not
        count as done. 0.5.7 (B3), for the GUI result list: "clinvar_list" = the first
        CLINVAR_LIST_MAX skipped alleles as ((nr, index, -1), short text, class) in VCF order,
        "clinvar_n" = all skipped alleles, "clinvar_earlier" = keys in erg that belong to skipped
        alleles (verdicts from an earlier run with the switch off)."""
        import clinvar_stage
        index = _clinvar_index_for(self)
        done = open_ = cv_n = earlier = 0
        item_list = []
        try:
            with TwoBit(self.folder / f"{self.v['assembly']}.2bit") as zb:
                for no, fields, h in records(self.e.vcf):
                    for a in split_parts(no, fields, h):
                        prepare(a, zb, self.v["assembly"])
                        if not a.scorable:
                            continue
                        cv = clinvar_stage.for_allele(index, a, zb, self.v["assembly"])
                        if self._clinvar_skip(cv):
                            cv_n += 1
                            if len(item_list) < CLINVAR_LIST_MAX:
                                item_list.append(((a.no, a.index, -1), a.short(), cv["class_name"]))
                            earlier += sum(1 for w in self.window if a.key_str(w) in res)
                            continue
                        for w in self.window:
                            if too_long(a, w):
                                continue
                            if a.key_str(w) in res:
                                done += 1
                            else:
                                open_ += 1
        finally:
            if index is not None:
                index.close()
        return {"done": done, "open_": open_, "clinvar_list": item_list, "clinvar_n": cv_n,
                "clinvar_earlier": earlier}

    def _settings_for_store(self, details):
        e = self.e
        d = {"vcf": Path(e.vcf).name, "vcf_sha256": self.vcf_sha256(), "assembly": self.v["assembly"],
             "window": self.window, "reasoning": e.reasoning, "prompt": e.prompt, "control": e.control,
             "model_file": details["model_file"], "quant": details["quant"]}
        if e.control == "shuffle":
            d["seed"] = e.seed
        return d

    def _ask(self, prompt):
        body = ask_server(prompt, self.e.reasoning, self.e.prompt)
        last_one = None
        for attempt in range(3):
            try:
                answer = self.client.chat(body)
                ch = (answer.get("choices") or [{}])[0]
                text = (ch.get("message") or {}).get("content") or ""
                if not text.strip() and "stop" in body:      # Answer began with a line break
                    b2 = dict(body, max_tokens=16)
                    b2.pop("stop")
                    answer = self.client.chat(b2)
                    ch = (answer.get("choices") or [{}])[0]
                    text = (ch.get("message") or {}).get("content") or ""
                return answer, ch, text
            except ServerError as ex:
                last_one = ex
                if self.cancel_event.is_set():
                    raise Cancelled() from None
                time.sleep(self.pause * (attempt + 1))
        raise ServerError(f"llama-server does not respond (3 attempts): {last_one}")

    def _score(self, zb, a: Allele, w: int, details) -> dict:
        e = self.e
        left, right, notes = flanks(zb, a, w)
        if e.control == "shuffle":
            left, right = scramble(left, right, e.seed, a.key_str(w))
        r, alt = (a.alt, a.ref) if e.control == "swap" else (a.ref, a.alt)
        t0 = time.monotonic()
        base = {"ref_len": len(left) + len(r) + len(right), "alt_len": len(left) + len(alt) + len(right),
                 "device": e.device, "build": details["build"], "model_file": details["model_file"], "quant": details["quant"]}
        try:
            answer, ch, text = self._ask(build_prompt(e.prompt, left, r, alt, right))
        except RequestError as ex:
            return {**base, "verdict": NOT_SCORABLE, "p": None, "reasoning": "", "raw_text": "",
                    "note": notes + [f"server refused: {ex}"[:300]], "seconds": round(time.monotonic() - t0, 2)}
        secs = round(time.monotonic() - t0, 2)
        verdict, h_verdict = read_verdict(text)
        if h_verdict:
            notes.append(h_verdict)
        content = (ch.get("logprobs") or {}).get("content") or []
        if e.prompt == "free":
            p, h_p, cand = None, "", []
        else:
            p, h_p, cand = p_pathogenic(content)
        if h_p:
            notes.append(h_p)
        lines = text.strip().split("\n", 1)
        if verdict == UNCLEAR:
            reas = text.strip()
        elif e.prompt == "free":
            reas = text.strip()
        else:
            reas = lines[1].strip() if e.reasoning and len(lines) > 1 else ""
        if ch.get("finish_reason") == "length" and (e.reasoning or e.prompt == "free"):
            notes.append("answer cut off at max_tokens")
        usage = answer.get("usage") or {}
        return {**base, "verdict": verdict, "p": None if p is None else round(p, 6), "reasoning": reas,
                "raw_text": text, "note": notes, "seconds": secs, "candidates": cand,
                "prompt_tokens": usage.get("prompt_tokens"), "completion_tokens": usage.get("completion_tokens")}

    def run_all(self) -> dict:
        if self.client is None:
            raise CoreError("no llama-server given")
        v = self.v or self.precheck_result()
        for w_ in v["warnings"]:
            self.report("WARNING: " + w_)
        details = server_info(self.client.info())
        if self.cancel_event.is_set():           # e.g. cancel during the server start: info() was then empty and
            raise Cancelled()             # the progress file would otherwise be renamed as not matching
        if details["build"] == "unknown" and self.build_fallback:
            details["build"] = build_uniform(self.build_fallback)
        self.details = details
        self.vcf_sha256(fresh=True)
        memory_mib = ProgressStore(self.file_path(".jsonl"), self._settings_for_store(details),
                                    fresh=self.e.fresh, report=self.report)
        fresh = self.new_key if self.new_key is not None else set()   # sheet Run: Device, build
        import clinvar_stage                   # only inside the function (rule 11)
        index = _clinvar_index_for(self)
        try:
            total, done, new_s, new_n = v["to_score"], 0, 0.0, 0
            with TwoBit(self.folder / f"{v['assembly']}.2bit") as zb:
                for no, fields, h in records(self.e.vcf):
                    for a in split_parts(no, fields, h):
                        prepare(a, zb, v["assembly"])
                        if not a.scorable:
                            continue
                        if index is not None:
                            cv = clinvar_stage.for_allele(index, a, zb, v["assembly"])
                            if self._clinvar_skip(cv):
                                continue   # no request, no JSONL entry, no progress message
                        for w in self.window:
                            if too_long(a, w):
                                continue
                            done += 1
                            k = a.key_str(w)
                            if k in memory_mib.results:
                                continue
                            if self.cancel_event.is_set():
                                raise Cancelled()
                            res = self._score(zb, a, w, details)
                            memory_mib.write_out(k, res)
                            fresh.add(k)
                            new_s, new_n = new_s + res["seconds"], new_n + 1
                            self.progress_cb({"done": done, "total": total, "variant": a.short(), "window": w,
                                              "verdict": res["verdict"], "p": res["p"], "seconds": res["seconds"],
                                              "rest_s": (total - done) * new_s / new_n})
            target_path = write_excel(self, memory_mib.results, fresh)
        finally:
            if index is not None:
                index.close()
            memory_mib.close()
        cnt = {}
        for d in memory_mib.results.values():
            cnt[d["verdict"]] = cnt.get(d["verdict"], 0) + 1
        return {"excel": str(target_path), "jsonl": str(memory_mib.fpath), "verdicts": cnt, "rescored": new_n,
                "seconds_new": round(new_s, 1), "clinvar": v["clinvar"], **self.excel_count,
                **{k: v[k] for k in ("assembly", "lines", "allele", "scorable")}}


# ------------------------------------------------------------------------------------------- Excel
def _cell(ws, val, notes, column_no, source):
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
    if val is None or isinstance(val, (int, float)):
        return val
    s = str(val)
    if ILLEGAL_CHARACTERS_RE.search(s):
        s = ILLEGAL_CHARACTERS_RE.sub("�", s)
        notes.append(f"control characters in {column_no} replaced")
    if len(s) > EXCEL_MAX_CHARS:
        marker = " …[truncated]"
        s = s[: EXCEL_MAX_CHARS - len(marker)] + marker
        notes.append(f"{column_no} truncated (complete {source})")
    if s.startswith("="):                  # never write as a formula
        c = WriteOnlyCell(ws, value=s)
        c.data_type = "s"
        return c
    return s


def _vcf_value(i, s):
    if s is None:           # 0.5.8 (review B1): data line shorter than the header, the column is missing
        return None
    if i == 1 and s.isdigit():
        return int(s)
    if i == 5:
        try:
            f = float(s)
            if not math.isfinite(f):
                return s
            return int(f) if f.is_integer() and "." not in s and "e" not in s.lower() else f
        except ValueError:
            return s
    return s


def write_excel(runner: Run, results: dict, new_key=None) -> Path:
    """new_key = keys this run computed (None: all), see origin_text()."""
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font
    e, v = runner.e, runner.v
    details = getattr(runner, "details", {"model_file": "", "quant": "", "build": ""})
    nvcf = max(v["max_fields"], len(v["columns_list"]))
    vcf_sp = list(v["columns_list"]) + [f"Field_{i + 1}" for i in range(len(v["columns_list"]), nvcf)]
    new_col = NEW_COLUMNS[:1] + (["Control"] if e.control else []) + NEW_COLUMNS[1:]
    wb = Workbook(write_only=True)
    bold_font = Font(bold=True)
    widths = {"INFO": 40, "Reasoning": 60, "Note": 45, "REF": 14, "ALT": 14, "ALT_Allele": 14, "Class": 18,
               "Decided_by": 12, "ClinVar_Status": 34, "ClinVar_Germline": 28, "ClinVar_Stars": 8,
               "ClinVar_ONC": 22, "ClinVar_ONC_Stars": 8, "ClinVar_SCI": 20, "ClinVar_SCI_Stars": 8,
               "ClinVar_ID": 12, "ClinVar_Gene": 14, "Normalized_Variant": 24, "MANE_Status": 34,
               "MANE_Gene": 14, "MANE_Transcript": 22, "MANE_RefSeq": 16, "MANE_Consequence": 40,
               "MANE_HGVS_c": 22, "MANE_HGVS_p": 22, "Gene_List": 20, "VAF": 9, "Depth": 9}
    sheets, ws, lines_in_sheet = [], None, 0
    cnt = {}
    skipped_lines = 0
    earlier_lines = 0                            # 0.5.7 (B1): ClinVar-unambiguous, model verdict from an earlier run
    import clinvar_stage                        # inside the function (rule 11)
    import variant_notation
    import mane_stage

    def new_sheet():
        nonlocal ws, lines_in_sheet
        ws = wb.create_sheet("Variants" if not sheets else f"Variants ({len(sheets) + 1})")
        sheets.append(ws)
        from openpyxl.utils import get_column_letter
        for i, name in enumerate(vcf_sp + new_col, 1):
            ws.column_dimensions[get_column_letter(i)].width = widths.get(name, 12)
        ws.freeze_panes = "A2"
        header = []
        for name in vcf_sp + new_col:
            c = WriteOnlyCell(ws, value=name)
            c.font = bold_font
            header.append(c)
        ws.append(header)
        lines_in_sheet = 1

    control_text = {"swap": "swap (Ref/Alt swapped)", "shuffle": f"shuffle (flanks shuffled, seed {e.seed})"}
    m = v["mane"]
    m["status"], m["gene_list"] = {}, {}         # counted anew: the GUI can write the file again after one pre-check
    index = mane = None                          # the finally closes what is open when opening the other one fails
    try:
        index = _clinvar_index_for(runner)
        mane = _mane_stage_for(runner, v)
        cv_meta = dict(index.meta) if index is not None else {}
        new_sheet()
        with TwoBit(runner.folder / f"{v['assembly']}.2bit") as zb:
            for no, fields, h in records(e.vcf):
                for a in split_parts(no, fields, h):
                    prepare(a, zb, v["assembly"])
                    cv = clinvar_stage.for_allele(index, a, zb, v["assembly"])
                    ms = mane_stage.for_allele(mane, a, zb, v["assembly"], cv)
                    if ms["status"]:
                        m["status"][ms["status"]] = m["status"].get(ms["status"], 0) + 1
                    if ms["gene_list"]:
                        m["gene_list"][ms["gene_list"]] = m["gene_list"].get(ms["gene_list"], 0) + 1
                    vaf, depth, h_vt = variant_notation.vaf_depth(a.fields, a.index)
                    skipped = runner._clinvar_skip(cv)
                    for w in (runner.window if a.scorable else [None]):
                        notes = list(a.note) + ([h_vt] if h_vt else [])
                        d = results.get(a.key_str(w)) if w is not None else None
                        cause = too_long(a, w) if (w is not None and d is None) else None
                        if skipped and d is None:
                            # decided by ClinVar: no model columns, own line in the counting
                            notes.append(SKIPPED_NOTE)
                            verdict, p, reas, w_, strand, origin, secs = "", None, "", None, "", ["", "", "", ""], None
                            count_skipped = True
                        elif not a.scorable or cause:
                            if cause:
                                notes.append(cause)
                            verdict, p, reas, w_, strand = NOT_SCORABLE, None, "", w if cause else None, ""
                            origin, secs = ["", "", "", ""], None
                            count_skipped = False
                        elif d is None:
                            notes.append("not assessed yet")
                            verdict, p, reas, w_, strand, origin, secs = "", None, "", w, "+", ["", "", "", ""], None
                            count_skipped = False
                        else:
                            notes += d.get("note") or []
                            verdict, p, reas = d["verdict"], d.get("p"), d.get("reasoning", "")
                            w_, strand, secs = w, "+", d.get("seconds")
                            origin = [d.get("model_file", ""), d.get("quant", ""), d.get("device", ""),
                                        d.get("build", "")]
                            count_skipped = False
                        if count_skipped:
                            skipped_lines += 1
                        else:
                            if skipped and d is not None:
                                earlier_lines += 1
                            cnt[verdict] = cnt.get(verdict, 0) + 1
                        line = []
                        for i in range(nvcf):
                            s = fields[i] if i < len(fields) else None
                            z = _cell(ws, _vcf_value(i, s), notes, vcf_sp[i], "in the VCF")
                            line.append(None if s is None else z)
                        control = []
                        if e.control:
                            control = [control_text.get(e.control, f"window ±{w_}" if w_ else "window")]
                        reas_line = _cell(ws, reas, notes, "Reasoning", "in the saved progress .jsonl")
                        alt_z = _cell(ws, a.alt_orig, notes, "ALT_Allele", "in the VCF")
                        fresh = [alt_z, *control,
                               _cell(ws, cv["class_name"] or None, notes, "Class", ""),
                               _cell(ws, "ClinVar" if cv["class_name"] else ("DNA model" if d is not None else None),
                                      notes, "Decided_by", ""),
                               verdict, p, reas_line,
                               _cell(ws, cv["status"], notes, "ClinVar_Status", ""),
                               _cell(ws, cv["germline"], notes, "ClinVar_Germline", ""),
                               _cell(ws, cv["stars"], notes, "ClinVar_Stars", ""),
                               _cell(ws, cv["onc"], notes, "ClinVar_ONC", ""),
                               _cell(ws, cv["onc_stars"], notes, "ClinVar_ONC_Stars", ""),
                               _cell(ws, cv["sci"], notes, "ClinVar_SCI", ""),
                               _cell(ws, cv["sci_stars"], notes, "ClinVar_SCI_Stars", ""),
                               _cell(ws, cv["variation_id"], notes, "ClinVar_ID", ""),
                               _cell(ws, cv["gene"], notes, "ClinVar_Gene", ""),
                               _cell(ws, cv["normalized"] or None, notes, "Normalized_Variant", ""),
                               _cell(ws, ms["status"], notes, "MANE_Status", ""),
                               _cell(ws, ms["gene"], notes, "MANE_Gene", ""),
                               _cell(ws, ms["transcript"], notes, "MANE_Transcript", ""),
                               _cell(ws, ms["refseq"], notes, "MANE_RefSeq", ""),
                               _cell(ws, ms["consequence"], notes, "MANE_Consequence", ""),
                               _cell(ws, ms["hgvsc"], notes, "MANE_HGVS_c", ""),
                               _cell(ws, ms["hgvsp"], notes, "MANE_HGVS_p", ""),
                               _cell(ws, ms["gene_list"], notes, "Gene_List", ""),
                               vaf, depth,
                               a.ref_check, None, v["assembly"], w_, strand, *origin, secs]
                        fresh[new_col.index("Note")] = _cell(ws, "; ".join(dict.fromkeys(x for x in notes if x)),
                                                           [], "Note", "")
                        if lines_in_sheet >= EXCEL_MAX_ROWS:
                            new_sheet()
                        pz = new_col.index("P_pathogenic")
                        if isinstance(fresh[pz], float):
                            c = WriteOnlyCell(ws, value=fresh[pz])
                            c.number_format = "0.000"
                            fresh[pz] = c
                        vz = new_col.index("VAF")
                        if isinstance(fresh[vz], (int, float)) and not isinstance(fresh[vz], bool):
                            c = WriteOnlyCell(ws, value=fresh[vz])
                            c.number_format = "0.0%"
                            fresh[vz] = c
                        ws.append(line + fresh)
                        lines_in_sheet += 1
    finally:
        if index is not None:
            index.close()
        if mane is not None:
            mane.close()
    runner.excel_count = {"clinvar_without_model": skipped_lines, "clinvar_earlier": earlier_lines}   # 0.5.7
    info = wb.create_sheet("Run")
    c = v["clinvar"]
    if not e.clinvar:
        clinvar_value = "not used (no ClinVar data)"
    elif v["assembly"] == "hg19":
        clinvar_value = "not used (genome hg19; ClinVar data are GRCh38)"
    else:
        clinvar_value = (f"{cv_meta.get('file_path', '')}, file date {cv_meta.get('version', '')}, "
                        f"md5 {cv_meta.get('md5', '')}")
    index_value = (f"built {cv_meta.get('built_at', '')} by {cv_meta.get('program', '')}; normalized with "
                  f"{cv_meta.get('assembly', '')}: {'yes' if cv_meta.get('normalized') == 'yes' else 'no'}; "
                  f"{cv_meta.get('variants', '')} variants") if cv_meta else ""
    sample = v["columns_list"][9] if len(v["columns_list"]) > 9 else "(none)"
    if not e.mane:
        mane_value = "not used (no MANE data)"
    elif v["assembly"] == "hg19":
        mane_value = "not used (genome hg19; MANE data are GRCh38)"
    else:
        mane_value = f"{m['folder']}, MANE v1.5 GRCh38, sha256 {m['gff_sha']}"
    if not e.gene_list:
        gene_list_value = "not used"
    else:
        # the label starts with the file name; the sheet and the panels follow after the sha256
        sheet_and_panels = m["label"][len(m["list_name"]):]
        gene_list_value = (f"{m['list_name']}, sha256 {m['list_sha']}{sheet_and_panels}, {m['symbols']} symbols, "
                           f"{m['found']} genes in MANE, {len(m['not_found'])} not found")
    # the MANE block stands directly after the ClinVar rows ("ClinVar license" is their
    # last row), so it does not interrupt them
    mane_rows = [
        ("MANE", mane_value),
        ("MANE transcripts shown", "per allele the MANE transcripts within 5000 bp of the variant, without "
                                    "upstream/downstream entries unless nothing else remains, MANE Select "
                                    "first, then sorted by gene and transcript; joined with \"; \", empty "
                                    "values as \"-\""),
        *[(f"MANE status: {s}", n) for s, n in sorted(m["status"].items())],
        ("Gene list", gene_list_value),
        *([("Gene list not found", "; ".join(m["not_found"]))] if m["not_found"] else []),
        *([("Gene list mapped", "; ".join(m["mapped"]))] if m["mapped"] else []),
        *([("Gene list names", f"MANE v1.5 symbols; previous and newer symbols from {m['names']}")]
           if m["names"] else []),
        ("Gene list scope", f"Gene_List = in scope when any base of the normalized allele lies in an exon of a "
                            f"listed gene, widened by {e.gene_pad} bp on each side; in scope (known position) "
                            f"when ClinVar assigns a pathogenic/Likely pathogenic germline classification, an "
                            f"Oncogenic/Likely oncogenic ONC value or an SCI value from Tier I or II to a listed "
                            f"gene of the allele; otherwise outside"),
        *[(f"Gene list: {s}", n) for s, n in sorted(m["gene_list"].items())],
    ]
    lines = [
        ("Program", f"{PROGRAM} {VERSION}"),
        ("Purpose", f"{PURPOSE[0].upper()}{PURPOSE[1:]}. No diagnostics, not a medical device."),
        ("Created", dt.datetime.now().astimezone().isoformat(timespec="seconds")),
        ("VCF", str(Path(e.vcf).name)), ("VCF SHA-256", file_sha256(e.vcf)),
        ("Genome", f"{v['assembly']} ({v['genome_reason']})"),
        ("Window_bp", f"bases per side: {', '.join(str(x) for x in runner.window)}"),
        ("Strand", "+ (plus strand, as in the VCF)"),
        ("Prompt", PROMPTS[e.prompt] + (f"\n[answer starts with {ANSWER_START[e.prompt]}]"
                                        if e.prompt in ANSWER_START else "")),
        ("Reasoning", "on" if e.reasoning else "off"),
        ("Control run", control_text.get(e.control, e.control) or "none"),
        ("ClinVar", clinvar_value),
        ("ClinVar index", index_value),
        ("ClinVar rule", "A variant is decided by ClinVar alone when its germline classification (CLNSIG) is "
                          "Pathogenic, Likely_pathogenic, Pathogenic/Likely_pathogenic, Benign, Likely_benign or "
                          "Benign/Likely_benign with at least 2 stars (CLNREVSTAT) and without contradiction from "
                          "the somatic fields; P/LP maps to likely pathogenic and B/LB to likely benign. ONC and "
                          "SCI are ClinVar's own somatic fields (source terms, not a SeqVerdict class)."),
        ("DNA model for ClinVar-clear variants",
         "run as well (control run)" if e.control else (
             "run as well" if not e.clinvar_decides
             else (f"skipped in this run; {earlier_lines} verdicts from an earlier run" if earlier_lines
                   else "skipped"))),
        *[(f"ClinVar status: {s}", n) for s, n in sorted(c["status"].items())],
        *[(f"Class {k}", n) for k, n in sorted(c["classes"].items())],
        ("DNA model skipped (ClinVar clear)", skipped_lines),     # 0.5.7 (B1): only lines without a model verdict
        ("VAF / Depth", f"first sample column {sample}; VAF = AF, else allele reads (AD or CLCAD2) / DP; "
                         "display only, not used for any decision"),
        ("Normalized_Variant", "chromosome-position-REF-ALT, shortest left-aligned form (as in ClinVar and gnomAD)"),
        ("ClinVar license", cv_meta.get("license_info", "")),
        *mane_rows,
        ("Model", details.get("model_file", "")), ("Quantization", details.get("quant", "")),
        ("Device", origin_text(results, "device", new_key)),
        ("llama.cpp build", origin_text(results, "build", new_key)),
        ("Data lines", v["lines"]), ("Excel rows", sum(cnt.values()) + skipped_lines),
        *[(f"Verdict {k or 'open'}", n) for k, n in sorted(cnt.items())],
        ("REF check", ", ".join(f"{k}: {n}" for k, n in v["ref"].items())),
        *[("Warning", w_) for w_ in v["warnings"]],
        ("P_pathogenic", "share of pathogenic in (benign + pathogenic) for the first answer word "
                                  "(top_logprobs); not calibrated, only for sorting and ROC analyses."),
    ]
    for k, val in lines:
        c = WriteOnlyCell(info, value=k)
        c.font = bold_font
        info.append([c, _cell(info, val, [], k, "")])
    header_sheet = wb.create_sheet("VCF header")
    for z in v["meta"]:
        header_sheet.append([_cell(header_sheet, z, [], "VCF header", "")])
    header_sheet.append([_cell(header_sheet, "#" + "\t".join(v["columns_list"]), [], "VCF header", "")])
    target_path = runner.file_path(".xlsx")
    target_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = target_path.with_name(target_path.name + ".tmp")
    wb.save(tmp)
    try:
        os.replace(tmp, target_path)
    except PermissionError:                # file is open in Excel (Windows)
        target_path = target_path.with_name(target_path.stem + time.strftime("-%Y%m%d-%H%M%S") + ".xlsx")
        os.replace(tmp, target_path)
        runner.report(f"Excel file was locked (open in Excel?), saved as {target_path.name}")
    return target_path


# --------------------------------------------------------------------------------------------- CLI
def _number_list(s):
    try:
        values_list = tuple(int(x) for x in s.split(",") if x.strip())
    except ValueError:
        raise argparse.ArgumentTypeError("list like 60,250,1000 expected") from None
    if not values_list or min(values_list) < 1:
        raise argparse.ArgumentTypeError("windows must be ≥ 1")
    return values_list


def main(argv=None) -> int:
    try:
        sys.stdout.reconfigure(errors="replace")
    except (AttributeError, ValueError):
        pass
    ap = argparse.ArgumentParser(description=f"{PROGRAM} {VERSION}: VCF -> DNA language model -> Excel "
                                             "(research, no diagnostics)")
    ap.add_argument("vcf")
    ap.add_argument("--assembly", choices=("auto", "hg19", "hg38"), default="auto")
    ap.add_argument("--genome-folder", default="", help="folder with hg19.2bit/hg38.2bit (default: <program>/genome)")
    ap.add_argument("--window", type=int, default=WINDOW_DEFAULT, help=f"bases per side (default {WINDOW_DEFAULT})")
    ap.add_argument("--reasoning", action="store_true", help="write reasoning too (slower)")
    ap.add_argument("--prompt", choices=tuple(PROMPTS), default="standard",
                    help="request form: standard (A), position (P, wording of the training), marked (M), free")
    ap.add_argument("--control", choices=("swap", "shuffle", "window"), default="")
    ap.add_argument("--window-list", type=_number_list, default=(60, 250, 1000))
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--output-folder", default="")
    ap.add_argument("--rerun", dest="fresh", action="store_true", help="do not reuse the progress file (the old one is renamed)")
    ap.add_argument("--force", dest="anyway", action="store_true", help="compute even with many REF mismatches")
    ap.add_argument("--check-only", action="store_true", help="only genome version, counting and REF check")
    ap.add_argument("--server", default="", help="URL of a running llama-server")
    ap.add_argument("--llama-server", default="", help="path to llama-server (started and terminated)")
    ap.add_argument("--model-file", default="", help="GGUF file for --llama-server (with --server only file name)")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--ctx", type=int, default=0, help="-c for llama-server (default: from window and reasoning)")
    ap.add_argument("--gpu", action="store_true", help="start llama-server with graphics card (Vulkan build, --fit)")
    ap.add_argument("--device", default="", help="text for the Device column (default: CPU or GPU with "
                                                 "--llama-server)")
    ap.add_argument("--clinvar", default="", metavar="PATH",
                    help="ClinVar index (path to clinvar.sqlite or auto = newest under <program>/sources)")
    ap.add_argument("--clinvar-display-only", action="store_true",
                    help="show ClinVar only (columns), the model still rates every variant")
    ap.add_argument("--mane", default="", metavar="PATH",
                    help="MANE folder (path to the GFF/summary or auto = <program>/mane)")
    ap.add_argument("--gene-list", default="", metavar="FILE",
                    help="gene list file: a text file with one symbol per line (empty lines and # comments "
                         "allowed) or an Excel file with panels (then name a panel with --panel)")
    ap.add_argument("--panel", action="append", default=[], metavar="NAME",
                    help="panel of an Excel gene list (repeatable; a gene in several panels counts once)")
    ap.add_argument("--panel-sheet", default="", metavar="NAME",
                    help="sheet of an Excel gene list (only needed with several sheets)")
    ap.add_argument("--gene-pad", type=int, default=50, metavar="N",
                    help="bases each exon of a listed gene is widened by (default 50, ≥ 0)")
    a = ap.parse_args(argv)
    if a.window < 1:
        ap.error("--window must be ≥ 1")
    if a.gene_pad < 0:
        ap.error("--gene-pad must be ≥ 0")
    if (a.panel or a.panel_sheet) and not a.gene_list:
        ap.error("--panel and --panel-sheet need --gene-list")

    def show(d):
        p = "" if d["p"] is None else f" P={d['p']:.3f}"
        print(f"[{d['done']}/{d['total']}] {d['variant']} ±{d['window']} -> {d['verdict']}{p} "
              f"({d['seconds']:.1f} s, ~{d['rest_s'] / 60:.1f} min left)", flush=True)

    clinvar_path = a.clinvar
    if clinvar_path == "auto":
        import clinvar_stage                     # only inside the function (rule 11)
        found = clinvar_stage.newest_index(program_folder() / "sources")
        if found is None:
            print(f"No ClinVar index found in {program_folder() / 'sources'}; running without ClinVar "
                  "(clinvar_stage.py download)", flush=True)
            clinvar_path = ""
        else:
            clinvar_path = str(found)

    mane_path = a.mane
    if mane_path == "auto":
        import mane_stage                     # only inside the function (rule 11)
        found_mane = mane_stage.auto_mane_dir()
        if not found_mane:
            if a.gene_list:
                print(f"ERROR: gene list without MANE data: --mane auto found no MANE data in "
                      f"{program_folder() / 'mane'}", flush=True)
                return 1
            print(f"No MANE data found in {program_folder() / 'mane'}; running without MANE", flush=True)
            mane_path = ""
        else:
            mane_path = found_mane

    server = None
    try:
        e = Settings(vcf=a.vcf, assembly=a.assembly, genome_folder=a.genome_folder, window=a.window,
                          reasoning=a.reasoning, prompt=a.prompt, control=a.control,
                          window_list=a.window_list,
                          seed=a.seed, output_folder=a.output_folder, anyway=a.anyway, fresh=a.fresh,
                          device=a.device or (("GPU" if a.gpu else "CPU") if a.llama_server else "unknown"),
                          name_suffix=model_stem(a.model_file), clinvar=clinvar_path,
                          clinvar_decides=not a.clinvar_display_only, mane=mane_path,
                          gene_list=a.gene_list, panels=tuple(a.panel), panel_sheet=a.panel_sheet,
                          gene_pad=a.gene_pad)
        runner = Run(e, progress_cb=show)
        v = runner.precheck_result()
        print(f"Genome {v['assembly']} ({v['genome_reason']}); {v['lines']} lines, {v['allele']} alleles, "
              f"{v['scorable']} assessable; REF: {v['ref']}; not assessable: {v['not_scorable']}", flush=True)
        c = v["clinvar"]
        if c["version"]:
            print(f"ClinVar {c['file_path']}, file date {c['version']}: "
                  + ", ".join(f"{n} {s}" for s, n in sorted(c["status"].items()))
                  + f"; DNA model skipped for {c['skipped']} of {v['allele']} alleles", flush=True)
        else:
            print("ClinVar: not used (no ClinVar data)", flush=True)
        m = v["mane"]
        if e.mane and v["assembly"] != "hg19":
            if m["symbols"]:
                if m["not_found"]:
                    not_found_text = f", {len(m['not_found'])} not found ({'; '.join(m['not_found'])})"
                else:
                    not_found_text = ", 0 not found"
                print(f"MANE v1.5 from {m['folder']}; gene list {m['label']}: "
                      f"{m['symbols']} symbols, {m['found']} genes in MANE{not_found_text}", flush=True)
                if m["mapped"]:
                    print("Gene list mapped: " + "; ".join(m["mapped"]), flush=True)
            else:
                print(f"MANE v1.5 from {m['folder']}", flush=True)
        elif e.mane:
            print("MANE: not used (genome hg19; MANE data are GRCh38)", flush=True)
        else:
            print("MANE: not used (no MANE data)", flush=True)
        if a.check_only:
            for w_ in v["warnings"]:
                print("WARNING:", w_)
            return 0
        if a.llama_server:
            from seqverdict_server import LlamaServer, context_for
            if not a.model_file:
                ap.error("--model-file missing")
            ctx = a.ctx or context_for(max(runner.window), max_tokens_for(a.reasoning, a.prompt))
            server = LlamaServer(a.llama_server, a.model_file, ctx=ctx, threads=a.threads, gpu=a.gpu,
                                 log=runner.file_path(".llama-server.log"))
            print("starting llama-server …", flush=True)
            server.start()
            runner.client = Client(server.url, timeout=1800 if a.reasoning or a.prompt == "free" else 900)
            from seqverdict_server import build_text
            runner.build_fallback = build_text(a.llama_server)
        elif a.server:
            runner.client = Client(a.server)
        else:
            ap.error("give --server or --llama-server (or --check-only)")
        res = runner.run_all()
        print(json.dumps(res, ensure_ascii=False, indent=1))
        return 0
    except GenomeUnclear as ex:
        print("ERROR:", ex, "(--assembly hg19|hg38)")
        return 1
    except CoreError as ex:
        print("ERROR:", ex)
        return 1
    except (KeyboardInterrupt, Cancelled):
        print("Cancelled. Run the same command again to resume.")
        return 3
    finally:
        if server:
            server.stop()


if __name__ == "__main__":
    sys.exit(main())
