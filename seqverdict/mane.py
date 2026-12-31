#!/usr/bin/env python3
"""MANE transcript annotation like VEP 116 with MANE transcripts.

- ManeDB: parse the official MANE GFF3 (MANE.GRCh38.v1.5.ensembl_genomic.gff.gz) plus
  summary file into a compact cache; rebuild when a source file's SHA-256 changes.
- annotate: consequences, HGVS c./n. and p. descriptions, protein coordinates, exon/intron
  numbers for MANE Select and MANE Plus Clinical transcripts (up to 5000 bp up/downstream).
- to_genome: HGVS c./n. on a MANE transcript back to a genomic variant.

Consequence terms and HGVS formatting follow Ensembl VEP 116 (VariationEffect.pm,
TranscriptVariationAllele.pm, BaseTranscriptVariationAllele.pm); the algorithm here is an
independent Python re-implementation of those rules.

Deliberate differences, where VEP's notation is not HGVS:
- intron next to the last stop-codon base (codon n): c.<n>+N / c.<n>-N, VEP c.*N / c.*-N;
  to_genome also reads c.*-N, but c.*N is always 3'UTR base N;
- start_lost over several codons: p.Met1?, VEP p.Met1_?2;
- insertion right before the stop codon: p.Xaa9_Ter10insYaa, VEP gives no p.;
- frame shift in the stop codon: p.Ter10GlnextTer5 as for every other stop loss, VEP p.Ter10=
  or p.Ter10delinsGlnTer; a codon cut off by the end of the transcript is Xaa, VEP Ter;
- protein dup and the 3' rule also at the last residue.

Pure Python >= 3.12, no dependencies outside the standard library.
"""
from __future__ import annotations

import argparse
import bisect
import collections
import gzip
import hashlib
import os
import pickle
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
import weakref

from seqverdict_core import TwoBit, genome_name
from variant_notation import normalize as _normalize_allele

__version__ = "0.1.0"

# performance knobs for _CachedTwoBit
_BLOCK = 1 << 12           # bases per cached decoded block
_MAX_BLOCKS = 30000       # ~125 MB decoded text (budget: <1.5 GB total)

# upstream/downstream distance for annotate(), like VEP's --distance default
UPSTREAM_DOWNSTREAM_DISTANCE = 5000

# how far HGVS 3'-shifting may walk (VEP uses 1000 bases)
MAX_SHIFT = 1000


class ManeError(Exception):
    """Raised for unusable input (bad HGVS, unknown transcript)."""


# ----------------------------------------------------------------------------------------------- genetic code

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {}
for _i, _a in enumerate(_AAS):
    CODON_TABLE[_BASES[_i // 16] + _BASES[(_i // 4) % 4] + _BASES[_i % 4]] = _a
# paired codons (6 nt -> 2 aa) for the fast path in translate()
_CODON_PAIRS = {c1 + c2: a1 + a2
                for c1, a1 in CODON_TABLE.items() for c2, a2 in CODON_TABLE.items()}
AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
    "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
    "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter",
    "X": "Xaa", "U": "Sec", "O": "Pyl", "B": "Asx", "Z": "Glx", "J": "Xle",
}

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def translate(seq: str) -> str:
    """Translate DNA like Bio::Seq::translate: whole codons, stop '*'."""
    s = seq.upper()
    n = len(s) - len(s) % 3
    if n == 0:
        return ""
    # local-variable binding + paired-codon lookup: ~40% faster than a
    # single-codon comprehension; unknown codons become 'X' (two at a time,
    # hence the XX default), partial tails handled separately
    get = _CODON_PAIRS.get
    cget = CODON_TABLE.get
    parts = []
    for i in range(0, n - n % 6, 6):
        p = get(s[i:i + 6])
        if p is None:
            # mixed known/unknown pair: fall back to single codons
            parts.append(cget(s[i:i + 3], "X"))
            parts.append(cget(s[i + 3:i + 6], "X"))
        else:
            parts.append(p)
    if n % 6:
        parts.append(cget(s[n - 3:n], "X"))
    return "".join(parts)


def seq3(pep: str) -> str:
    return "".join(AA3.get(a, "Xaa") for a in pep)


_STOP_CODONS = frozenset(("TAA", "TAG", "TGA"))
_STOP_RE = re.compile(r"TAA|TAG|TGA", re.IGNORECASE)


def _find_first_stop(seq: str) -> int:
    """Index of the first whole stop codon in seq, or -1.

    Equivalent to translate(seq).find('*') but returns as soon as a stop is
    found, without building the whole peptide. Unknown/ambiguity codons can
    never be '*' in translate(), so skipping them is safe. Codon-aligned
    scanning via a compiled regex in C beats a Python loop ~4x on long CDS.
    """
    n = len(seq) - len(seq) % 3
    for m in _STOP_RE.finditer(seq[:n]):
        if m.start() % 3 == 0:
            return m.start() // 3
    return -1


# ----------------------------------------------------------------------------------------------- data model


@dataclass
class Exon:
    start: int  # genomic, 1-based inclusive
    end: int


@dataclass
class Transcript:
    enst: str          # with version
    gene: str          # gene symbol
    gene_id: str
    hgnc_id: str
    refseq: str        # NM_/NR_ accession with version
    mane_status: str   # "MANE Select" / "MANE Plus Clinical"
    chrom: str         # chr-prefixed
    strand: int        # 1 / -1
    tx_start: int      # genomic 1-based inclusive
    tx_end: int
    exons: list        # list[Exon], genomic order
    cds_start: int | None  # genomic
    cds_end: int | None
    cdna_len: int = 0
    exon_cdna: list = field(default_factory=list)   # per-exon (cdna_start, cdna_end)
    cdna_coding_start: int | None = None            # cDNA coordinate of CDS start (1-based)
    cdna_coding_end: int | None = None
    introns: list = field(default_factory=list)    # list[(start, end)] genomic
    _intron_ends: list = field(default_factory=list)  # sorted intron ends (bisect)

    def is_coding(self) -> bool:
        return self.cdna_coding_start is not None

    def exon_number(self, idx: int) -> int:
        """Exon index (genomic order) in transcript order (1-based)."""
        return idx + 1 if self.strand == 1 else len(self.exons) - idx

    def genomic_to_cdna(self, pos: int) -> int:
        for i, ex in enumerate(self.exons):
            if ex.start <= pos <= ex.end:
                cs, ce = self.exon_cdna[i]
                return cs + (pos - ex.start) if self.strand == 1 else cs + (ex.end - pos)
        raise ManeError(f"position {pos} not exonic in {self.enst}")

    def cdna_to_genomic(self, cdna: int) -> int:
        for i, (cs, ce) in enumerate(self.exon_cdna):
            if cs <= cdna <= ce:
                ex = self.exons[i]
                return ex.start + (cdna - cs) if self.strand == 1 else ex.end - (cdna - cs)
        raise ManeError(f"cDNA position {cdna} out of range in {self.enst}")

    def find_exon_index(self, pos: int) -> int | None:
        for i, ex in enumerate(self.exons):
            if ex.start <= pos <= ex.end:
                return i
        return None

    def cds_seq_from_fetch(self, fetch) -> str:
        """CDS sequence 5'->3' from a fetch(name, start, end) 0-based function."""
        cache = _tx_cache(fetch, self, "cds")
        if cache[0] is None:
            parts = []
            spans = self.cds_spans()
            if self.strand == -1:
                spans = spans[::-1]
            for s, e in spans:
                parts.append(fetch(s - 1, e) if self.strand == 1 else revcomp(fetch(s - 1, e)))
            cache[0] = "".join(parts)
        return cache[0]

    def cds_spans(self) -> list:
        """CDS as genomic spans (ascending), one per exon."""
        spans = []
        for ex in self.exons:
            s, e = max(ex.start, self.cds_start), min(ex.end, self.cds_end)
            if s <= e:
                spans.append((s, e))
        return spans


def _tx_cache(fetch, t: Transcript, key: str):
    """Per-(fetch, transcript) cache cell for the big reference sequences.

    annotate() passes one fetch closure per genome; annotating thousands of
    variants re-derives the same CDS/cDNA/UTR/reference peptide thousands of
    times. The cache lives on the fetch object (weakly) and on the transcript
    via id() in a plain dict; it is dropped together with the fetch closure.
    Cells are 1-element lists so callers can store None (a cached empty seq).
    """
    per_tx = _TX_CACHES.setdefault(id(fetch), {}).setdefault(id(t), {})
    cell = per_tx.get(key)
    if cell is None:
        cell = per_tx[key] = [None]
    return cell


# fetch-closure identity -> transcript id -> cache name -> [value]
_TX_CACHES: dict = {}


def _clear_tx_caches():
    """Drop memoization state (used by tests and after each CLI run)."""
    _TX_CACHES.clear()


@dataclass
class Annotation:
    gene: str
    hgnc_id: str
    transcript: str
    refseq: str
    mane_status: str
    consequence: list
    hgvsc: str
    hgvsp: str
    protein_start: int | None
    protein_end: int | None
    amino_acids: str
    exon: str
    intron: str
    splice_distance: int | None

    def to_row(self, input_id: str, chrom: str, pos: str, ref: str, alt: str) -> list:
        return [
            input_id, chrom, pos, ref, alt, self.gene, self.hgnc_id, self.transcript,
            self.refseq, self.mane_status, ",".join(self.consequence), self.hgvsc,
            self.hgvsp, "" if self.protein_start is None else str(self.protein_start),
            "" if self.protein_end is None else str(self.protein_end), self.amino_acids,
            self.exon, self.intron,
            "" if self.splice_distance is None else str(self.splice_distance),
        ]


# ----------------------------------------------------------------------------------------------- database


class _CachedTwoBit(TwoBit):
    """TwoBit with cached, str.translate-based decoding for small random fetches.

    The base class decodes every byte with a per-base generator join, which
    dominates the runtime of annotate. Here, contiguous 64 kB blocks are
    decoded once (single str.translate call, C speed) and served from an LRU
    cache. The 4-to-1 packing ratio means a decoded block is 4x larger than
    the raw bytes; N-blocks are handled afterwards like in the base class.
    """

    _DECODE = ["TCAG"[b >> 6] + "TCAG"[(b >> 4) & 3] +
               "TCAG"[(b >> 2) & 3] + "TCAG"[b & 3] for b in range(256)]

    def __init__(self, fpath):
        super().__init__(fpath)
        self._blocks = collections.OrderedDict()  # (name, block_index) -> str

    def fetch(self, name, start, end_pos) -> str:
        with self._lock:
            length, starts, ends, dna = self._seq(name)
            if end_pos <= start or start >= length:
                return ""
            if end_pos > length:
                end_pos = length
            if start < 0:
                start = 0
            span = end_pos - start
            if span <= _BLOCK:
                bi = start // _BLOCK
                if end_pos > (bi + 1) * _BLOCK:
                    bi = None  # crosses a block boundary -> slow path
            else:
                bi = None
            if bi is not None:
                blk = self._blocks.get((name, bi))
                if blk is None:
                    self._f.seek(dna + bi * (_BLOCK // 4))
                    raw = self._f.read(_BLOCK // 4)
                    blk = raw.decode("latin-1").translate(_CachedTwoBit._DECODE)
                    self._blocks[(name, bi)] = blk
                    if len(self._blocks) > _MAX_BLOCKS:
                        self._blocks.popitem(last=False)
                else:
                    self._blocks.move_to_end((name, bi))
                off = start - bi * _BLOCK
                s = blk[off:off + span]
            else:
                # large or boundary-crossing span: assemble from cached blocks
                # (decoding each 4 kB block once, C-speed) so repeated big
                # fetches of the same locus stay cheap
                parts = []
                pos = start
                while pos < end_pos:
                    bi = pos // _BLOCK
                    blk = self._blocks.get((name, bi))
                    if blk is None:
                        self._f.seek(dna + bi * (_BLOCK // 4))
                        raw = self._f.read(_BLOCK // 4)
                        blk = raw.decode("latin-1").translate(_CachedTwoBit._DECODE)
                        self._blocks[(name, bi)] = blk
                        if len(self._blocks) > _MAX_BLOCKS:
                            self._blocks.popitem(last=False)
                    else:
                        self._blocks.move_to_end((name, bi))
                    take = min(_BLOCK - (pos - bi * _BLOCK), end_pos - pos)
                    parts.append(blk[pos - bi * _BLOCK:pos - bi * _BLOCK + take])
                    pos += take
                s = "".join(parts)
        # N-block masking like the base class (must be outside the lock;
        # `starts`/`ends` are cached arrays that are not mutated afterwards)
        i = max(0, bisect.bisect_right(starts, start) - 1)
        while i < len(starts) and starts[i] < end_pos:
            a, b = max(starts[i], start), min(ends[i], end_pos)
            if a < b:
                s = s[:a - start] + "N" * (b - a) + s[b - start:]
            i += 1
        return s


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class ManeDB:
    """Transcript database built from the MANE GFF3 + summary file, with a pickle cache."""

    CACHE_VERSION = 1

    def __init__(self, transcripts: list, by_chrom: dict | None = None):
        self.transcripts = transcripts
        self.by_chrom = by_chrom or {}

    @classmethod
    def load(cls, mane_dir: Path, cache_dir: Path | None = None) -> "ManeDB":
        mane_dir = Path(mane_dir)
        gff = mane_dir / "MANE.GRCh38.v1.5.ensembl_genomic.gff.gz"
        summary = mane_dir / "MANE.GRCh38.v1.5.summary.txt.gz"
        if not gff.exists():
            raise FileNotFoundError(f"MANE GFF not found: {gff}")
        if not summary.exists():
            raise FileNotFoundError(f"MANE summary not found: {summary}")

        sig = {"gff": _sha256_file(gff), "summary": _sha256_file(summary),
               "cache_version": cls.CACHE_VERSION}
        cache_file = None
        if cache_dir is not None:
            cache_dir = Path(cache_dir)
            cache_dir.mkdir(parents=True, exist_ok=True)
            cache_file = cache_dir / f"mane_cache_v{cls.CACHE_VERSION}.pkl"
            if cache_file.exists():
                try:
                    with open(cache_file, "rb") as f:
                        cached = pickle.load(f)
                    if cached.get("sig") == sig:
                        db = cls(cached["transcripts"])
                        db._rebuild_index()
                        return db
                except Exception:
                    pass  # corrupt cache -> rebuild

        db = cls._build(gff, summary)
        db._rebuild_index()
        if cache_file is not None:
            tmp = cache_file.with_suffix(".tmp")
            try:
                with open(tmp, "wb") as f:
                    pickle.dump({"sig": sig, "transcripts": db.transcripts}, f,
                                protocol=pickle.HIGHEST_PROTOCOL)
                os.replace(tmp, cache_file)
            except Exception:
                pass
        return db

    def _rebuild_index(self):
        self.by_chrom = {}
        for t in self.transcripts:
            self.by_chrom.setdefault(t.chrom, []).append(t)
        self._starts = {}
        self._pmax_end = {}
        for c, lst in self.by_chrom.items():
            # sorted by tx_start; _pmax_end[i] = max tx_end among lst[0..i]
            lst.sort(key=lambda t: t.tx_start)
            self._starts[c] = [t.tx_start for t in lst]
            pmax = []
            m = -1
            for t in lst:
                m = max(m, t.tx_end)
                pmax.append(m)
            self._pmax_end[c] = pmax
        if not hasattr(self, "_by_enst_cache"):
            d = {}
            for t in self.transcripts:
                d[t.enst] = t
                d.setdefault(t.enst.split(".")[0], t)
            self._by_enst_cache = d

    @classmethod
    def _build(cls, gff_path: Path, summary_path: Path) -> "ManeDB":
        # ---- summary: enst (no version needed) -> meta
        meta = {}
        with gzip.open(summary_path, "rt", encoding="utf-8", errors="replace") as f:
            header = f.readline().rstrip("\n").split("\t")
            idx = {name: i for i, name in enumerate(header)}
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < len(header):
                    continue
                enst = p[idx["Ensembl_nuc"]]
                meta[enst.split(".")[0]] = {
                    "hgnc_id": p[idx["HGNC_ID"]],
                    "symbol": p[idx["symbol"]],
                    "refseq": p[idx["RefSeq_nuc"]],
                    "status": p[idx["MANE_status"]].replace(" ", "_"),
                    "gene_id": p[idx["Ensembl_Gene"]],
                }

        # ---- GFF
        transcripts = {}
        children = {}  # transcript id -> {"exons": [], "cds": []}
        with gzip.open(gff_path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                ftype, start, end, strand = p[2], int(p[3]), int(p[4]), p[6]
                attrs = _parse_attrs(p[8])
                if ftype == "transcript":
                    tid = attrs["ID"]
                    m = meta.get(tid.split(".")[0])
                    if m is None:
                        continue
                    t = Transcript(
                        enst=tid, gene=m["symbol"], gene_id=m["gene_id"],
                        hgnc_id=m["hgnc_id"], refseq=m["refseq"], mane_status=m["status"],
                        chrom=p[0], strand=1 if strand == "+" else -1,
                        tx_start=start, tx_end=end, exons=[], cds_start=None, cds_end=None,
                    )
                    transcripts[tid] = t
                    children[tid] = {"exons": [], "cds": []}
                elif ftype == "exon":
                    pid = attrs.get("Parent")
                    if pid in children:
                        children[pid]["exons"].append((start, end))
                elif ftype == "CDS":
                    pid = attrs.get("Parent")
                    if pid in children:
                        children[pid]["cds"].append((start, end))

        for tid, t in transcripts.items():
            ch = children[tid]
            t.exons = [Exon(s, e) for s, e in sorted(ch["exons"])]
            if ch["cds"]:
                t.cds_start = min(s for s, _ in ch["cds"])
                t.cds_end = max(e for _, e in ch["cds"])
            _finalize_transcript(t)

        tlist = sorted(transcripts.values(), key=lambda t: (t.chrom, t.tx_start, t.enst))
        return cls(tlist)

    # ------------------------------------------------------------------ queries

    def get(self, enst: str) -> Transcript | None:
        """Look up a transcript by ENST id (with or without version)."""
        if not hasattr(self, "_by_enst_cache"):
            self._rebuild_index()
        return self._by_enst_cache.get(enst) or self._by_enst_cache.get(enst.split(".")[0])

    def find_overlapping(self, chrom: str, start: int, end: int) -> list:
        """Transcripts on chrom overlapping [start, end] (genomic, 1-based inclusive)."""
        lst = self.by_chrom.get(chrom)
        if not lst:
            return []
        starts = self._starts[chrom]
        pmax = self._pmax_end[chrom]
        hi = bisect.bisect_right(starts, end)
        res = []
        for i in range(hi - 1, -1, -1):
            if pmax[i] < start:
                break  # no earlier transcript reaches this far
            if lst[i].tx_end >= start:
                res.append(lst[i])
        res.reverse()
        return res


def _parse_attrs(s: str) -> dict:
    d = {}
    for part in s.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def _finalize_transcript(t: Transcript):
    """Compute cDNA coordinates of exons, coding start/end, intron list."""
    cdna = 0
    t.exon_cdna = [None] * len(t.exons)
    # walk exons in transcript order (5'->3'): genomic order on + strand,
    # reverse genomic order on - strand
    order = range(len(t.exons)) if t.strand == 1 else range(len(t.exons) - 1, -1, -1)
    for i in order:
        ex = t.exons[i]
        t.exon_cdna[i] = (cdna + 1, cdna + ex.end - ex.start + 1)
        cdna += ex.end - ex.start + 1
    t.cdna_len = cdna
    t.introns = [(t.exons[i].end + 1, t.exons[i + 1].start - 1)
                 for i in range(len(t.exons) - 1)]
    t._intron_ends = [ie for _, ie in t.introns]
    if t.cds_start is not None:
        # cdna_coding_start = cDNA coord of the first coding base in transcript order
        if t.strand == 1:
            t.cdna_coding_start = t.genomic_to_cdna(t.cds_start)
            t.cdna_coding_end = t.genomic_to_cdna(t.cds_end)
        else:
            t.cdna_coding_start = t.genomic_to_cdna(t.cds_end)
            t.cdna_coding_end = t.genomic_to_cdna(t.cds_start)


# ----------------------------------------------------------------------------------------------- variant model


@dataclass
class _Variant:
    """Ensembl-style variant: 1-based inclusive genomic start/end, '' for empty allele."""
    chrom: str       # chr-prefixed genome name
    start: int
    end: int
    ref: str          # on + strand, '' means empty (insertion)
    alt: str          # on + strand, '' means empty (deletion)
    vcf_pos: int = 0  # original VCF values for output
    vcf_ref: str = ""
    vcf_alt: str = ""

    @property
    def is_insertion(self) -> bool:
        return not self.ref and self.alt  # pure insertion

    @property
    def is_deletion(self) -> bool:
        return self.ref and not self.alt  # pure deletion

    def class_name(self) -> str:
        if not self.ref and self.alt:
            return "insertion"
        if self.ref and not self.alt:
            return "deletion"
        if len(self.ref) == len(self.alt):
            return "SNP" if len(self.ref) == 1 else "substitution"
        return "delins"

    def allele_length(self) -> int:
        """VEP seq_length: length of the alt allele ('-' -> 0 for pure indels)."""
        if not self.alt:
            return 0
        if not self.ref:
            return len(self.alt)
        return len(self.alt)


def _vcf_to_variant(chrom: str, pos: int, ref: str, alt: str) -> _Variant:
    """VCF (pos, ref, alt) -> Ensembl VF coordinates.

    VCFParser.pm chops the shared first base of an indel; the REST layer
    then fully normalises the allele pair with trim_sequences (left first,
    then right), so a padded indel like GGGGG>GGGGGG arrives at the
    annotation code as a pure insertion -/G. Trimming to empty alleles
    gives the Ensembl insertion convention start = end + 1.
    """
    start = pos
    end = pos + len(ref) - 1
    if len(ref) != len(alt) and ref and alt:
        # shared prefix, then shared suffix (trim_sequences, end_first = 0)
        p = 0
        while p < min(len(ref), len(alt)) and ref[p] == alt[p]:
            p += 1
        s = 0
        while (s < min(len(ref), len(alt)) - p
               and ref[len(ref) - 1 - s] == alt[len(alt) - 1 - s]):
            s += 1
        r, a = ref[p:len(ref) - s], alt[p:len(alt) - s]
        if not r:
            # pure insertion: insertion point between pos+p-1 and pos+p
            ins_end = pos + p - 1
            return _Variant(chrom, ins_end + 1, ins_end, r, a, pos, ref, alt)
        if not a:
            # pure deletion of ref[p:len(ref)-s]
            return _Variant(chrom, pos + p, pos + len(ref) - 1 - s, r, a,
                            pos, ref, alt)
        return _Variant(chrom, pos + p, pos + len(ref) - 1 - s, r, a,
                        pos, ref, alt)
    return _Variant(chrom, start, end, ref, alt, pos, ref, alt)


# ----------------------------------------------------------------------------------------------- helpers


def _overlap(s1: int, e1: int, s2: int, e2: int) -> bool:
    return s1 <= e2 and s2 <= e1


def _intron_of(t: Transcript, pos: int):
    """Intron (start, end) containing genomic pos, or None."""
    for s, e in t.introns:
        if s <= pos <= e:
            return (s, e)
    return None


def _map_to_cdna(t: Transcript, g_pos: int):
    """Genomic position -> (cdna_pos or None, intron tuple or None)."""
    for i, ex in enumerate(t.exons):
        if ex.start <= g_pos <= ex.end:
            return t.genomic_to_cdna(g_pos), None
    intr = _intron_of(t, g_pos)
    if intr:
        return None, intr
    return None, None


def _nearest_exon_boundary(t: Transcript, g_pos: int):
    """(exon_idx, cdna_of_boundary, offset, sign) for an intronic genomic position.

    VEP _get_cDNA_position: distances to previous/next exon in genomic space;
    tie prefers the upstream (lower genomic) boundary when strand >= 0.
    """
    for i, intr in enumerate(t.introns):
        s, e = intr
        if s <= g_pos <= e:
            prev_ex = t.exons[i]
            next_ex = t.exons[i + 1]
            updist = g_pos - prev_ex.end   # +1 into the intron = 1
            downdist = next_ex.start - g_pos
            if updist < downdist or (updist == downdist and t.strand >= 0):
                # closer to the previous exon (genomic)
                if t.strand == 1:
                    return (i, t.exon_cdna[i][1], updist, "+")
                return (i, t.exon_cdna[i][0], updist, "-")
            else:
                if t.strand == 1:
                    return (i + 1, t.exon_cdna[i + 1][0], downdist, "-")
                return (i + 1, t.exon_cdna[i + 1][1], downdist, "+")
    return None


def _cnum_from_cdna(t: Transcript, cdna: int) -> int:
    """cDNA coord -> c. number (UTR negative / * positive), coding transcripts only."""
    sc = t.cdna_coding_start
    ec = t.cdna_coding_end
    if cdna > ec:
        return ec - sc + 1 + (cdna - ec)  # *n as positive beyond stop
    if cdna >= sc:
        return cdna - sc + 1
    return cdna - sc  # negative UTR


def _position_string(t: Transcript, cdna: int, sign: str, off: int) -> str:
    """cDNA position + intron offset -> HGVS position string (c. or n.)."""
    if t.cdna_coding_start is None:
        return f"{cdna}{sign}{off}" if off else str(cdna)
    sc = t.cdna_coding_start
    ec = t.cdna_coding_end
    if cdna > ec:
        return f"*{cdna - ec}{sign}{off}" if off else f"*{cdna - ec}"
    # A variant in the intron following the last stop-codon base is written
    # with the last coding base as anchor (c.<n>+N / c.<n>-N), NOT c.*N —
    # the stop-codon base is a coding base (c.<n>), so the intron offsets
    # from it. Only a 3'UTR base is written c.*N.
    c = cdna - sc + 1 if cdna >= sc else cdna - sc
    return f"{c}{sign}{off}" if off else str(c)


def _offset_str(off: int) -> str:
    return f"+{off}" if off > 0 else str(off)


# ----------------------------------------------------------------------------------------------- 3'-shifting


def _shift_3prime(var: _Variant, t: Transcript, fetch) -> int:
    """VEP _genomic_shift: how far the variant can shift in transcript-3' direction.

    Checked against VEP's hgvs_offset values: for INSERTIONS the Ensembl
    allele_string[1] is the anchor-stripped inserted seq (= var.alt as
    built by _vcf_to_variant), and post_seq starts at the first base AFTER
    var_end — for the insertion marker (end = start-1) that is the ANCHOR
    base position itself (e.g. var.alt GCGCGA vs post GCGCGAG... -> 8;
    var.alt T vs post TTCAGG -> 2). For DELETIONS post starts at
    the first base after the deleted sequence.
    """
    if var.class_name() not in ("insertion", "deletion"):
        return 0
    seq = var.alt if var.class_name() == "insertion" else var.ref
    if not seq:
        return 0
    if t.strand == 1:
        # 3' of transcript = genomic right: compare seq[0] with the next bases
        anchor = var.end + 1  # first base after the deleted seq / insertion point
        post = fetch(anchor - 1, anchor - 1 + MAX_SHIFT)
        shift = 0
        while shift < MAX_SHIFT and post[shift:shift + 1] == seq[0]:
            shift += 1
            seq = seq[1:] + seq[0]
        return shift
    else:
        # 3' of transcript = genomic left: compare last base of seq with preceding bases
        anchor = var.start - 1  # last base before the deleted seq / insertion point
        pre = fetch(max(0, anchor - MAX_SHIFT), anchor)
        shift = 0
        while shift < MAX_SHIFT and pre[len(pre) - 1 - shift:len(pre) - shift] == seq[-1]:
            shift += 1
            seq = seq[-1] + seq[:-1]
        return shift


def _shifted(var: _Variant, shift: int, strand: int):
    """Shifted genomic coordinates (VEP shift_hash start/end)."""
    if strand == 1:
        return var.start + shift, var.end + shift
    return var.start - shift, var.end - shift


# ----------------------------------------------------------------------------------------------- HGVS c.


def _slice_pos(t: Transcript, g: int) -> int:
    """Genomic -> transcript-slice coordinate (1-based, transcript orientation)."""
    if t.strand == 1:
        return g - t.tx_start + 1
    return t.tx_end - g + 1


def _slice_to_genomic(t: Transcript, sp: int) -> int:
    if t.strand == 1:
        return t.tx_start + sp - 1
    return t.tx_end - sp + 1


def _cdna_position_of_slice(t: Transcript, sp: int) -> tuple:
    """Slice position -> (position_string, cdna, sign, off) for c./n. numbering."""
    g = _slice_to_genomic(t, sp)
    cdna, intr = _map_to_cdna(t, g)
    if cdna is not None and intr is None:
        return (_position_string(t, cdna, "", 0), cdna, "", 0)
    if intr is not None:
        nb = _nearest_exon_boundary(t, g)
        if nb is None:
            raise ManeError("no boundary")
        exon_i, cdna_boundary, off, sign = nb
        return (_position_string(t, cdna_boundary, sign, off), cdna_boundary, sign, off)
    # outside the transcript: upstream/downstream positions relative to first/last coding
    # base; VEP leaves hgvsc empty for such variants -> return marker
    return (None, None, "", 0)


def _hgvs_notation(t: Transcript, var: _Variant, fetch, shift: int):
    """VEP hgvs_variant_notation + _clip_alleles in slice coordinates.

    Returns (type, start_str, end_str, ref, alt) or None for reference alleles.
    """
    strand = t.strand
    slice_len = t.tx_end - t.tx_start + 1

    # VEP _var2transcript_slice_coords: slice coords from the UNSHIFTED vf
    # coords, clamped to the transcript boundaries; the shift offset is
    # added to the slice coords afterwards
    if strand == 1:
        us, ue = var.start - t.tx_start + 1, var.end - t.tx_start + 1
    else:
        us, ue = t.tx_end - var.end + 1, t.tx_end - var.start + 1

    # entirely outside the transcript slice
    if (us < 1 and ue < 1) or (us > slice_len and ue > slice_len):
        return None

    # clamp to the transcript boundaries
    us = min(max(us, 1), slice_len)
    ue = min(max(ue, 1), slice_len)

    ts, te = us + shift, ue + shift

    alt_ts = var.alt if strand == 1 else revcomp(var.alt)
    # VEP uses the ROTATED allele (shift_hash hgvs_allele_string) for the
    # HGVS notation: each shift step rotates the allele one base left
    # (transcript orientation, both strands)
    if shift and alt_ts:
        k = shift % len(alt_ts)
        alt_ts = alt_ts[k:] + alt_ts[:k]

    def slice_range(p1: int, p2: int) -> str:
        """Reference bases of 1-based slice positions p1..p2 (transcript
        orientation), emulating Perl substr on the transcript slice string:
        truncated at the slice boundaries."""
        if p2 < p1 or p1 < 1 or p1 > slice_len:
            return ""
        p2 = min(p2, slice_len)
        n = p2 - p1 + 1
        if strand == 1:
            g1 = t.tx_start + p1 - 1
            return fetch(g1 - 1, g1 - 1 + n)
        g1 = t.tx_end - p2 + 1
        return revcomp(fetch(g1 - 1, g1 - 1 + n))

    # VEP hgvs_transcript guard: shifted end must stay within the slice
    if te > slice_len or te < 1:
        return None

    # reference allele in slice coords (transcript orientation); a pure
    # insertion has slice_start = slice_end + 1, i.e. ref_length = 0
    ref_allele = "" if var.is_insertion else slice_range(ts, te)
    ref_start, ref_end = ts, te

    if ref_allele == alt_ts:
        return None  # reference allele

    # --- hgvs_variant_notation (Sequence.pm)
    if not alt_ts:
        not_type = "del"
        hstart, hend = ref_start, ref_end
    elif not ref_allele:
        # insertion: ref_length 0. lookup direction 1 first: Perl
        # substr($ref_sequence, $ref_end, $alt_length) = 0-based index
        # ref_end, i.e. 1-based slice positions ref_end+1..ref_end+alt_len
        if slice_range(ref_end + 1, ref_end + len(alt_ts)) == alt_ts:
            not_type = "dup"
            hstart, hend = ref_start, ref_start + len(alt_ts) - 1
        elif ref_end - len(alt_ts) >= 0 and slice_range(ref_end - len(alt_ts) + 1, ref_end) == alt_ts:
            # direction -1: Perl substr($ref_sequence, $ref_end-$alt_len,
            # $alt_len) = 1-based slice positions ref_end-alt_len+1..ref_end
            # (a negative offset counts from the string end and can never
            # match the full alt allele)
            not_type = "dup"
            hstart, hend = ref_end - len(alt_ts) + 1, ref_end
        else:
            not_type = "ins"
            hstart, hend = ref_end, ref_start  # swapped
    elif len(ref_allele) == len(alt_ts):
        if len(ref_allele) == 1:
            not_type = ">"
        elif alt_ts == revcomp(ref_allele):
            not_type = "inv"
        else:
            not_type = "delins"
        hstart, hend = ref_start, ref_end
    else:
        not_type = "delins"
        hstart, hend = ref_start, ref_end

    # --- _clip_alleles (skip for dup) — TranscriptVariationAllele.pm version:
    # resets the type only; it does NOT swap start/end for insertions
    if not_type != "dup":
        preseq = ""
        while ref_allele and alt_ts and ref_allele[0] == alt_ts[0]:
            preseq += ref_allele[0]
            ref_allele, alt_ts = ref_allele[1:], alt_ts[1:]
            hstart += 1
        while ref_allele and alt_ts and ref_allele[-1] == alt_ts[-1]:
            ref_allele, alt_ts = ref_allele[:-1], alt_ts[:-1]
            hend -= 1
        if not ref_allele and not alt_ts:
            return None
        if not ref_allele and alt_ts:
            # reset as dup not delins: alt is a suffix of the preseq
            # (preseq is empty for pure insertions, so this only fires
            # when clipping emptied the ref allele)
            if preseq and preseq[-len(alt_ts):] == alt_ts:
                not_type = "dup"
                hstart -= len(alt_ts)
            else:
                not_type = "ins"
        elif ref_allele and not alt_ts:
            not_type = "del"
        elif ref_allele and alt_ts:
            if len(ref_allele) == 1 and len(alt_ts) == 1:
                not_type = ">"
            else:
                not_type = "delins"

    # --- positions to c./n. strings
    start_str, start_cdna, s_sign, s_off = _cdna_position_of_slice(t, hstart)
    if start_str is None:
        return None  # variant outside the transcript (upstream/downstream)
    if hend == hstart:
        end_str, end_cdna, e_sign, e_off = start_str, start_cdna, s_sign, s_off
    else:
        end_str, end_cdna, e_sign, e_off = _cdna_position_of_slice(t, hend)
        if end_str is None:
            return None
    return (not_type, start_str, end_str, ref_allele, alt_ts,
            (hstart, hend), (start_cdna, s_sign, s_off), (end_cdna, e_sign, e_off))


def _format_hgvs_c(t: Transcript, not_type, start_str, end_str, ref, alt) -> str:
    """Format HGVS c./n. string from notation components."""
    number = "c" if t.cdna_coding_start is not None else "n"
    if not_type == ">":
        return f"{number}.{start_str}{ref}>{alt}"
    if start_str == end_str:
        coords = start_str
    else:
        coords = f"{start_str}_{end_str}"
    if not_type == "delins":
        return f"{number}.{coords}delins{alt}"
    if not_type == "ins":
        return f"{number}.{coords}ins{alt}"
    return f"{number}.{coords}{not_type}"


def _build_hgvsc(t: Transcript, var: _Variant, fetch, shift: int) -> str:
    n = _hgvs_notation(t, var, fetch, shift)
    if n is None:
        return ""
    not_type, start_str, end_str, ref, alt = n[:5]
    return _format_hgvs_c(t, not_type, start_str, end_str, ref, alt)


# ----------------------------------------------------------------------------------------------- consequences


def _intron_effects(t: Transcript, var: _Variant, shift: int) -> set:
    """BaseTranscriptVariationAllele::_intron_effects over all introns.

    Returns internal effect names: intronic, polypyrimidine_splice_site (+_reverse
    folded into strand handling by the caller), start_splice_site, end_splice_site,
    fifth_base_splice_site, donor_region_splice_site, splice_region.
    """
    effects = set()
    strand = t.strand
    # VEP (TranscriptVariation.pm new(): $self->{shifted} = defined(-no_shift)
    # && !-no_shift) does NOT shift by default → consequence calculation
    # runs on UNSHIFTED vf coords (r_start/r_end = var.start/var.end).
    # The 'intronic' key additionally checks the unshifted coords in VEP's
    # shift-world; with no shift applied both coincide.
    #
    # DIFFERING REGIONS (VariationFeatureOverlapAllele.pm _get_differing
    # regions): for MNV delins (ref>1 AND alt>1) VEP XORs the two allele
    # strings — Perl string XOR PADS the shorter operand with NUL bytes so
    # the result has the LONGER length and every position where the padded
    # strings differ (incl. the longer allele's tail) is nonzero. pos() on
    # the zero-width lookahead regex is 0-BASED. Region = {s: first_diff,
    # e: last_diff} as offsets onto vf_start. For all other variants the
    # region is {s:0, e:ref_length-1}.
    # Example: a 5bp delins whose −strand revcomp'd alleles
    # TTCCG/ACAGCTTCAAT differ at every 0-based pos 0..10 → r =
    # vf_start..vf_start+10 → reaches into intron (splice acceptor + intronic).
    if len(var.ref) > 1 and len(var.alt) > 1 and var.ref and var.alt:
        # transcript-oriented allele strings
        al1 = var.ref if strand == 1 else revcomp(var.ref)
        al2 = var.alt if strand == 1 else revcomp(var.alt)
        n = max(len(al1), len(al2))
        # per-position XOR with NUL padding: position i differs iff
        # i >= len(shorter) or chars at i differ
        diff_positions = [
            i for i in range(n)
            if i >= len(al1) or i >= len(al2) or al1[i] != al2[i]
        ]
        if diff_positions:
            # join into contiguous regions; VEP iterates all regions but
            # intron trees fetch by min/max — using the full span keeps the
            # same intron candidates
            r_start, r_end = var.start + diff_positions[0], var.start + diff_positions[-1]
        else:
            r_start, r_end = var.start, var.end
        # XOR truncates to the shorter allele: the longer allele's tail is
        # NOT part of any region — VEP adds no region for it.
    else:
        r_start, r_end = var.start, var.end
    u_start, u_end = var.start, var.end
    insertion = var.is_insertion

    # candidate introns: all effect windows touch at most [is_-3, ie_+3],
    # so only introns with ie_ >= min(r_start,u_start)-3 and is_ <= max(r_end,u_end)+3
    # can contribute. Intron starts and ends are both ascending (exons sorted,
    # no nesting), so bisect on the end list finds the first candidate.
    introns = t.introns
    if introns:
        lo = min(r_start, u_start) - 3
        hi = max(r_end, u_end) + 3
        ends = getattr(t, "_intron_ends", None) or [ie for _, ie in introns]
        i0 = bisect.bisect_left(ends, lo)
        introns = [iv for iv in introns[i0:] if iv[0] <= hi]

    for is_, ie_ in introns:
        def ov(s1, e1, s2, e2):
            return _overlap(s1, e1, s2, e2)

        intronic = ov(r_start, r_end, is_ + 2, ie_ - 2) or \
            (insertion and (r_start == is_ + 2 or r_end == ie_ - 2))
        intronic_u = ov(u_start, u_end, is_ + 2, ie_ - 2) or \
            (insertion and (u_start == is_ + 2 or u_end == ie_ - 2))
        if intronic or intronic_u:
            effects.add("intronic")

        # polypyrimidine tract: GENOMIC keys (VEP): polypyrimidine_splice_site
        # = ie_-16..ie_-2; _reverse = is_+2..is_+16. SO-term selection is
        # strand-dependent (VariationEffect.pm splice_polypyrimidine_tract_variant).
        # VEP normalizes (start, end) = sorted r_start/r_end BEFORE the
        # polyT checks — the insertion marker r_start = r_end+1 must be
        # swapped first (minus-strand insertion at is_+2).
        zs, ze = (r_start, r_end) if r_start <= r_end else (r_end, r_start)
        if ov(zs, ze, ie_ - 16, ie_ - 2) or ov(u_start, u_end, ie_ - 16, ie_ - 2):
            effects.add("polypyrimidine_splice_site")
        if ov(zs, ze, is_ + 2, is_ + 16) or ov(u_start, u_end, is_ + 2, is_ + 16):
            effects.add("polypyrimidine_splice_site_reverse")

        # splice sites: VEP keys are GENOMIC (intron start/end) and the
        # strand-dependent donor/acceptor translation happens at SO-term level
        # (VariationEffect.pm donor_splice_site = strand==1 ? start : end)
        if ov(r_start, r_end, is_, is_ + 1) or ov(u_start, u_end, is_, is_ + 1):
            effects.add("start_splice_site")
        if ov(r_start, r_end, ie_ - 1, ie_) or ov(u_start, u_end, ie_ - 1, ie_):
            effects.add("end_splice_site")
        # 5th base of donor site and donor region: genomic intron-start side
        f5_lo = is_ + 4
        dr_lo, dr_hi = is_ + 2, is_ + 5
        if ov(r_start, r_end, f5_lo, f5_lo) or ov(u_start, u_end, f5_lo, f5_lo):
            effects.add("fifth_base_splice_site")
        if ov(r_start, r_end, dr_lo, dr_hi) or ov(u_start, u_end, dr_lo, dr_hi):
            effects.add("donor_region_splice_site")
        # reverse-side keys (genomic intron-end side; donor on - strand)
        f5r_lo = ie_ - 4
        drr_lo, drr_hi = ie_ - 5, ie_ - 2
        if ov(r_start, r_end, f5r_lo, f5r_lo) or ov(u_start, u_end, f5r_lo, f5r_lo):
            effects.add("fifth_base_splice_site_reverse")
        if ov(r_start, r_end, drr_lo, drr_hi) or ov(u_start, u_end, drr_lo, drr_hi):
            effects.add("donor_region_splice_site_reverse")

        # splice_region: VEP splice_region predicate suppresses on the
        # STRAND-DEPENDENT donor-side keys: donor_splice_site (strand==1 ?
        # start_splice_site : end_splice_site), splice_donor_5th_base
        # (fifth_base or fifth_base_reverse — DONOR side only),
        # splice_donor_region (donor_region or donor_region_reverse — donor
        # side only), plus acceptor/essential sites (the other splice-site
        # key). polypyrimidine is NOT a suppressor: VEP reports polyT and
        # splice_region together (e.g. a 1bp dup at c.N-3). A variant at
        # ie_-4 (fifth_base_reverse on + strand, inside polyT region) must
        # NOT suppress splice_region.
        supp = ["start_splice_site", "end_splice_site"]
        supp += ["fifth_base_splice_site", "donor_region_splice_site"] if strand == 1 \
            else ["fifth_base_splice_site_reverse", "donor_region_splice_site_reverse"]
        if not any(s in effects for s in supp):
            sr = _intron_overlap(r_start, r_end, is_, ie_, insertion) or \
                 _intron_overlap(u_start, u_end, is_, ie_, insertion)
            if sr:
                effects.add("splice_region")
    return effects


def _intron_overlap(vs: int, ve: int, is_: int, ie_: int, insertion: bool) -> bool:
    """VariationEffect.pm _intron_overlap."""
    return _overlap(vs, ve, is_ + 2, is_ + 7) or _overlap(vs, ve, ie_ - 7, ie_ - 2) or \
        _overlap(vs, ve, is_ - 3, is_ - 1) or _overlap(vs, ve, ie_ + 1, ie_ + 3) or \
        (insertion and (vs == is_ or ve == ie_ or vs == is_ + 2 or ve == ie_ - 2))


_SO_ORDER = [
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "transcript_amplification", "inframe_insertion", "inframe_deletion",
    "missense_variant", "protein_altering_variant", "splice_region_variant",
    "splice_donor_5th_base_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant",
    "start_retained_variant", "stop_retained_variant", "synonymous_variant",
    "coding_sequence_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant", "intron_variant",
    "non_coding_transcript_variant", "upstream_gene_variant",
    "downstream_gene_variant", "no_mane_transcript",
]


def _order_so_terms(terms: set) -> list:
    known = [t for t in _SO_ORDER if t in terms]
    extra = sorted(terms - set(_SO_ORDER))
    return known + extra


def _insertion_in_exon(t: Transcript, var: _Variant) -> bool:
    """Insertion point (between g-1 and g) strictly inside an exon."""
    return any(ex.start < var.start <= ex.end for ex in t.exons)


def _insertion_in_intron(t: Transcript, var: _Variant) -> bool:
    return any(s < var.start <= e for s, e in t.introns)


def _overlaps_exon(t: Transcript, gs: int, ge: int) -> bool:
    return any(_overlap(gs, ge, ex.start, ex.end) for ex in t.exons)


def _overlaps_cds(t: Transcript, gs: int, ge: int) -> bool:
    """Overlap with the exonic parts of the CDS (VEP: within_cds)."""
    if t.cds_start is None:
        return False
    return any(_overlap(gs, ge, s, e) for s, e in t.cds_spans())


def _overlaps_start_codon_cdna(t: Transcript, cdna_s, cdna_e) -> bool:
    if t.cdna_coding_start is None or cdna_s is None or cdna_e is None:
        return False
    return _overlap(cdna_s, cdna_e, t.cdna_coding_start, t.cdna_coding_start + 2)


def _overlaps_stop_codon_cdna(t: Transcript, cdna_s, cdna_e) -> bool:
    if t.cdna_coding_end is None or cdna_s is None or cdna_e is None:
        return False
    return _overlap(cdna_s, cdna_e, t.cdna_coding_end - 2, t.cdna_coding_end)


def _overlaps_stop_codon(t: Transcript, var: _Variant, cil: bool) -> bool:
    """VEP _overlaps_stop_codon and, with cil (consider insertion length), _overlaps_stop_codon_cil.
    Without cil an insertion (start = end + 1) counts when it lies between two bases of the stop
    codon."""
    if t.cds_start is None:
        return False
    v_start, v_end = var.start, var.end
    if var.is_insertion and cil:
        ins_len = len(var.alt)
        if t.strand == 1:
            v_start = v_start + ins_len
        else:
            v_start = v_start - ins_len
    if t.strand == 1:
        t_lo, t_hi = t.cds_end - 2, t.cds_end
    else:
        t_lo, t_hi = t.cds_start, t.cds_start + 2
    return _overlap(v_start, v_end, t_lo, t_hi)


def _before_coding(t: Transcript, var: _Variant, shift: int) -> bool:
    """Genomically before the coding region (VEP _before_coding; strand-agnostic
    in genomic coordinates: overlap with tx_start..cds_start-1)."""
    if t.cds_start is None:
        return False
    bvf_s, bvf_e = var.start, var.end
    # special case: insertion just before the CDS start (VEP: bvf_s == bvf_e+1
    # and bvf_s == cds_s); Ensembl insertion start = end+1
    if var.is_insertion and bvf_s == t.cds_start:
        return True
    return _overlap(bvf_s, bvf_e, t.tx_start, t.cds_start - 1)


def _after_coding(t: Transcript, var: _Variant, shift: int) -> bool:
    """Genomically after the coding region (VEP _after_coding: overlap with
    cds_end+1..tx_end)."""
    if t.cds_start is None:
        return False
    bvf_s, bvf_e = var.start, var.end
    if var.is_insertion and bvf_e == t.cds_end:
        return True
    return _overlap(bvf_s, bvf_e, t.cds_end + 1, t.tx_end)


def _within_5utr(t: Transcript, var: _Variant, cdna_s, cdna_e) -> bool:
    # VEP within_5_prime_utr = five_prime_of_coding AND within_cdna, where
    # within_cdna requires EXONIC cdna coords (mapper Coordinate objects) —
    # an intronic insertion (the c.-79+2dup pattern) has no cdna coords → no
    # 5'UTR term even though it lies before the CDS.
    if t.cds_start is None:
        return False
    five_prime = _before_coding(t, var, 0) if t.strand == 1 else _after_coding(t, var, 0)
    within_cdna = (cdna_s is not None or cdna_e is not None)
    return five_prime and within_cdna


def _within_3utr(t: Transcript, var: _Variant, cdna_s, cdna_e) -> bool:
    if t.cds_start is None:
        return False
    three_prime = _after_coding(t, var, 0) if t.strand == 1 else _before_coding(t, var, 0)
    within_cdna = (cdna_s is not None or cdna_e is not None)
    return three_prime and within_cdna


def _snp_start_altered(t: Transcript, var: _Variant, fetch) -> bool:
    """SNP in start codon: is the new codon not ATG?"""
    cds = t.cds_seq_from_fetch(fetch)
    cdna_s, cdna_e = _cdna_coords(t, var, 0)
    if cdna_s is None:
        return False
    cds_pos = _to_cds_coord(t, cdna_s)
    if cds_pos is None or cds_pos < 1 or cds_pos > 3:
        return False
    new_base = var.alt if t.strand == 1 else revcomp(var.alt)
    # ATG can arise from another start codon (CTG>ATG): start retained
    new_codon = cds[:cds_pos - 1] + new_base + cds[cds_pos:3]
    return new_codon.upper() != "ATG"


def _inv_start_altered(t: Transcript, var: _Variant, fetch) -> bool:
    """VEP _inv_start_altered: codon at the FIXED start position in the
    edited 5'UTR+CDS is no longer ATG. Also fires for a frameshift
    del/dup at c.1 that re-forms ATG shifted by one (still start_lost
    together with start_retained_variant)."""
    cdna_s, cdna_e = _cdna_coords(t, var, 0)
    if cdna_s is None or cdna_e is None:
        return False
    utr_len = t.cdna_coding_start - 1 if t.cdna_coding_start else 0
    if not utr_len:
        return False
    full_cdna = _full_cdna_seq(t, fetch)
    translateable = t.cds_seq_from_fetch(fetch)
    feature_seq = var.alt if t.strand == 1 else revcomp(var.alt)
    feature_seq = "" if feature_seq == "-" else feature_seq
    lo = cdna_s - 1
    n = cdna_e - cdna_s + 1
    if n < 0:
        n = 0
    utr_and_translateable = full_cdna[:utr_len + len(translateable)]
    if cdna_e > len(utr_and_translateable):
        return False
    edited = utr_and_translateable[:lo] + feature_seq + utr_and_translateable[lo + n:]
    new_sc = edited[utr_len:utr_len + 3]
    return new_sc != "ATG"


def _peptide_start_lost(ref_pep, alt_pep, tl_s) -> bool:
    """VEP start_lost peptide path: translation_start == 1 and the alt
    peptide neither ends nor starts with the reference peptide."""
    if tl_s != 1 or not ref_pep or alt_pep is None or alt_pep == "X":
        return False
    return not alt_pep.endswith(ref_pep) and not alt_pep.startswith(ref_pep)


def _ins_del_start_altered(t: Transcript, var: _Variant, fetch) -> bool:
    """VEP _ins_del_start_altered: is the indel NOT equivalent to an indel
    entirely inside the 5'UTR?

    Mirrors VariationEffect.pm: edit 5'UTR+CDS at the cdna coords with the
    feature sequence; retained (returns False) when the edited sequence
    still ends with the whole CDS as suffix — i.e. the indel is equivalent
    to one entirely inside the 5'UTR and the coding sequence is intact.
    This is NOT a codon-at-fixed-start check: an indel at c.1 that shifts
    an identical base in from the 5'UTR (c.1del with c.-1 the same base,
    c.1dup) keeps the CDS suffix and counts as retained.
    """
    cdna_s, cdna_e = _cdna_coords(t, var, 0)
    if cdna_s is None or cdna_e is None:
        return False
    utr_len = t.cdna_coding_start - 1 if t.cdna_coding_start else 0
    full_cdna = _full_cdna_seq(t, fetch)
    translateable = t.cds_seq_from_fetch(fetch)
    # feature sequence in transcript orientation; '' for a pure deletion
    feature_seq = var.alt if t.strand == 1 else revcomp(var.alt)
    feature_seq = "" if feature_seq == "-" else feature_seq
    # replacement window: insertions have cdna_s == cdna_e + 1 (marker),
    # giving a zero-length window — an insertion at that point
    lo = cdna_s - 1
    n = cdna_e - cdna_s + 1
    if n < 0:
        n = 0
    utr_and_translateable = full_cdna[:utr_len + len(translateable)]
    edited = utr_and_translateable[:lo] + feature_seq + utr_and_translateable[lo + n:]
    # early exit: UTR unchanged and the codon at the start position is ATG
    if utr_len:
        new_utr = edited[:utr_len]
        new_sc = edited[utr_len:utr_len + 3]
        if new_utr == utr_and_translateable[:utr_len] and new_sc == "ATG":
            return False
    # sequence shorter, we know it has been altered
    if len(edited) < len(translateable):
        return True
    # does the edited sequence still end with the entire CDS?
    return translateable != edited[-len(translateable):]


def _full_cdna_seq(t: Transcript, fetch) -> str:
    # exons in genomic order; on - strand each part is revcomp'd, so reverse the
    # part order to get transcript (5'->3') orientation
    cache = _tx_cache(fetch, t, "cdna")
    if cache[0] is None:
        parts = []
        for ex in t.exons:
            parts.append(fetch(ex.start - 1, ex.end) if t.strand == 1
                         else revcomp(fetch(ex.start - 1, ex.end)))
        if t.strand == -1:
            parts.reverse()
        cache[0] = "".join(parts)
    return cache[0]


def _cdna_coords(t: Transcript, var: _Variant, shift: int):
    """(cdna_start, cdna_end) of the variant, Ensembl mapper style.

    For insertions (start == end+1): cdna_start = cdna of the right base,
    cdna_end = cdna of the left base; if both in the same exon: start = end + 1.
    """
    # NOTE: the shift is NOT applied here. VEP displays cdna/cds/protein
    # coords from the UNSHIFTED variant (hgvs_offset is reported
    # separately); only the HGVS strings use shifted positions.

    def one(g):
        cdna, intr = _map_to_cdna(t, g)
        return cdna

    if var.is_insertion:
        left = var.start - 1
        right = var.start
        lc = one(left)   # cdna of genomic-left flanking base
        rc = one(right)  # cdna of genomic-right flanking base
        # transcript-orientation flankings: lt = transcript-left base,
        # rt = transcript-right base (strand-aware)
        if t.strand == 1:
            lt, rt = lc, rc
        else:
            lt, rt = rc, lc
        if lt is not None and rt is not None and rt == lt + 1:
            return (rt, lt)  # start = end+1 -> insertion marker
        # at an exon/intron junction the Ensembl mapper (map_insert,
        # 2-coordinate branch) keeps ONLY the exon-side coordinate as an
        # inverted marker one base INSIDE the exon on the intron side:
        # the insertion point sits exactly at the exon boundary, so the
        # exon-side flanking base doubles as the marker's other end. This
        # differs from an insertion beyond a transcript end (both flanks
        # outside, no intron adjacent): that keeps (None, lt)/(rt, None).
        if lt is not None and rt is None:
            if _intron_of(t, right if t.strand == 1 else left):
                return (lt + 1, lt)  # insertion at the exon's 3' end
            return (None, lt)  # beyond the transcript end
        if rt is not None and lt is None:
            if _intron_of(t, left if t.strand == 1 else right):
                return (rt, rt - 1)  # insertion at the exon's 5' end
            return (rt, None)  # beyond the transcript end
        if lt is not None and rt is not None:
            # flankings in different exons (insertion at splice junction)
            return (rt, lt)
        return (None, None)
    # Ensembl mapper semantics: cdna_start/cdna_end are in TRANSCRIPT
    # orientation (cdna_start <= cdna_end); each endpoint maps
    # independently and an intronic endpoint becomes a Gap (undef). Map the
    # transcript-first endpoint from the genomic-first endpoint of the
    # range: on +strand that's var.start/var.end; on −strand it's mirrored
    # (minus-strand 13bp del spanning exon end: cdna_start=Gap,
    # cdna_end=495 → cds_end 425 → protein_end 142).
    if t.strand == 1:
        cs = one(var.start)
        ce = one(var.end)
    else:
        cs = one(var.end)
        ce = one(var.start)
    # Ensembl mapper returns cdna_start <= cdna_end (sorted)
    if cs is not None and ce is not None and cs > ce:
        cs, ce = ce, cs
    return (cs, ce)


def _to_cds_coord(t: Transcript, cdna: int | None):
    if cdna is None or t.cdna_coding_start is None:
        return None
    if cdna < t.cdna_coding_start or cdna > t.cdna_coding_end:
        return None
    return cdna - t.cdna_coding_start + 1


# ----------------------------------------------------------------------------------------------- peptides


def _alt_cds_seq(t: Transcript, var: _Variant, fetch, shift: int,
                rotate_allele: bool = False) -> str | None:
    """VEP _get_alternate_cds: edited cDNA from CDS start, 3'UTR appended,
    incomplete final codon trimmed.

    VEP builds this from the SHIFTED cds coordinates (cds_start/end called
    with strand*shift_length): upstream = ref_cds[:cds_start-1],
    downstream = ref_cds[cds_end:], alt = upstream + alt_allele +
    downstream, trimmed to a whole-codon multiple, 3'UTR appended.
    Returns None if either shifted cds coordinate is undef (Gap), matching
    VEP `return undef unless defined(...)`, which yields NO hgvsp (e.g.
    intronic indels after 3'-shift).
    """
    if shift:
        sv = _shifted_variant(var, shift, t.strand)
    else:
        sv = var
    cdna_s, cdna_e = _cdna_coords(t, sv, 0)
    if t.cdna_coding_start is None:
        # non-coding: fall back to genomic edit (no CDS to anchor on)
        return _edit_genomic_and_splice(t, var, shift, fetch)
    cds_s = _to_cds_coord(t, cdna_s) if cdna_s is not None else None
    cds_e = _to_cds_coord(t, cdna_e) if cdna_e is not None else None
    # VEP insertion marker semantics: mapper returns cds_start = cds_end+1
    if not var.is_insertion and cds_s is None and cdna_s is not None and \
            cdna_s < t.cdna_coding_start:
        pass  # variant starts before CDS: upstream empty, handled below
    if cds_s is None or cds_e is None:
        # shifted coords fall in a Gap (intron or UTR): try the UNSHIFTED
        # coords (VEP cds_coords retries with vf->{start},vf->{end} when
        # shifted coords are a Gap but shifted_flag is set)
        cu_s, cu_e = _cdna_coords(t, var, 0)
        cdsu_s = _to_cds_coord(t, cu_s) if cu_s is not None else None
        cdsu_e = _to_cds_coord(t, cu_e) if cu_e is not None else None
        if cdsu_s is None or cdsu_e is None:
            # insertions may legitimately have one flank outside the CDS
            # (marker start=end+1); only bail if BOTH ends are outside
            if var.is_insertion and (cdsu_s is None) != (cdsu_e is None):
                pass
            elif not var.is_insertion and (cds_s is None or cds_e is None):
                return None
            else:
                return None
        cds_s, cds_e = cdsu_s, cdsu_e
    # deletion spanning out of the CDS (into UTR): clamp via the unshifted
    # mapper semantics — VEP genomic2cds returns Gap for UTR, so a fully
    # CDS-internal deletion keeps both coords; a UTR-spanning one returns
    # undef upstream (no hgvsp). Keep the existing behaviour of clamping
    # only for insertions.
    if var.is_insertion:
        if cds_s is None or cds_e is None:
            # one flank outside CDS: clamp to the CDS boundary
            if cds_s is None and cds_e is not None:
                cds_s = 1 if cdna_s is not None and cdna_s <= t.cdna_coding_start else cds_s
            if cds_s is None:
                cds_s = 1
            if cds_e is None:
                cds_e = t.cdna_coding_end - t.cdna_coding_start + 1
        # VEP mapper insertion marker: cds_start = cds_end + 1 kept as is
        # (upstream = ref_cds[:cds_s-1] ends before the insertion point,
        #  downstream = ref_cds[cds_e:] starts after it; with marker
        #  cds_s = cds_e+1 both slices meet exactly at the insertion point)
        # NO swap here: upstream[:cds_s-1] with cds_s=cds_e+1 already
        # includes base cds_e; downstream[cds_e:] starts at cds_e+1.
    elif cds_s is None or cds_e is None:
        return None
    ref_cds = t.cds_seq_from_fetch(fetch)
    upstream = ref_cds[:cds_s - 1]
    downstream = ref_cds[cds_e:]
    # VEP _get_alternate_cds: alt allele is variation_feature_seq with '-'
    # removed, REVERSE_COMPed if the vf strand differs from the transcript
    # strand (VCF input is always vf strand +1)
    alt_allele = var.alt if var.alt else ""
    alt_allele = revcomp(alt_allele) if t.strand == -1 else alt_allele
    # VEP shift_feature_seqs (TVA.pm:1336): when a shift was applied, the
    # allele seq is ROTATED by shift_length (5'->3' move: first char goes to
    # the end, one step per shift; on minus strand rotate by
    # seq_length - shift_length steps). Without this the shifted insertion
    # carries the wrong bases (rotating a 35bp dup allele past its own
    # length reproduced the exact ref dup region, giving fs Ter51 instead
    # of Ter7).
    # NOTE: VEP only rotates inside hgvs_protein (shift_feature_seqs);
    # consequence/codon-window code paths see the UNROTATED allele at the
    # UNSHIFTED position (VEP amino_acids like T/TFMHQECEAIVQX for a 35bp dup).
    if shift and alt_allele and rotate_allele:
        # Perl loop count: `shift` on + strand, len-shift on - strand,
        # applied to the VF-STRAND seq; the codon window then uses
        # feature_seq = revcomp(vf_seq) on minus-strand transcripts, and
        # revcomp(x rotated left by r) = (revcomp x) rotated left by
        # (len - r). Net effect on the transcript-strand allele here:
        #   + strand: rotate left by shift (the Perl for-loop runs shift
        #     times even when shift exceeds the allele length — wrap).
        #   - strand: rotate left by shift when shift < len; when
        #     shift > len the Perl loop bound (len - shift) is NEGATIVE
        #     so the loop never runs and the vf seq stays UNROTATED
        #     (no wrap — checked against VEP on a shifted dup with
        #     shift 4 > allele len 3).
        if t.strand == 1:
            rot = shift % len(alt_allele)
        else:
            rot = shift if shift < len(alt_allele) else 0
        alt_allele = alt_allele[rot:] + alt_allele[:rot]
    alt_seq = upstream + alt_allele + downstream
    if not alt_seq:
        return None
    # VEP _trim_incomplete_codon has a BUG: `return $seq if $full_length =
    # $keep_length;` is an ASSIGNMENT, always truthy — the incomplete final
    # codon is NEVER trimmed. Replicate that (an untrimmed 1183bp alt
    # CDS + 3'UTR gives the correct extTer112 reading frame; trimming would
    # shift the UTR frame and give extTer36).
    # append the 3'UTR so stop-loss/extension stops can be found
    utr3 = _three_prime_utr_seq(t, fetch)
    return alt_seq + utr3


def _edit_genomic_and_splice(t: Transcript, var: _Variant, shift: int, fetch) -> str:
    """Apply the variant to the genome, then extract the spliced cDNA.

    Works for variants anywhere (exonic, intronic, spanning boundaries).
    Insertion: inserted between var.start-1 and var.start (VCF style).
    """
    parts = []
    for i, ex in enumerate(t.exons):
        seq = fetch(ex.start - 1, ex.end)
        if not var.is_insertion:
            lo, hi = max(ex.start, var.start), min(ex.end, var.end)
            if lo <= hi:
                o_lo, o_hi = lo - ex.start, hi - ex.start  # 0-based within exon
                # replacement is applied on the genomic + strand
                new_exon = seq[:o_lo] + var.alt + seq[o_hi + 1:]
                parts.append(new_exon if t.strand == 1 else revcomp(new_exon))
                continue
        elif var.is_insertion and ex.start < var.start <= ex.end:
            # insertion point inside this exon (between var.start-1 and var.start)
            o = var.start - ex.start  # 0-based index of right base
            # insertion on the genomic + strand: between var.start-1 and var.start
            new_exon = seq[:o] + var.alt + seq[o:]
            parts.append(new_exon if t.strand == 1 else revcomp(new_exon))
            continue
        parts.append(seq if t.strand == 1 else revcomp(seq))
    if t.strand == -1:
        parts.reverse()
    return "".join(parts)


def _peptide_of(cds_seq: str, tl_s: int, tl_e: int) -> str:
    """Translate CDS positions [tl_s, tl_e] (1-based codon numbers)."""
    if tl_s is None or tl_e is None:
        return ""
    s3 = (tl_s - 1) * 3
    e3 = tl_e * 3
    seg = cds_seq[s3:e3]
    pep = translate(seg)
    if len(seg) % 3 and pep and pep[-1] != "*":
        pep += "X"
    return pep


def _translate_codon_window(codon: str) -> str:
    """VEP peptide(): translate a codon() window; partial codon -> 'X'."""
    if codon == "-" or not codon:
        return "-"
    whole = codon[:len(codon) // 3 * 3]
    pep = translate(whole) if whole else ""
    partial = codon[len(codon) // 3 * 3:]
    # VEP peptide(): partial codon appends 'X' unless pep is exactly '*'
    if partial and pep != "*":
        pep += "X"
    return pep or "-"


def _ref_window_peptide(t: Transcript, codon: str, tl_s: int) -> str:
    """Reference peptide of a codon window that starts at codon tl_s.

    Two differences to the plain translation, as in the Ensembl proteins VEP uses
    (sequence edits initial_met and _selenocysteine): residue 1 is Met whatever
    the start codon is (37 MANE transcripts start with CTG, GTG, ACG ..., e.g.
    WT1, MYC, VEGFA), and a stop codon inside the CDS is Sec (25 selenoproteins)."""
    pep = _translate_codon_window(codon)
    if "*" in pep:
        inner = max(0, (t.cdna_coding_end - t.cdna_coding_start + 1) // 3 - tl_s)
        pep = pep[:inner].replace("*", "U") + pep[inner:]
    return "M" + pep[1:] if tl_s == 1 and codon and len(codon) >= 3 else pep


def _ref_peptide_full(t: Transcript, fetch) -> str:
    cache = _tx_cache(fetch, t, "refpep")
    if cache[0] is None:
        cds = t.cds_seq_from_fetch(fetch)
        pep = translate(cds)
        if pep.endswith("*"):
            pep = pep[:-1]
        # Met 1 and Sec: see _ref_window_peptide
        cache[0] = "M" + pep[1:].replace("*", "U")
    return cache[0]




def _codon_alleles(t: Transcript, var: _Variant, fetch, shift: int,
                   cdna_s, cdna_e, tl_s, tl_e, hgvs_insertion: bool = False):
    """VEP _get_codon_alleles: (ref_codon, alt_codon) from codon() windows.

    hgvs_insertion=True (hgvsp path only): insertions use the SHIFTED
    marker and the ROTATED allele, because VEP hgvs_protein recomputes
    translation_start/end with the shifting offset and codon() calls
    shift_feature_seqs (which permanently rotates variation_feature_seq)
    before _get_alternate_cds runs.
    """
    if tl_s is None or tl_e is None:
        return None, None
    cds = t.cds_seq_from_fetch(fetch)
    codon_cds_start = tl_s * 3 - 2
    codon_cds_end = tl_e * 3
    ref_codon = cds[codon_cds_start - 1:codon_cds_end]
    cds_s = _to_cds_coord(t, cdna_s) if cdna_s is not None else None
    cds_e = _to_cds_coord(t, cdna_e) if cdna_e is not None else None
    # VEP insertion marker: mapper returns cds_start = cds_end + 1, so
    # vf_nt_len = cds_end - cds_start + 1 = 0
    vf_nt_len = 0 if var.is_insertion else (cds_e - cds_s + 1)
    allele_len = len(var.alt) if var.is_insertion else (0 if not var.alt else len(var.alt))
    # VEP peptide()/codon() for INSERTIONS use the UNSHIFTED marker and the
    # PLAIN allele in the display context (no shift_hash): a window
    # 'CAGCCG' -> Q/QP where a shifted marker would give 'CAGCGC' -> QR.
    # For insertions whose alt is a dup of preceding bases the window
    # content is identical either way, which masked this until now.
    # Deletions keep the shift (an exon/intron-spanning del needs the
    # shifted coords to be coordinable at all). The hgvsp path overrides
    # this via hgvs_insertion (see docstring).
    if var.is_insertion and hgvs_insertion and shift:
        alt_cds = _alt_cds_seq(t, var, fetch, shift, rotate_allele=True)
    else:
        alt_cds = _alt_cds_seq(t, var, fetch, 0 if var.is_insertion else shift)
    # Ensembl internally keeps cds_start > cds_end for insertions (mapper
    # returns cds_start = cdna of right base, cds_end = left base), so
    # tl_start = ceil(cds_max/3) >= tl_end = ceil(cds_min/3) and the codon
    # window [tl_start*3-2 .. tl_end*3] is EMPTY when the insertion point is
    # BETWEEN codons (ref codon '-'), and the single codon when WITHIN one.
    cmin, cmax = cds_s, cds_e
    if var.is_insertion and cds_s is not None and cds_e is not None and cds_s > cds_e:
        cmin, cmax = cds_e, cds_s
        if tl_e < tl_s:
            # between codons: ref window is empty, alt window is the insertion
            # itself taken from the start of codon tl_s
            ref_codon = "-"
            take = allele_len
            alt_codon = alt_cds[codon_cds_start - 1:codon_cds_start - 1 + take]
            if not alt_codon:
                alt_codon = "-"
            return ref_codon, alt_codon
    take = codon_cds_end - codon_cds_start + 1 + (allele_len - vf_nt_len)
    if take < 1:
        return ref_codon, "-"
    alt_codon = alt_cds[codon_cds_start - 1:codon_cds_start - 1 + take]
    if not alt_codon:
        alt_codon = "-"
    return ref_codon, alt_codon


def _alt_peptide(t: Transcript, var: _Variant, fetch, shift: int, tl_s, tl_e) -> str:
    """Alternate peptide between translation coords."""
    alt_cds = _alt_cds_seq(t, var, fetch, shift)
    return _peptide_of(alt_cds, tl_s, tl_e)


def _ref_eq_alt_sequence(t: Transcript, var: _Variant, fetch, shift: int,
                         tl_s, tl_e, ref_pep, alt_pep, ref_peptide_full) -> bool:
    """VEP ref_eq_alt_sequence (stop_retained core)."""
    if ref_pep == "X" and alt_pep == "X":
        return False
    if tl_s > len(ref_peptide_full) and alt_pep.startswith("*"):
        return True  # inframe insertion of stop right before the stop codon
    # build mutated full peptide
    mut = ref_peptide_full[:tl_s - 1] + alt_pep + ref_peptide_full[tl_e:]
    mut_sub = mut[:len(ref_peptide_full)]
    final_extra = mut[len(ref_peptide_full):] if len(mut) > len(ref_peptide_full) else None
    if ref_peptide_full == mut_sub and final_extra is not None and final_extra.startswith("*"):
        return True
    if "*" in ref_pep and ref_pep.find("*") == (alt_pep.find("*") if "*" in alt_pep else -1):
        return True
    return False


def _ins_del_stop_altered(t: Transcript, var: _Variant, fetch, shift: int, cil: bool = False) -> bool:
    """VEP _ins_del_stop_altered (for stop_lost) and, with cil, _ins_del_stop_altered_cil (for
    stop_retained_variant), with stop-codon overlap check."""
    if not _overlaps_stop_codon(t, var, cil):
        return False
    cdna_s, cdna_e = _cdna_coords(t, var, shift)
    if cdna_s is None or cdna_e is None:
        return False
    if not var.is_insertion and cdna_s > cdna_e:
        return False
    cds_s = _to_cds_coord(t, cdna_s)
    if cds_s is None:
        return False
    translateable = t.cds_seq_from_fetch(fetch)
    utr3 = _three_prime_utr_seq(t, fetch)
    combined = translateable + utr3
    alt_allele = var.alt if t.strand == 1 else revcomp(var.alt)
    n = (cdna_e - cdna_s + 1) if cdna_e is not None and cdna_e >= cdna_s else 0
    if var.is_insertion:
        n = 0
    new = combined[:cds_s - 1] + alt_allele + combined[cds_s - 1 + n:]
    if len(new) < len(translateable):
        return True
    codon = new[len(translateable) - 3:len(translateable)]
    pep = translate(codon)
    return not (pep and pep == "*")


def _three_prime_utr_seq(t: Transcript, fetch) -> str:
    """3'UTR sequence in transcript orientation (cDNA after stop codon)."""
    if t.cdna_coding_end is None:
        return ""
    cache = _tx_cache(fetch, t, "utr3")
    if cache[0] is None:
        full = _full_cdna_seq(t, fetch)
        cache[0] = full[t.cdna_coding_end:]
    return cache[0]


def _stop_loss_extra_aa(t: Transcript, var: _Variant, fetch, shift: int,
                        ref_var_pos: int, test: str) -> int | None:
    """VEP _stop_loss_extra_AA: AAs from ref_var_pos to the next stop in the alt
    protein (CDS + 3'UTR). test='fs' for frameshifts, else stop-loss counting.

    None = number unknown, written as '?': no position, no stop up to the end of
    the transcript, or a count that is not above 0 (a stop-codon deletion whose
    next stop comes no later than the old one)."""
    if not ref_var_pos:
        return None
    alt_cds = _alt_cds_seq(t, var, fetch, shift, rotate_allele=True)  # already CDS-start anchored, UTR appended
    stop = _find_first_stop(alt_cds)
    if stop < 0:
        return None
    if test == "fs":
        # Perl $+[0] is the 1-based end offset of the '*' match
        extra = (stop + 1) - ref_var_pos
    else:
        extra = stop - len(_ref_peptide_full(t, fetch))
    return extra if extra > 0 else None


# ----------------------------------------------------------------------------------------------- HGVS p.


def _p_clip_alleles(ref: str, alt: str, start: int, end: int):
    """_clip_alleles for protein: strip common prefix/suffix, detect type change.

    Returns (ref, alt, start, end, type or None)."""
    preseq = ""
    while ref and alt and ref[0] == alt[0]:
        # VEP _clip_alleles: "stop re-created by variant - no protein change"
        # (numbering p, ref AND alt start with '*') -> type '=' immediately
        if ref[0] == "*" and alt[0] == "*":
            return (ref, alt, start, end, "=", preseq)
        preseq += ref[0]
        ref, alt = ref[1:], alt[1:]
        start += 1
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
        end -= 1
    new_type = None
    if ref and alt and ref == alt:
        new_type = "="
    elif ref and alt and len(ref) == 1 and len(alt) == 1:
        new_type = ">"
    elif not ref and alt:
        new_type = "ins"
    elif ref and not alt:
        new_type = "del"
    return (ref, alt, start, end, new_type, preseq)


def _get_hgvs_protein_type(frameshift: bool, ref: str, alt: str) -> str:
    """VEP _get_hgvs_protein_type."""
    if frameshift:
        return "fs"
    if not ref:
        return "ins"
    if not alt:
        return "del"
    if len(ref) == 1 and len(alt) == 1:
        return ">"
    if len(ref) != len(alt) or (len(ref) > 1 and len(alt) > 1):
        return "delins"
    return "delins"


def _check_peptides_post_var(peptide: str, start: int, end: int, post_seq: str):
    """VEP _check_peptides_post_var: shift the deleted/inserted peptide 3'."""
    seq_to_check = peptide
    s, e = start, end
    n = 0
    while n < len(post_seq) and seq_to_check and seq_to_check[0] == post_seq[n]:
        s += 1
        e += 1
        seq_to_check = seq_to_check[1:] + seq_to_check[0]
        n += 1
    return seq_to_check, s, e


def _check_for_peptide_duplication(alt: str, upstream_trans: str, start: int, end: int):
    """VEP _check_for_peptide_duplication: (is_dup, new_start, new_end)."""
    test_new_start = start - len(alt) - 1
    if test_new_start < 0:
        return False, start, end
    if upstream_trans[test_new_start:test_new_start + len(alt)] == alt:
        return True, start - len(alt), start - 1
    return False, start, end


def _partial_codon(t: Transcript, fetch, tl_s=None) -> bool:
    """VEP partial_codon: the codon at translation_start is incomplete
    (last codon of the CDS shorter than 3 nt)."""
    if tl_s is None:
        return False
    cds_len = t.cdna_coding_end - t.cdna_coding_start + 1
    codon_cds_start = tl_s * 3 - 2
    last_codon_length = cds_len - (codon_cds_start - 1)
    return 0 < last_codon_length < 3


def _build_hgvsp(t: Transcript, var: _Variant, fetch, shift: int,
                 tl_s, tl_e, ref_pep, alt_pep, codon_ref, codon_alt,
                 consequence: list, amino_acids: str) -> tuple:
    """Returns (hgvsp, protein_start_out, protein_end_out, amino_acids_out)."""
    if not t.is_coding():
        return ("", None, None, amino_acids)
    # VEP hgvs_protein gate, part 1: $pre->{coding} from _bvfo_preds.
    # The predicates there use the SHIFTED vf coords ($min_vf/$max_vf
    # include the shifting offset): 'exon' from _overlapped_exons on the
    # shifted interval, then 'coding' from the cds_coords mapper result
    # (a junction insertion whose marker maps to a single inverted
    # Coordinate inside the CDS is 'coding'; a deep intronic insertion
    # whose marker maps to a Gap is not — an hgvsc with hgvs_offset but no
    # hgvsp).
    if var.is_insertion:
        sv = _shifted_variant(var, shift, t.strand)
        lo, hi = min(sv.start, sv.end), max(sv.start, sv.end)
        if not _overlaps_exon(t, lo, hi) and not _insertion_in_exon(t, sv):
            return ("", None, None, amino_acids)
        # 'coding': the marker must map to a single Coordinate inside the
        # CDS — at least one marker end cds-coordinable
        cu_s, cu_e = _cdna_coords(t, sv, 0)
        cdsu_s = _to_cds_coord(t, cu_s) if cu_s is not None else None
        cdsu_e = _to_cds_coord(t, cu_e) if cu_e is not None else None
        if cdsu_s is None and cdsu_e is None:
            return ("", None, None, amino_acids)
    else:
        if not _overlaps_exon(t, var.start, var.end):
            return ("", None, None, amino_acids)
        cu_s, cu_e = _cdna_coords(t, var, shift)
        cdsu_s = _to_cds_coord(t, cu_s) if cu_s is not None else None
        cdsu_e = _to_cds_coord(t, cu_e) if cu_e is not None else None
        if cdsu_s is None and cdsu_e is None:
            return ("", None, None, amino_acids)
    if tl_s is None and tl_e is None:
        # both translation coords uncoordinable on UNSHIFTED coords: still
        # allow the shift block below to rescue (a deletion spanning an
        # exon/intron boundary may shift fully into the exon)
        if not shift:
            return ("", None, None, amino_acids)
    # VEP _get_hgvs_protein_type calls the frameshift() predicate directly
    # (NOT the consequence list); it is computed below on the coordinates
    # the HGVS shift path settled on.
    start_lost = "start_lost" in consequence
    stop_lost = "stop_lost" in consequence

    # ref/alt peptides at the variant codons (peptide between tl_s..tl_e)
    ref = ref_pep or ""
    alt = alt_pep or ""

    # hgvs_protein: translation_start/end recomputed with shifting offset
    if shift:
        # VEP applies the shift (strand-signed) to the vf coords for the
        # protein HGVS positions; the codon windows (and thus the peptide
        # alleles used for HGVS) are also recomputed on the shifted coords.
        # The gate is the SHIFTED translation coords: hgvs_protein returns
        # undef unless they are defined (e.g. a deletion spanning into an
        # intron may shift entirely into an exon and get an hgvsp, while an
        # insertion shifted into a UTR gets none).
        cdna_s2, cdna_e2 = _cdna_coords(t, _shifted_variant(var, shift, t.strand), 0)
        tl_s2 = _to_tl(t, cdna_s2)
        tl_e2 = _to_tl(t, cdna_e2)
        if tl_s2 is None and tl_e2 is None:
            # shifted entirely out of the translated region (e.g. into the
            # 3'UTR): no protein HGVS
            return ("", None, None, amino_acids)
        if var.is_insertion:
            # VEP hgvs_protein recomputes translation_start/end WITH the
            # shifting offset (the caches are deleted at TVA.pm:1724-1729),
            # so the hgvsp codon window sits on the SHIFTED marker; the
            # alt peptide comes from _get_alternate_cds at the SHIFTED cds
            # position with the ROTATED allele (shift_feature_seqs mutated
            # variation_feature_seq before codon()/peptide() ran). The
            # amino_acids/codons output fields stay on the UNSHIFTED window
            # (computed in the caller), not hgvsp. Example: shifted marker
            # tl 26, window GTG->GGCATG -> p.Val26delinsGlyMet.
            # Gap fallback (cds_coords/translation_coords retry): when the
            # SHIFTED marker flank lies in a Gap (intron/UTR, cdna None),
            # the coords fall back to the UNSHIFTED marker (shift moves
            # the marker into an intron; unshifted cds 416/415 keeps the
            # window -> p.Lys140_Lys143dup).
            # Gate: the UNSHIFTED marker flanks must BOTH map into the CDS
            # (the 'coding' predicate on cds_coords; a c.1dup with the
            # marker straddling the CDS start -> no hgvsp at all).
            cu_s, cu_e = _cdna_coords(t, var, 0)
            cdsu_s = _to_cds_coord(t, cu_s) if cu_s is not None else None
            cdsu_e = _to_cds_coord(t, cu_e) if cu_e is not None else None
            if cdsu_s is None or cdsu_e is None:
                return ("", None, None, amino_acids)
            if tl_s2 is not None and tl_e2 is not None:
                tl_s, tl_e = tl_s2, tl_e2
                codon_ref, codon_alt = _codon_alleles(t, var, fetch, shift,
                                                      cdna_s2, cdna_e2, tl_s2, tl_e2,
                                                      hgvs_insertion=True)
                ref = _ref_window_peptide(t, codon_ref, tl_s) if codon_ref is not None else ""
                alt = _translate_codon_window(codon_alt) if codon_alt is not None else ""
            # else: shifted marker hit a Gap on one flank -> keep the
            # UNSHIFTED window (Gap-retry semantics)
        elif tl_s2 is None or tl_e2 is None:
            # deletion with one end uncoordinable after shifting: no hgvsp
            return ("", None, None, amino_acids)
        else:
            tl_s, tl_e = tl_s2, tl_e2
            codon_ref, codon_alt = _codon_alleles(t, var, fetch, shift,
                                                  cdna_s2, cdna_e2, tl_s2, tl_e2)
            ref = _ref_window_peptide(t, codon_ref, tl_s) if codon_ref is not None else ""
            alt = _translate_codon_window(codon_alt) if codon_alt is not None else ""

    if tl_s is None or tl_e is None:
        # safety: one translation coord remains uncoordinable (e.g. a
        # CDS-spanning UTR deletion with no shift): no protein HGVS
        return ("", None, None, amino_acids)

    # VEP _get_hgvs_protein_type calls the frameshift() predicate directly
    # (NOT the consequence list): partial_codon guard, cds coords defined and
    # abs(allele_len - var_len) % 3 — all evaluated on the coordinates the
    # HGVS shift path settled on (a deletion spanning an exon/intron
    # boundary shifts fully into the exon). Consequence tiering may
    # suppress frameshift_variant there while the HGVS type stays 'fs'
    # (see the exon/intron-spanning deletion), and delins cases only fire the predicate, not the
    # consequence.
    # Not as in VEP: its predicate leaves out a variant that hits only the stop
    # codon and every stop_retained_variant. VEP then reads the incomplete codon
    # behind the variant as a stop (p.Ter212=, p.Ter310delinsLeuTer) although the
    # protein goes on. Here _get_fs_peptides reads the altered sequence for them
    # too, unless only the stop codon is hit and still is a stop (p.Ter50=).
    if shift and tl_s2 is not None and tl_e2 is not None:
        fs_var = _shifted_variant(var, shift, t.strand)
    else:
        fs_var = var
    fs_direct = False
    ref_window = (ref_pep or "").lstrip("-")
    stop_kept = not ref_window.strip("*") and (
        "stop_retained_variant" in consequence or bool(ref_window) and (alt_pep or "").startswith("*"))
    if not _partial_codon(t, fetch, tl_s) and not stop_kept:
        cdna_fs_s, cdna_fs_e = _cdna_coords(t, fs_var, 0)
        cds_fs_s = _to_cds_coord(t, cdna_fs_s) if cdna_fs_s is not None else None
        cds_fs_e = _to_cds_coord(t, cdna_fs_e) if cdna_fs_e is not None else None
        if cds_fs_s is not None and cds_fs_e is not None:
            var_len = 0 if fs_var.is_insertion else (cds_fs_e - cds_fs_s + 1)
            allele_len = 0 if not fs_var.alt else len(fs_var.alt)
            if abs(allele_len - var_len) % 3 != 0:
                fs_direct = True
    frameshift = fs_direct or "frameshift_variant" in consequence

    # original (unclipped) alleles for peptide computation
    # VEP uses '-' to mark an empty peptide (e.g. insertions between codons);
    # treat it as empty for the protein logic
    if ref == "-":
        ref = ""
    if alt == "-":
        alt = ""
    start, end = tl_s, tl_e
    orig_ref, orig_alt = ref, alt
    ptype = _get_hgvs_protein_type(frameshift, ref, alt)

    # _clip_alleles if alt ne ref
    clipped_type = None
    preseq = ""
    if alt != ref and not frameshift:
        ref, alt, start, end, clipped_type, preseq = _p_clip_alleles(ref, alt, start, end)
        if clipped_type:
            ptype = clipped_type
    elif alt != ref and frameshift:
        # VEP: _clip_alleles runs, but _get_hgvs_protein_type overwrites the
        # type back to 'fs' when the frameshift consequence fires
        ref, alt, start, end, clipped_type, preseq = _p_clip_alleles(ref, alt, start, end)
        ptype = "fs"

    # ---- _get_hgvs_peptides
    if start_lost:
        alt_out = "?"
        ptype = ""
        ref_out = orig_ref
    elif ptype == "fs":
        ref, alt, start, end = _get_fs_peptides(t, var, fetch, shift, tl_s, tl_e,
                                                orig_ref, orig_alt)
        if alt == "del" and not ref:
            ptype = "del"
        elif ref and alt and ref == alt:
            ptype = "="
    elif ptype == "ins":
        # _check_peptides_post_var then duplication check
        post_pos = end + 1
        ref_trans_full = _ref_peptide_full(t, fetch)
        # VEP _get_surrounding_peptides: the REST of the peptide after post_pos,
        # not just len(alt) residues — the shift loop can walk further
        post_seq = ref_trans_full[post_pos - 1:]
        alt2, start2, end2 = _check_peptides_post_var(alt, start, end, post_seq)
        alt, start, end = alt2, start2, end2
        # duplication check (skip if alt contains '*')
        if "*" not in alt:
            upstream_trans = ref_trans_full[:start - 1] + preseq
            is_dup, ds, de = _check_for_peptide_duplication(alt, upstream_trans, start, end)
            if is_dup:
                ptype = "dup"
                start, end = ds, de
        if ptype == "ins":
            # VEP: HGVS ref for an insertion is the pair of flanking peptides
            # (_get_surrounding_peptides(min, 2)); undef (no hgvsp) if the
            # peptide string ends before min
            mn = min(start, end)
            if len(ref_trans_full) <= mn - 1:
                return ("", None, None, amino_acids)
            ref = ref_trans_full[mn - 1:mn - 1 + 2]
            if not ref:
                return ("", None, None, amino_acids)
            if mn == len(ref_trans_full):
                # inserted right before the stop codon, which ref_trans_full does
                # not contain: it is the right flank. A stop inserted there leaves
                # the protein unchanged -> no p., as in VEP
                if alt.startswith("*"):
                    return ("", None, None, amino_acids)
                ref += "*"
    elif ptype == "del":
        ref_trans_full = _ref_peptide_full(t, fetch)
        post_pos = end + 1
        post_seq = ref_trans_full[post_pos - 1:]
        if post_seq:
            ref2, start2, end2 = _check_peptides_post_var(ref, start, end, post_seq)
            ref, start, end = ref2, start2, end2

    # ---- format
    hgvsp = _format_hgvsp(t, var, fetch, shift, ptype, ref, alt, start, end,
                          stop_lost, orig_ref, orig_alt, tl_s, tl_e, consequence)
    return (hgvsp, start if (hgvsp and not frameshift) or True else None, end, amino_acids)


def _shifted_variant(var: _Variant, shift: int, strand: int) -> _Variant:
    import copy
    v = copy.copy(var)
    if strand == 1:
        v.start, v.end = var.start + shift, var.end + shift
    else:
        v.start, v.end = var.start - shift, var.end - shift
    return v


def _to_tl(t: Transcript, cdna: int | None):
    if cdna is None or t.cdna_coding_start is None:
        return None
    cds = _to_cds_coord(t, cdna)
    if cds is None:
        return None
    return -(-cds // 3)  # ceil


def _get_fs_peptides(t: Transcript, var: _Variant, fetch, shift: int,
                     tl_s: int, tl_e: int, orig_ref: str, orig_alt: str):
    """VEP _get_fs_peptides."""
    alt_cds = _alt_cds_seq(t, var, fetch, shift, rotate_allele=True)
    # lazy translate: codons before tl_s are usually identical to the
    # reference; compare with the reference peptide and only translate the
    # alt tail from the first differing codon on (frameshifts diverge there)
    ref_peptide_full = _ref_peptide_full(t, fetch)
    ref_trans = ref_peptide_full + "*"
    start = tl_s
    if start > -(-len(alt_cds) // 3):
        return ("", "del", start, start)
    # find the first codon from tl_s on where alt differs from ref; note that
    # translate() case-folds, so uppercase for the comparison
    alt_cds = alt_cds.upper()
    ref_upper = ref_trans.upper()
    get = CODON_TABLE.get
    n_ref = len(ref_trans)
    while start <= n_ref:
        codon = alt_cds[(start - 1) * 3:start * 3]
        if len(codon) < 3:
            break
        a = get(codon, "X")
        r = ref_upper[start - 1]
        if r == "*" and a == "*":
            return (r, a, start, start)  # '=' case
        if r != a:
            break
        start += 1
    if start > n_ref:
        # reference exhausted: continue on the alt tail alone
        pass
    ref_p = ref_trans[start - 1] if start - 1 < len(ref_trans) else ""
    alt_p = ""
    codon = alt_cds[(start - 1) * 3:start * 3]
    if len(codon) == 3:
        alt_p = get(codon, "X")
    elif codon:
        alt_p = "X"
    return (ref_p, alt_p, start, start)


def _format_hgvsp(t: Transcript, var: _Variant, fetch, shift: int, ptype: str,
                  ref: str, alt: str, start: int, end: int, stop_lost: bool,
                  orig_ref: str, orig_alt: str, tl_s: int, tl_e: int,
                  consequence: list) -> str:
    """VEP _get_hgvs_protein_format."""
    frameshift = "frameshift_variant" in consequence
    # seq3 conversion; VEP replaces Xaa with Ter (2012-08-31 HGVS recommendation)
    ref3 = seq3(ref).replace("Xaa", "Ter") if ref else ""
    alt3 = seq3(alt).replace("Xaa", "Ter") if alt else ""
    if not ref and not alt:
        return ""
    if ptype == "":
        # start_lost: only the first affected residue, however many codons the
        # variant covers -> p.Met1? (VEP: p.Met1_?2, p.MetAla1_?2). Residue 2 stays
        # as in VEP (p.Pro2?): there the ATG itself is intact.
        aa = ref[:1] or _ref_peptide_full(t, fetch)[start - 1:start]
        return f"p.{seq3(aa)}{start}?"
    # '=' cases — VEP compares the NORMALIZED peptides: _get_hgvs_protein_type
    # does s/\*/X/ on both, and _get_hgvs_peptides converts X->Ter
    if ptype == "=" or (ref3 == alt3 and ptype not in ("fs", "ins")):
        return f"p.{seq3(orig_ref).replace('Xaa', 'Ter')}{tl_s}=" if orig_ref else ""
    if ptype == "fs":
        # a codon cut off by the end of the transcript (no 3'UTR) is unknown, not a stop
        alt3 = seq3(alt)
        if alt3 == "Ter":
            return f"p.{ref3}{start}Ter"
        if ref3 == "Ter":
            # extension: ref is the stop
            extra = _stop_loss_extra_aa(t, var, fetch, shift, start - 1, "fs")
            ext = "?" if extra is None else extra - 1
            return f"p.Ter{start}{alt3}extTer{ext}"
        extra = _stop_loss_extra_aa(t, var, fetch, shift, start - 1, "fs")
        return f"p.{ref3}{start}{alt3}fsTer{'?' if extra is None else extra}"
    if stop_lost and ptype in ("del", ">"):
        # VEP stop_lost branch: alt = first 3 letters of alt (+ 'del' when the
        # deletion clipped the alt peptide to '-'), then 'extTer<n|?>'
        extra = _stop_loss_extra_aa(t, var, fetch, shift, start - 1, "loss")
        ext = "?" if extra is None else extra
        alt_s = seq3(alt).replace("Xaa", "Ter")[:3] if alt else ""
        if ptype == "del":
            alt_s = "del"
        alt3 = alt_s + f"extTer{ext}"
        if len(ref3) > 3:
            return f"p.{ref3[:3]}{start}_{ref3[-3:]}{end}{alt3}"
        return f"p.{ref3}{start}{alt3}"
    if ptype == ">":
        return f"p.{ref3}{start}{alt3}"
    if ptype == "del":
        if len(ref3) > 3:
            return f"p.{ref3[:3]}{start}_{ref3[-3:]}{end}del"
        return f"p.{ref3}{start}del"
    if ptype == "dup":
        if start < end:
            return f"p.{alt3[:3]}{start}_{alt3[-3:]}{end}dup"
        return f"p.{alt3}{start}dup"
    if ptype == "ins":
        # trim after first Ter
        alt3 = re.sub(r"Ter\w+", "Ter", alt3)
        # VEP ins branch: ref = flanking peptides (2 residues), positions
        # sorted ascending, always start_end form
        if start > end:
            start, end = end, start
        return f"p.{ref3[:3]}{start}_{ref3[-3:]}{end}ins{alt3}"
    if ptype == "delins":
        alt3 = re.sub(r"Ter\w+", "Ter", alt3)
        if ref3.endswith("Ter") and stop_lost is False and ref3 == "Ter":
            pass
        if len(ref3) == 3:
            return f"p.{ref3}{start}delins{alt3}"
        return f"p.{ref3[:3]}{start}_{ref3[-3:]}{end}delins{alt3}"
    # extTer for delins starting at stop
    return f"p.{ref3}{start}delins{alt3}"


# ----------------------------------------------------------------------------------------------- annotate core


def annotate_transcript(t: Transcript, var: _Variant, fetch) -> Annotation:
    """Full VEP-style annotation of var (Ensembl-style coords) on transcript t."""
    # ---- 1) HGVS 3'-shift (genomic level, transcript direction)
    shift = _shift_3prime(var, t, fetch)
    if t.strand == 1:
        gs, ge = var.start + shift, var.end + shift
    else:
        gs, ge = var.start - shift, var.end - shift

    # ---- 2) cDNA/CDS/translation coords (shifted, Ensembl style)
    cdna_s, cdna_e = _cdna_coords(t, var, shift)
    cds_s = _to_cds_coord(t, cdna_s) if cdna_s is not None else None
    cds_e = _to_cds_coord(t, cdna_e) if cdna_e is not None else None
    tl_s, tl_e = None, None
    if cds_s is not None:
        tl_s = -(-cds_s // 3)
    if cds_e is not None:
        tl_e = -(-cds_e // 3)
    # insertion between codons: cds_s = end+1 style
    if var.is_insertion and cds_s is not None and cds_e is not None and cds_s > cds_e:
        # insertion between cdna positions: keep both (VEP: cds_start/end span it)
        pass

    # ---- 3) peptides
    # VEP peptide(): translate the codon() window. For the ALT this window has
    # length codon_len + (allele_len - vf_nt_len) on the alternate CDS, so
    # frameshifts yield a longer/shorter peptide string (e.g. 'GS*QTRX').
    ref_pep = alt_pep = None
    codon_ref = codon_alt = None
    ref_peptide_full = ""
    if t.is_coding():
        ref_peptide_full = _ref_peptide_full(t, fetch)
        if tl_s is not None and tl_e is not None:
            cds_seq = t.cds_seq_from_fetch(fetch)
            ref_pep = _peptide_of(cds_seq, tl_s, tl_e)
            alt_pep = _alt_peptide(t, var, fetch, shift, tl_s, tl_e)
            codon_ref, codon_alt = _codon_alleles(t, var, fetch, shift,
                                                  cdna_s, cdna_e, tl_s, tl_e)
            # peptide() is the translation of the codon() window
            if codon_alt is not None:
                alt_pep = _translate_codon_window(codon_alt)
            if var.is_insertion and tl_s is not None and tl_e is not None and tl_s > tl_e:
                # insertion between codons: empty ref window -> '-'
                ref_pep = "-"
            elif codon_ref is not None:
                ref_pep = _ref_window_peptide(t, codon_ref, tl_s)

    # ---- 4) intron effects / splice terms
    effects = _intron_effects(t, var, shift)
    so_terms = set()
    strand = t.strand
    if "intronic" in effects:
        so_terms.add("intron_variant")
    # polypyrimidine: strand-dependent key selection; VEP include
    # exon=>0 — the OC is SKIPPED when the SHIFTED variant overlaps an exon
    # (deletion spanning intron into exon → no polyT term).
    poly = "polypyrimidine_splice_site" if strand == 1 else "polypyrimidine_splice_site_reverse"
    # gs/ge are the shifted coords (computed above)
    # include exon=>0 evaluated on the UNSHIFTED vf coords (VEP consequence
    # calc is unshifted by default; an insertion unshifted in polyT and
    # shifted into exon keeps polyT; shifted into polyT but unshifted
    # before it does NOT fire polyT).
    overlaps_exon_unshifted = _overlaps_exon(t, var.start, var.end) or (var.is_insertion and _insertion_in_exon(t, var))
    if poly in effects and not overlaps_exon_unshifted:
        so_terms.add("splice_polypyrimidine_tract_variant")
    # donor = strand==1 ? start_splice_site : end_splice_site (genomic keys)
    if ("start_splice_site" if strand == 1 else "end_splice_site") in effects:
        so_terms.add("splice_donor_variant")
    # acceptor = strand==1 ? end_splice_site : start_splice_site
    if ("end_splice_site" if strand == 1 else "start_splice_site") in effects:
        so_terms.add("splice_acceptor_variant")
    f5 = "fifth_base_splice_site" if strand == 1 else "fifth_base_splice_site_reverse"
    if f5 in effects:
        so_terms.add("splice_donor_5th_base_variant")
    dr = "donor_region_splice_site" if strand == 1 else "donor_region_splice_site_reverse"
    # VEP splice_donor_region_variant: return 0 if 5th base fires
    if dr in effects and f5 not in effects:
        so_terms.add("splice_donor_region_variant")
    if "splice_region" in effects:
        so_terms.add("splice_region_variant")

    # ---- 5) location terms
    within_cdna = (cdna_s is not None or cdna_e is not None) or \
        (var.is_insertion and _insertion_in_exon(t, var))
    five_utr = t.is_coding() and _within_5utr(t, var, cdna_s, cdna_e)
    three_utr = t.is_coding() and _within_3utr(t, var, cdna_s, cdna_e)

    # upstream/downstream: variant does not overlap the transcript at all
    if not _overlap(var.start, var.end, t.tx_start, t.tx_end) and \
            not (var.is_insertion and t.tx_start <= var.start - 1 and var.start <= t.tx_end):
        if t.strand == 1:
            if var.end < t.tx_start:
                so_terms.add("upstream_gene_variant")
            else:
                so_terms.add("downstream_gene_variant")
        else:
            if var.end < t.tx_start:
                so_terms.add("downstream_gene_variant")
            else:
                so_terms.add("upstream_gene_variant")
        consequence = _order_so_terms(so_terms)
        # VEP suppresses gene_symbol/hgnc for transcripts WITHOUT an HGNC
        # ID (the MANE summary 'symbol' may still hold a GeneID-style
        # name like LOC127903862 — VEP leaves gene/hgnc blank because the
        # locus is not HGNC-curated).
        gene_out = t.gene if t.hgnc_id else ""
        return Annotation(
            gene=gene_out, hgnc_id=t.hgnc_id, transcript=t.enst, refseq=t.refseq,
            mane_status=t.mane_status, consequence=consequence, hgvsc="", hgvsp="",
            protein_start=None, protein_end=None, amino_acids="",
            exon="", intron="", splice_distance=None,
        )

    if not t.is_coding():
        if _overlaps_exon(t, gs, ge) or (var.is_insertion and _insertion_in_exon(t, var)) \
                or _overlaps_exon(t, var.start, var.end):
            so_terms.add("non_coding_transcript_exon_variant")
        else:
            # VEP within_non_coding_gene: NOT non_coding_exon_variant — the
            # generic term is suppressed when the exon term fires.
            so_terms.add("non_coding_transcript_variant")
    else:
        if five_utr:
            so_terms.add("5_prime_UTR_variant")
        if three_utr:
            so_terms.add("3_prime_UTR_variant")

    # ---- 6) coding terms
    # VEP predicates (start_lost etc.) run independent of cds mapping:
    # a 5'UTR-spanning deletion maps cds_start to a Gap (undef) but still
    # overlaps the start codon on cDNA (a c.-10_13del → start_lost).
    if t.is_coding() and (ref_pep is not None or
                          _overlaps_start_codon_cdna(t, cdna_s, cdna_e) or
                          _overlaps_stop_codon_cdna(t, cdna_s, cdna_e)):
        _add_coding_terms(t, var, fetch, shift, cdna_s, cdna_e, cds_s, cds_e,
                          tl_s, tl_e, ref_pep, alt_pep, codon_ref, codon_alt,
                          ref_peptide_full, so_terms)
    if not t.is_coding() and "intronic" in effects and not _overlaps_exon(
            t, var.start, var.end) and not (var.is_insertion and _insertion_in_exon(t, var)):
        so_terms.discard("non_coding_transcript_exon_variant")

    # ---- 7) coding_sequence_variant fallback
    # VEP coding_unknown: within_cds AND (no peptide OR peptide/peptide-alleles
    # contain 'X' — partial codons) AND NOT (frameshift, inframe_deletion,
    # protein_altering_variant, start_retained_variant, start_lost,
    # stop_retained, stop_lost). inframe_insertion is NOT in the exclusion list
    # (inframe_insertion + coding_sequence_variant, alt pep '*VX'),
    # and missense/synonymous are excluded implicitly (no 'X' in peptides).
    # within_cds runs on the UNSHIFTED cds_coords (the cds_coords cache is
    # populated with offset 0 by _bvfo_preds): an intronic insertion that
    # 3'-shifts into the CDS does NOT get coding_sequence_variant.
    if t.is_coding():
        coding_exclude = {"inframe_deletion", "protein_altering_variant",
                          "start_retained_variant", "start_lost",
                          "stop_retained_variant", "stop_lost",
                          "frameshift_variant"}
        if var.is_insertion:
            c0s, c0e = _cdna_coords(t, var, 0)
            cds0s = _to_cds_coord(t, c0s) if c0s is not None else None
            cds0e = _to_cds_coord(t, c0e) if c0e is not None else None
            # mapper maps the marker into the CDS when the insertion point is
            # inside the translated region (both flank cds coords defined
            # and within [1, cds_len])
            overlaps_cds = (cds0s is not None and cds0e is not None)
        else:
            overlaps_cds = _overlaps_cds(t, var.start, var.end)
        # the peptide condition (VEP coding_unknown): no peptide at all OR
        # peptide/peptide-alleles contain 'X' (partial codons).
        # peptide() returns '-' for an empty ref codon window — that is NOT
        # missing (codons '-/TCA', peptides ''/'S' → no csv); it is
        # undef only when there is no codon window at all.
        pep_missing = (alt_pep is None)
        pep_has_x = ((alt_pep or "").find("X") >= 0 or (ref_pep or "").find("X") >= 0)
        if overlaps_cds and (pep_missing or pep_has_x) \
                and not (so_terms & coding_exclude) \
                and not five_utr and not three_utr:
            so_terms.add("coding_sequence_variant")

    consequence = _order_so_terms(so_terms)

    # ---- 8) HGVS strings
    hgvsc = _build_hgvsc(t, var, fetch, shift)

    # ---- protein start/end for output (VEP: from hgvs translation coords)
    # For INSERTIONS VEP emits protein_start/protein_end only when BOTH
    # marker flanks map into the CDS. In VEP output insertions never have
    # exactly one cds field; an insertion straddling the CDS boundary
    # (one flank c.-1, one flank c.1) gets NEITHER field.
    prot_start_out, prot_end_out = tl_s, tl_e
    if var.is_insertion and (cds_s is None or cds_e is None):
        prot_start_out, prot_end_out = None, None
    elif var.is_insertion and cds_s is not None and cds_e is not None and cds_s > cds_e:
        prot_start_out, prot_end_out = tl_e, tl_s  # between codons: VEP reports end,start
    amino_acids = ""
    if ref_pep is not None and alt_pep is not None and t.is_coding() and tl_s is not None:
        # VEP outputs a single value when the peptides are identical (synonymous)
        amino_acids = ref_pep if ref_pep == alt_pep else f"{ref_pep}/{alt_pep}"

    hgvsp, _, _, _ = _build_hgvsp(t, var, fetch, shift, tl_s, tl_e, ref_pep, alt_pep,
                                  codon_ref, codon_alt, consequence, amino_acids)
    # VEP leaves hgvsp empty for stop_retained UTR-spanning dups etc.; mimic: no
    # special casing needed - computed above.

    # ---- 9) exon/intron strings, splice distance
    # VEP exon_number/intron_number use the RAW vf coords — the shift is
    # NOT applied (a 1bp del shifted from an intron end into the next
    # exon keeps the intron number, no exon).
    exon_str = _exon_number_string(t, var.start, var.end)
    intron_str = _intron_number_string(t, var.start, var.end)
    splice_distance = None
    if hgvsc:
        first_pos = _first_hgvs_position(hgvsc)
        if first_pos:
            splice_distance = _splice_distance_from_hgvs_position(first_pos)

    return Annotation(
        # VEP leaves gene/hgnc blank for loci without an HGNC ID
        # (GeneID-style symbols like LOC127903862).
        gene=(t.gene if t.hgnc_id else ""), hgnc_id=t.hgnc_id, transcript=t.enst, refseq=t.refseq,
        mane_status=t.mane_status, consequence=consequence, hgvsc=hgvsc, hgvsp=hgvsp,
        protein_start=prot_start_out, protein_end=prot_end_out, amino_acids=amino_acids,
        exon=exon_str, intron=intron_str, splice_distance=splice_distance,
    )


def _first_hgvs_position(hgvsc: str) -> str | None:
    m = re.match(r"^[cn]\.([-*\d]+(?:[+-]\d+)?)", hgvsc)
    if not m:
        return None
    return m.group(1)


def _splice_distance_from_hgvs_position(pos_str: str) -> int | None:
    """c.123+5 -> 5, c.124-2 -> -2; None without offset."""
    m = re.search(r"([+-])(\d+)$", pos_str)
    if not m:
        return None
    v = int(m.group(2))
    return v if m.group(1) == "+" else -v


def _exon_number_string(t: Transcript, g_start: int, g_end: int) -> str:
    """exon n/N if the variant (shifted) overlaps exons."""
    nums = set()
    for i, ex in enumerate(t.exons):
        if _overlap(g_start, g_end, ex.start, ex.end):
            nums.add(t.exon_number(i))
    if not nums and g_start > g_end:
        # insertion: check exon containing the insertion point
        for i, ex in enumerate(t.exons):
            if ex.start < g_start <= ex.end:
                nums.add(t.exon_number(i))
    if not nums:
        return ""
    lo, hi = min(nums), max(nums)
    return f"{lo}/{len(t.exons)}" if lo == hi else f"{lo}-{hi}/{len(t.exons)}"


def _intron_number_string(t: Transcript, g_start: int, g_end: int) -> str:
    """intron n/N if the variant (shifted) overlaps an intron."""
    nums = set()
    for i, (s, e) in enumerate(t.introns):
        if _overlap(g_start, g_end, s, e):
            nums.add(i + 1 if t.strand == 1 else len(t.introns) - i)
    if not nums and g_start > g_end:
        for i, (s, e) in enumerate(t.introns):
            if s < g_start <= e:
                nums.add(i + 1 if t.strand == 1 else len(t.introns) - i)
    if not nums:
        return ""
    lo, hi = min(nums), max(nums)
    return f"{lo}/{len(t.introns)}" if lo == hi else f"{lo}-{hi}/{len(t.introns)}"


def _add_coding_terms(t: Transcript, var: _Variant, fetch, shift: int,
                      cdna_s, cdna_e, cds_s, cds_e, tl_s, tl_e,
                      ref_pep, alt_pep, codon_ref, codon_alt,
                      ref_peptide_full, so_terms: set):
    strand = t.strand
    if t.strand == 1:
        gs, ge = var.start + shift, var.end + shift
    else:
        gs, ge = var.start - shift, var.end - shift

    # VEP _get_codon_alleles / _get_peptide_alleles: '-' marks an empty
    # sequence and is normalised to '' for the consequence predicates
    if codon_ref == "-":
        codon_ref = ""
    if codon_alt == "-":
        codon_alt = ""
    if ref_pep == "-":
        ref_pep = ""
    if alt_pep == "-":
        alt_pep = ""

    increase = var.is_insertion or (var.ref and var.alt and len(var.alt) > len(var.ref))
    decrease = var.is_deletion or (var.ref and var.alt and len(var.alt) < len(var.ref))
    indel = var.is_insertion or var.is_deletion
    increase = var.is_insertion
    decrease = var.is_deletion

    # partial codon check (VEP partial_codon)
    partial_codon = False
    if tl_s is not None:
        cds_len = t.cdna_coding_end - t.cdna_coding_start + 1
        codon_cds_start = tl_s * 3 - 2
        last_codon_length = cds_len - (codon_cds_start - 1)
        partial_codon = 0 < last_codon_length < 3

    overlaps_start = _overlaps_start_codon_cdna(t, cdna_s, cdna_e)
    # for insertions VEP considers insertion length (start codon overlap cil)
    overlaps_stop = _overlaps_stop_codon_cdna(t, cdna_s, cdna_e)

    start_lost = start_retained = stop_lost = stop_retained = stop_gained = False
    frameshift = missense = synonymous = inframe_ins = inframe_del = False
    prot_altering = incomplete_terminal = False

    # ---- start codon
    # VEP start_lost (indel): _ins_del_start_altered && !(inframe_ins ||
    # inframe_deletion); OR _inv_start_altered (codon at the fixed start
    # position in edited 5'UTR+CDS != ATG); OR peptide path. A frameshift
    # del/dup at c.1 that re-forms ATG from the 5'UTR has
    # start_retained_variant together WITH start_lost.
    if overlaps_start:
        if len(var.ref) == 1 and len(var.alt) == 1:
            start_altered = _snp_start_altered(t, var, fetch)
        else:
            start_altered = _ins_del_start_altered(t, var, fetch)
        start_retained = not start_altered
        if start_altered and not (inframe_ins or inframe_del):
            start_lost = True
        elif _inv_start_altered(t, var, fetch):
            start_lost = True
        elif inframe_ins or inframe_del:
            start_lost = False
        else:
            start_lost = _peptide_start_lost(ref_pep, alt_pep, tl_s)

    # ---- frameshift (VEP: before stop_retained)
    # VEP frameshift works on LENGTH difference (delins with net length
    # change included — a c.348_353delins with net length change → frameshift), gated on
    # cds coords defined and partial codon.
    if cds_s is not None and cds_e is not None and not partial_codon and \
            not (ref_pep and ref_pep.startswith("*")):
        # VEP: for insertions between positions the Ensembl mapper returns
        # cds_start = cds_end + 1, so vf_nt_len = cds_end - cds_start + 1 = 0
        var_len = 0 if var.is_insertion else (cds_e - cds_s + 1)
        allele_len = var.allele_length()
        if len(var.ref) != len(var.alt) and abs(allele_len - var_len) % 3 != 0:
            frameshift = True

    # ---- stop_lost (before stop_retained: VEP stop_retained returns 0
    # when stop_lost fires)
    # VEP stop_lost: if BOTH peptides defined (and alt has no X) use the
    # peptide rule; otherwise _ins_del_stop_altered (deletions spanning the
    # CDS/3'UTR boundary have no codon window — the c.4918_*24del pattern).
    if not partial_codon and alt_pep is not None and "X" not in alt_pep:
        # VEP _get_peptide_alleles maps '-' to '' before the predicates
        stop_lost = ("*" not in alt_pep) and ("*" in ref_pep)
    elif not partial_codon and (len(var.ref) != len(var.alt)):
        # VEP uses length-based increase/decrease predicates (delins with
        # net length change included — the c.1113_*2delinsTAA pattern)
        stop_lost = _ins_del_stop_altered(t, var, fetch, shift)

    # ---- stop_retained
    # VEP stop_retained: return 0 if partial_codon; return 0 if stop_lost.
    # peptide path gate: alt_pep defined, ne '', no X ('-' counts as '').
    if not partial_codon and not stop_lost and \
            alt_pep is not None and alt_pep not in ("", "-") and "X" not in alt_pep:
        stop_retained = _ref_eq_alt_sequence(t, var, fetch, shift, tl_s, tl_e,
                                             ref_pep, alt_pep, ref_peptide_full)
    elif not partial_codon and not stop_lost:
        stop_retained = (increase or decrease) and \
            _overlaps_stop_codon(t, var, cil=True) and \
            not _ins_del_stop_altered(t, var, fetch, shift, cil=True)
    # VEP frameshift is suppressed ONLY by stop_retained (not stop_lost —
    # VEP reports frameshift+stop_lost together)
    if stop_retained:
        frameshift = False

    # ---- stop_gained
    if not stop_retained and not stop_lost and alt_pep is not None:
        stop_gained = ("*" in alt_pep) and ("*" not in ref_pep)

    # ---- missense / synonymous
    # VEP tiering: when a tier-1/2 consequence (frameshift, inframe ins/del,
    # stop_lost, stop_gained) fires, missense/synonymous are never evaluated
    tier12 = frameshift or inframe_ins or inframe_del or stop_lost or stop_gained
    if ref_pep and alt_pep is not None and not tier12:
        if ref_pep != alt_pep and len(ref_pep) == len(alt_pep) and not start_lost and \
                not stop_lost and not stop_gained and not partial_codon and \
                not stop_retained and not start_retained:
            missense = True
        elif ref_pep == alt_pep and not stop_retained and not start_retained and \
                "X" not in ref_pep and "X" not in alt_pep:
            synonymous = True

    # ---- inframe ins/del, protein altering
    if codon_ref is not None and codon_alt is not None:
        if not start_lost and codon_alt and len(codon_alt) > len(codon_ref) and not frameshift:
            if not (start_retained and alt_pep.endswith(ref_pep)) and \
                    not (ref_pep == "*" and alt_pep == "*"):
                alt_trimmed = re.sub(r"\*.+", "*", alt_pep)
                if alt_trimmed.startswith(ref_pep) or alt_trimmed.endswith(ref_pep):
                    inframe_ins = True
        if not partial_codon and codon_alt is not None and len(codon_alt) < len(codon_ref) \
                and not frameshift:
            if ref_pep != "*":
                if codon_ref.startswith(codon_alt) or codon_ref.endswith(codon_alt):
                    inframe_del = True
                else:
                    a, b = _trim_sequences(codon_ref, codon_alt)
                    if not b and len(a) % 3 == 0:
                        inframe_del = True

    # ---- protein_altering
    if ref_pep and alt_pep is not None and len(alt_pep) != len(ref_pep) and \
            not ref_pep.startswith("*") and not alt_pep.startswith("*") and \
            not (alt_pep.startswith(ref_pep) or alt_pep.endswith(ref_pep)) and \
            not inframe_del and not inframe_ins and not start_lost and not frameshift and \
            not stop_gained and not stop_lost:
        prot_altering = True

    # ---- incomplete terminal codon
    if partial_codon and (_overlaps_cds(t, gs, ge) or _overlaps_cds(t, var.start, var.end)):
        incomplete_terminal = True

    # ---- assemble
    if stop_gained:
        so_terms.add("stop_gained")
    if stop_lost:
        so_terms.add("stop_lost")
    if stop_retained:
        so_terms.add("stop_retained_variant")
    if frameshift:
        so_terms.add("frameshift_variant")
    if start_lost:
        so_terms.add("start_lost")
    if start_retained:
        so_terms.add("start_retained_variant")
    if missense:
        so_terms.add("missense_variant")
    if synonymous:
        so_terms.add("synonymous_variant")
    if inframe_ins:
        so_terms.add("inframe_insertion")
    if inframe_del:
        so_terms.add("inframe_deletion")
    if prot_altering:
        so_terms.add("protein_altering_variant")
    if incomplete_terminal:
        so_terms.add("incomplete_terminal_codon_variant")


def _trim_sequences(a: str, b: str):
    while a and b and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while a and b and a[0] == b[0]:
        a, b = a[1:], b[1:]
    return a, b


# ----------------------------------------------------------------------------------------------- public API


def annotate(db: ManeDB, genome: TwoBit, chrom: str, pos: int, ref: str, alt: str) -> list:
    """Annotate a VCF-style variant against all MANE transcripts (like VEP ±5000 bp).

    Returns one Annotation per MANE Select / Plus Clinical transcript within
    up/downstream distance; empty list if none.
    """
    gname = genome_name(chrom, genome)
    if gname is None:
        return []
    # chrom in chr-notation for the DB
    db_chrom = gname if gname.startswith("chr") else "chr" + gname
    var = _vcf_to_variant(db_chrom, pos, ref.upper(), alt.upper())

    fetch = _genome_fetch(genome, gname)

    hits = db.find_overlapping(db_chrom, pos - UPSTREAM_DOWNSTREAM_DISTANCE,
                               pos + len(ref) - 1 + UPSTREAM_DOWNSTREAM_DISTANCE)
    out = []
    for t in hits:
        # VEP: within 5000 bp of the transcript (up or downstream)
        if var.end < t.tx_start - UPSTREAM_DOWNSTREAM_DISTANCE or \
                var.start > t.tx_end + UPSTREAM_DOWNSTREAM_DISTANCE:
            continue
        if var.start < t.tx_start - UPSTREAM_DOWNSTREAM_DISTANCE or \
                var.end > t.tx_end + UPSTREAM_DOWNSTREAM_DISTANCE:
            # partially outside: distance check per nearest boundary
            if var.end < t.tx_start and t.tx_start - var.end > UPSTREAM_DOWNSTREAM_DISTANCE:
                continue
            if var.start > t.tx_end and var.start - t.tx_end > UPSTREAM_DOWNSTREAM_DISTANCE:
                continue
        try:
            out.append(annotate_transcript(t, var, fetch))
        except Exception as ex:
            # never silently drop a transcript: keep the row with the identity
            # fields filled and consequence=annotation_error, and log one line
            # per error (chrom, pos, ref, alt, transcript, exception type+message)
            print(f"annotation error: {var.chrom} {var.start} {var.ref}>{var.alt} "
                  f"{t.enst} {type(ex).__name__}: {ex}", file=sys.stderr)
            out.append(Annotation(
                gene=(t.gene if t.hgnc_id else ""), hgnc_id=t.hgnc_id,
                transcript=t.enst, refseq=t.refseq, mane_status=t.mane_status,
                consequence=["annotation_error"], hgvsc="", hgvsp="",
                protein_start=None, protein_end=None, amino_acids="",
                exon="", intron="", splice_distance=None))
    return out


def _genome_fetch(genome: TwoBit, gname: str):
    """One shared fetch closure per (genome, chromosome), weakly cached.

    annotate() used to create a closure per call; sharing one closure per
    chromosome keeps the per-transcript sequence caches alive across variants
    (same locus -> same transcripts) while the weak cache releases everything
    when the caller drops the genome.
    """
    fetch = None
    per_g = _GENOME_FETCHES.get(genome)
    if per_g is not None:
        fetch = per_g.get(gname)
    if fetch is None:
        if per_g is None:
            per_g = _GENOME_FETCHES.setdefault(genome, {})

        def fetch(start0: int, end0: int) -> str:
            if end0 <= start0:
                return ""
            return genome.fetch(gname, start0, end0)
        per_g[gname] = fetch
    return fetch


_GENOME_FETCHES: "weakref.WeakKeyDictionary[object, dict]" = weakref.WeakKeyDictionary()


def to_genome(db: ManeDB, genome: TwoBit, transcript: str, hgvsc: str):
    """HGVS c./n. on a MANE transcript -> (chrom, pos, ref, alt), left-aligned, chrom without chr."""
    t = db.get(transcript)
    if t is None:
        raise ManeError(f"transcript not found or not a MANE transcript: {transcript}")
    gname = t.chrom  # chr-prefixed
    chrom_out = t.chrom[3:] if t.chrom.startswith("chr") else t.chrom

    fetch = _genome_fetch(genome, gname)

    m = re.match(r"^([cn])\.(.+)$", hgvsc.strip())
    if not m:
        raise ManeError(f"cannot parse HGVS: {hgvsc}")
    numbering, rest = m.group(1), m.group(2)

    # ---- parse the position interval
    mm = re.match(
        r"^(\*?-?\d+)([+-]\d+)?(?:_(\*?-?\d+)([+-]\d+)?)?"
        r"(?:(?:del(?!ins)|dup|inv|ins|delins)?([ACGT]*)|(?:[ACGT])>(?:[ACGT]))$", rest)
    if mm is None:
        raise ManeError(f"cannot parse HGVS: {hgvsc}")
    p1, o1, p2, o2, seq = mm.group(1), mm.group(2), mm.group(3), mm.group(4), mm.group(5)
    vtype = _hgvs_type(rest)

    # ---- resolve positions to genomic coords
    def pos_to_genomic(p: str, o: str | None) -> int:
        star = p.startswith("*")
        num = int(p.lstrip("*"))
        if t.cdna_coding_start is None:
            if star:
                raise ManeError("'*' position on non-coding transcript")
            cdna = num
        else:
            sc = t.cdna_coding_start
            ec = t.cdna_coding_end
            if star:
                cdna = ec + num
            elif num > 0:
                cdna = sc + num - 1
            else:
                cdna = sc + num
        if o:
            off = int(o)
            # intronic offset relative to the exon boundary
            return _intron_pos_to_genomic(t, cdna, off)
        # c.*N is always 3'UTR base N. VEP writes c.*-N for the intron before
        # an exon that begins with the last stop-codon base; HGVS writes
        # c.<n>-N there (n = last stop-codon base): N bases into that intron.
        if star and num < 0:
            g = t.cdna_to_genomic(ec)
            i = t.find_exon_index(g)
            at_start = i is not None and (
                (t.strand == 1 and i > 0 and g == t.exons[i].start) or
                (t.strand == -1 and i < len(t.exons) - 1 and g == t.exons[i].end))
            if not at_start:
                raise ManeError(f"c.*-N without an intron before the last stop-codon base: {hgvsc}")
            return _intron_pos_to_genomic(t, ec, num)
        return t.cdna_to_genomic(cdna)

    g1 = pos_to_genomic(p1, o1)
    g2 = pos_to_genomic(p2, o2) if p2 is not None else g1

    # ---- build genomic variant
    if vtype in ("sub",):  # c.123A>B
        ref_base, alt_base = _parse_sub_alleles(rest)
        g = g1
        # verify ref base on transcript strand
        gref = fetch(g - 1, g)
        ref_t = ref_base
        if t.strand == -1:
            ref_t = revcomp(ref_base)
        if gref.upper() != ref_t.upper():
            raise ManeError(f"reference base mismatch at {hgvsc}")
        if t.strand == 1:
            return _normalize_output(genome, gname, chrom_out, g, ref_t, alt_base, fetch)
        return _normalize_output(genome, gname, chrom_out, g, ref_t, revcomp(alt_base), fetch)

    if vtype == "del":
        lo, hi = min(g1, g2), max(g1, g2)
        ref_seq = fetch(lo - 1, hi)
        # VCF-style: prepend the base before
        anchor = fetch(lo - 2, lo - 1)
        pos_out = lo - 1
        ref_out = anchor + ref_seq
        alt_out = anchor
        return _normalize_output(genome, gname, chrom_out, pos_out, ref_out, alt_out, fetch)

    if vtype == "dup":
        lo, hi = min(g1, g2), max(g1, g2)
        dup_seq = fetch(lo - 1, hi)
        if t.strand == 1:
            # copy is inserted right after the last duplicated base (between hi and hi+1)
            pos_out = hi
            ref_out = fetch(hi - 1, hi)  # base at 1-based hi
            alt_out = ref_out + dup_seq
        else:
            # minus strand: transcript p1..p2 maps to genomic hi..lo; the copy sits
            # after the last transcript base (genomic lo), i.e. between lo-1 and lo
            pos_out = lo - 1
            ref_out = fetch(lo - 2, lo - 1)
            alt_out = ref_out + dup_seq  # dup_seq is already in genomic orientation
        return _normalize_output(genome, gname, chrom_out, pos_out, ref_out, alt_out, fetch)

    if vtype == "ins":
        # insertion between the two flanking positions (adjacent in transcript)
        g_left = min(g1, g2)
        ins = seq.upper()
        if t.strand == -1:
            ins = revcomp(ins)
        # on + strand: insertion between g and g+1 (right of left base)
        anchor = fetch(g_left - 1, g_left)
        pos_out = g_left
        ref_out = anchor
        alt_out = anchor + ins
        return _normalize_output(genome, gname, chrom_out, pos_out, ref_out, alt_out, fetch)

    if vtype == "delins":
        lo, hi = min(g1, g2), max(g1, g2)
        anchor = fetch(lo - 2, lo - 1)
        pos_out = lo - 1
        ref_out = anchor + fetch(lo - 1, hi)
        alt_out = anchor + (seq.upper() if t.strand == 1 else revcomp(seq.upper()))
        return _normalize_output(genome, gname, chrom_out, pos_out, ref_out, alt_out, fetch)

    raise ManeError(f"unsupported HGVS type in {hgvsc}")


def _hgvs_type(rest: str) -> str:
    if re.search(r"delins[ACGT]+$", rest):
        return "delins"
    if re.search(r"ins[ACGT]+$", rest):
        return "ins"
    if re.search(r"dup$", rest):
        return "dup"
    if re.search(r"inv$", rest):
        return "inv"
    if re.search(r"del$", rest):
        return "del"
    if ">" in rest:
        return "sub"
    if "=" in rest:
        return "syn"
    return "?"


def _parse_sub_alleles(rest: str):
    m = re.search(r"([ACGT])>([ACGT])", rest.upper())
    if not m:
        raise ManeError(f"cannot parse substitution alleles: {rest}")
    return m.group(1), m.group(2)


def _apply_intron_offset(t: Transcript, cdna_boundary: int, off: int) -> int:
    """cDNA coord of an exon boundary + intron offset -> cDNA coord 'in the intron'.

    For to_genome we need the genomic position: find the boundary genomic position,
    then walk into the intron. Returns the cDNA-like key used by cdna_to_genomic only
    for exonic positions, so we return a synthetic negative marker handled by the
    caller via _intron_cdna_to_genomic.
    """
    raise ManeError("intronic positions handled via _intron_pos_to_genomic")


def _intron_pos_to_genomic(t: Transcript, cdna_boundary: int, off: int) -> int:
    """cDNA coord of the exon boundary adjacent to an intron + signed offset -> genomic."""
    # find the exon containing the boundary and the direction
    g = t.cdna_to_genomic(cdna_boundary)
    ex_i = t.find_exon_index(g)
    if ex_i is None:
        raise ManeError("boundary not exonic")
    if off > 0:
        # + offset: from the exon 3' end (transcript) into the following intron
        if t.strand == 1:
            # boundary is exon end; intron follows
            if ex_i + 1 < len(t.exons):
                return g + off
        else:
            if ex_i - 1 >= 0:
                return g - off
    else:
        # - offset: from the exon 5' end into the preceding intron
        if t.strand == 1:
            if ex_i - 1 >= 0:
                return g + off  # off is negative
        else:
            if ex_i + 1 < len(t.exons):
                return g - off
    # fallback: clamp into the intron if it exists
    return g + off if t.strand == 1 else g - off


def _normalize_output(genome: TwoBit, gname: str, chrom_out: str,
                      pos: int, ref: str, alt: str, fetch) -> tuple:
    """Left-align and minimize like ClinVar/gnomAD; chromosome without chr prefix."""
    def fetch_seq(start0: int, end0: int) -> str:
        return genome.fetch(gname, start0, end0)

    npos, nref, nalt = _normalize_allele(pos, ref, alt, fetch_seq)
    return (chrom_out, npos, nref, nalt)


# ----------------------------------------------------------------------------------------------- CLI


ANNOTATE_COLUMNS = ["input_id", "chrom", "pos", "ref", "alt", "gene", "hgnc_id",
                    "transcript", "refseq", "mane_status", "consequence", "hgvsc",
                    "hgvsp", "protein_start", "protein_end", "amino_acids", "exon",
                    "intron", "splice_distance"]
TO_GENOME_COLUMNS = ["input_id", "transcript", "hgvsc", "chrom", "pos", "ref", "alt"]


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "rt", encoding="utf-8", errors="replace", newline="")


def cmd_annotate(args) -> int:
    db = ManeDB.load(Path(args.mane_dir), Path(args.cache) if args.cache else None)
    genome = _CachedTwoBit(str(args.genome))
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n = n_err = 0
    with _open_text(Path(args.input)) as fin, \
            open(out_path, "w", encoding="utf-8", newline="") as fout:
        fout.write("\t".join(ANNOTATE_COLUMNS) + "\n")
        for line in fin:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            chrom, pos, vid, ref, alt = p[0], int(p[1]), p[2], p[3], p[4]
            for alt_allele in alt.split(","):  # multi-allelic: one row per ALT
                anns = annotate(db, genome, chrom, pos, ref, alt_allele)
                if not anns:
                    row = [""] * len(ANNOTATE_COLUMNS)
                    row[0], row[1], row[2], row[3], row[4] = vid, chrom, str(pos), ref, alt_allele
                    row[10] = "no_mane_transcript"
                    fout.write("\t".join(row) + "\n")
                    n += 1
                    continue
                n_err += sum(1 for a in anns if a.consequence == ["annotation_error"])
                for a in anns:
                    fout.write("\t".join(a.to_row(vid, chrom, str(pos), ref, alt_allele)) + "\n")
                n += 1
    genome.close()
    print(f"annotated variants: {n}", file=sys.stderr)
    print(f"annotation errors: {n_err}", file=sys.stderr)
    return 0


def cmd_to_genome(args) -> int:
    db = ManeDB.load(Path(args.mane_dir), Path(args.cache) if args.cache else None)
    genome = _CachedTwoBit(str(args.genome))
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n = ok = 0
    with _open_text(Path(args.input)) as fin, \
            open(out_path, "w", encoding="utf-8", newline="") as fout:
        fout.write("\t".join(TO_GENOME_COLUMNS) + "\n")
        rd = csv_reader(fin)
        for row in rd:
            vid, transcript, hgvsc = row.get("input_id", ""), row.get("transcript", ""), \
                row.get("hgvsc", "")
            n += 1
            if not hgvsc or not transcript:
                continue
            try:
                chrom, pos, ref, alt = to_genome(db, genome, transcript, hgvsc)
            except Exception as e:
                print(f"to-genome failed for {vid} {transcript} {hgvsc}: {e}",
                      file=sys.stderr)
                continue
            fout.write("\t".join([vid, transcript, hgvsc, chrom, str(pos), ref, alt]) + "\n")
            ok += 1
    genome.close()
    print(f"to-genome rows: {ok}/{n}", file=sys.stderr)
    return 0


def csv_reader(fin):
    """DictReader over a TSV with a header line."""
    import csv
    return csv.DictReader(fin, delimiter="\t")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="MANE transcript annotation (VEP-like)")
    sub = ap.add_subparsers(dest="command", required=True)

    a1 = sub.add_parser("annotate", help="annotate a VCF with MANE transcripts")
    a1.add_argument("input", help="input VCF (.vcf or .vcf.gz)")
    a1.add_argument("--mane-dir", required=True, help="directory with the MANE GFF/summary")
    a1.add_argument("--genome", required=True, help="2bit genome file")
    a1.add_argument("--cache", default=None, help="cache directory (optional)")
    a1.add_argument("-o", "--output", required=True, help="output TSV")
    a1.set_defaults(func=cmd_annotate)

    a2 = sub.add_parser("to-genome", help="HGVS c./n. on MANE transcripts -> genomic")
    a2.add_argument("input", help="input TSV with columns input_id, transcript, hgvsc")
    a2.add_argument("--mane-dir", required=True)
    a2.add_argument("--genome", required=True, help="2bit genome file")
    a2.add_argument("--cache", default=None)
    a2.add_argument("-o", "--output", required=True, help="output TSV")
    a2.set_defaults(func=cmd_to_genome)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
