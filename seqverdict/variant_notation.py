#!/usr/bin/env python3
"""SeqVerdict 0.5.6, pre-stage 1: notations of variants (chromosome, normalization, VAF/depth).

- chrom_sort_key: chromosome in ClinVar notation (17, X, Y, MT), so VCF and index use the same.
- normalize: shortest, left-aligned notation like in ClinVar and gnomAD (Tan et al. 2015,
  "Unified representation of genetic variants"). The same notation in VCF and ClinVar index is the
  prerequisite for hits; ClinVar and gnomAD align left, VCF callers often not.
- key_text: chromosome-position-REF-ALT like in gnomAD, e.g. 17-7675088-C-T.
- vaf_depth: display values from the VCF line (only for display, no decision).

Pure functions without reference to files; fetch_seq() returns the reference bases from the genome.
"""
from __future__ import annotations

import re

_BASES = re.compile(r"^[ACGTN]+$")
# block size for fetching bases during normalization: big enough for long repeats, small enough to cache
BLOCK = 100


def chrom_sort_key(chrom: str) -> str:
    """Chromosome in ClinVar notation: chr17/17/CHR17 -> 17, chrX/x -> X, chrM/M/MT/chrMT -> MT.
    Anything else: a leading chr (case irrelevant) removed, otherwise unchanged."""
    c = chrom[3:] if chrom[:3].lower() == "chr" else chrom
    if c.isdigit():
        return c
    u = c.upper()
    if u == "X":
        return "X"
    if u == "Y":
        return "Y"
    if u in ("M", "MT"):
        return "MT"
    return c


def normalize(pos: int, ref: str, alt: str, fetch_seq, block: int = BLOCK):
    """Shortest, left-aligned notation (Tan et al. 2015). fetch_seq(start0, end0) returns the
    reference bases [start0, end0), 0-based, cut at the chromosome boundaries; pos is 1-based.

    1. As long as both alleles end with the same base: remove. If an allele becomes empty, put the
       reference base left of it in front of both and pos - 1. At position 1 the step ends early (VCF anchor rule).
    2. Then remove common first bases, as long as both alleles are at least 2 bases long.
    SNVs need no fetch_seq; otherwise the bases are fetched in blocks, not base by base."""
    if len(ref) == 1 and len(alt) == 1:
        return pos, ref, alt
    cache, from_, until = "", 0, -1         # cache covers the 1-based positions [from, to]

    def base_at(p):
        # reference base at 1-based position p, from the cache or fetched as a block
        nonlocal cache, from_, until
        if not cache or not from_ <= p <= until:
            cache = fetch_seq(max(0, p - block), p)
            from_, until = p - len(cache) + 1, p
            if not cache:
                return ""               # left of the chromosome (should not occur at pos 1)
        return cache[p - from_]

    while ref and alt and ref[-1] == alt[-1]:
        if len(ref) == 1 or len(alt) == 1:
            if pos == 1:
                break                   # no room on the left: the right base stays as anchor (VCF rule)
            left = base_at(pos - 1)
            if not left:
                break                   # chromosome boundary reached
            ref, alt, pos = left + ref[:-1], left + alt[:-1], pos - 1
        else:
            ref, alt = ref[:-1], alt[:-1]
    while len(ref) >= 2 and len(alt) >= 2 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def key_text(chrom_key: str, pos: int, ref: str, alt: str) -> str:
    """chromosome-position-REF-ALT like in gnomAD, e.g. 17-7675088-C-T."""
    return f"{chrom_key}-{pos}-{ref}-{alt}"


def _number(val):
    """number from a VCF value (int, if integral) or None, if it is not a number."""
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    return int(f) if f.is_integer() else f


def _format_value(fields, key_tuple):
    """value of a FORMAT key of the first sample (column 10) or None, if it is missing or is "."."""
    if len(fields) < 10:
        return None
    key_str = fields[8].split(":") if len(fields) > 8 else []
    sample = fields[9].split(":")
    for i, k in enumerate(key_str):
        if k == key_tuple and i < len(sample) and sample[i] not in ("", "."):
            return sample[i]
    return None


def _info_value(fields, key_tuple):
    """Value of an INFO key (first hit) or None."""
    if len(fields) < 8:
        return None
    for part in fields[7].split(";"):
        if part.startswith(key_tuple + "="):
            return part[len(key_tuple) + 1:]
    return None


def vaf_depth(fields, old_index: int):
    """(vaf, depth, note) for the ALT allele old_index (0 = first ALT) from the first sample (column 10).
    Depth: FORMAT DP, else sum of AD or CLCAD2 over all alleles, else INFO DP.
    VAF: FORMAT AF (Number=A), else allele reads (AD or CLCAD2, entry old_index + 1) / depth.
    ".", empty or missing values count as missing (without note); a non-number gives a note.
    INFO AF is never read (in germline callers that is the genotype frequency, not a VAF)."""
    notes = []

    def notice(text):
        if text not in notes:
            notes.append(text)

    # depth
    depth = None
    w = _format_value(fields, "DP")
    if w is not None:
        depth = _number(w)
        if depth is None:
            notice("depth not readable")
    else:
        w = _format_value(fields, "AD") or _format_value(fields, "CLCAD2")
        if w is not None:
            parts = [_number(x) for x in w.split(",")]
            if any(t is None for t in parts):
                notice("depth not readable")
            else:
                depth = sum(parts)
        else:
            w = _info_value(fields, "DP")
            if w is not None:
                depth = _number(w)
                if depth is None:
                    notice("depth not readable")

    # allele reads for this ALT (Number=R: first REF, then each ALT)
    reads = None
    for key_tuple in ("AD", "CLCAD2"):
        w = _format_value(fields, key_tuple)
        if w is None:
            continue
        parts = w.split(",")
        if old_index + 1 < len(parts) and parts[old_index + 1] not in ("", "."):
            reads = _number(parts[old_index + 1])
            if reads is None:
                notice("VAF not readable")
        break

    # VAF
    vaf = None
    af_unreadable = False         # only an unreadable AF value prevents the fallback, "."/missing does not
    w = _format_value(fields, "AF")
    if w is not None:
        parts = w.split(",")
        if old_index < len(parts) and parts[old_index] not in ("", "."):
            vaf = _number(parts[old_index])
            if vaf is None:
                af_unreadable = True
                notice("VAF not readable")
    if vaf is None and not af_unreadable and reads is not None and depth is not None and depth > 0:
        vaf = reads / depth
    return vaf, depth, "; ".join(notes)
