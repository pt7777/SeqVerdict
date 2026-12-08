#!/usr/bin/env python3
"""SeqVerdict 0.5.6, pre-stage 1: local ClinVar index (SQLite) and the "unambiguous" rule.

Source is the ClinVar VCF for GRCh38 from NCBI (weekly, about 200 MB). The index sits at
<sources>/clinvar/<fileDate>/clinvar.sqlite; several versions may coexist. The build takes about a
minute once, every query is then a fast SQLite lookup.

Rule "unambiguous" (V1, germline field CLNSIG only): exactly one row in the index, CLNSIG one of the
six values Pathogenic, Likely_pathogenic, Pathogenic/Likely_pathogenic, Benign, Likely_benign,
Benign/Likely_benign, at least 2 review stars (CLNREVSTAT) and no contradiction from the somatic
fields ONC/SCI. P/LP counts as likely pathogenic, B/LB as likely benign (cautious). ONC and SCI are
ClinVar's own somatic fields and appear only as source values, never as a SeqVerdict class.

Call:
  python clinvar_stage.py build <clinvar.vcf.gz> [--sources DIR] [--assembly hg38.2bit] [--rebuild]
  python clinvar_stage.py download [--sources DIR] [--assembly hg38.2bit]
  python clinvar_stage.py status [--sources DIR]
  python clinvar_stage.py query <index.sqlite|auto> <17-7675088-C-T> … [--assembly hg38.2bit] [--sources DIR]
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import os
import re
import shutil
import sqlite3
import sys
import urllib.error
import urllib.parse
import urllib.request
import zlib
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import seqverdict_core                      # noqa: E402  (no circular import: seqverdict_core loads us only inside functions)
import seqverdict_download                     # noqa: E402
import variant_notation as variants   # noqa: E402

# Review stars per CLNREVSTAT, as in the first ClinVar evaluation.
# test_clinvar_stage.py checks that the two copies stay equal.
# Copy instead of import, because the measuring script does not belong in the package.
STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
}
STARS_SOMATIC = dict(STARS, **{"criteria_provided,_multiple_submitters": 2})

SCHEMA = 2
URL_BASE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38"
LICENSE_TEXT = ("ClinVar, NCBI: https://www.ncbi.nlm.nih.gov/clinvar/ ; terms: "
          "https://www.ncbi.nlm.nih.gov/home/about/policies/")
BASES = re.compile(r"^[ACGTN]+$")
# Class from CLNSIG when "unambiguous"; P/LP -> likely pathogenic, B/LB -> likely benign.
# Changeable in one place.
CLASS_FROM_CLINVAR = {
    "Pathogenic": "pathogenic",
    "Likely_pathogenic": "likely pathogenic",
    "Pathogenic/Likely_pathogenic": "likely pathogenic",
    "Benign": "benign",
    "Likely_benign": "likely benign",
    "Benign/Likely_benign": "likely benign",
}
_P_SIDE = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
_B_SIDE = {"Benign", "Likely_benign", "Benign/Likely_benign"}
_ONC_B = {"Benign", "Likely_benign", "Benign/Likely_benign"}
_ONC_P = {"Oncogenic", "Likely_oncogenic", "Oncogenic/Likely_oncogenic"}
COLUMNS = ("chrom", "pos", "ref", "alt", "variation_id", "clnsig", "stars", "onc", "onc_stars", "sci", "sci_stars",
           "gene")
_INSERT_BLOCK = 50_000                   # rows per INSERT block (measured)
_NAME_DATE = re.compile(r"^clinvar_(\d{4})(\d{2})(\d{2})\.vcf\.gz$")
_DATE = re.compile(r"\d{4}-\d{2}-\d{2}")


class ClinVarIndexError(seqverdict_core.CoreError):
    """Error in the ClinVar index (build or open), message in English."""


def _info_fields(info: str) -> dict:
    d = {}
    for part in info.split(";"):
        k, _, v = part.partition("=")
        d[k] = v
    return d


def _gene(geneinfo):
    """Gene symbols from GENEINFO (KRAS:3845|X:1 -> KRAS|X), or None."""
    if not geneinfo or geneinfo == ".":
        return None
    symbols = [t.split(":", 1)[0] for t in geneinfo.split("|") if t.split(":", 1)[0]]
    return "|".join(symbols) or None


def _empty():
    """Display values and rule result when there is no hit."""
    return {"status": "", "class_name": "", "normalized": "", "germline": None, "stars": None, "onc": None,
            "onc_stars": None, "sci": None, "sci_stars": None, "variation_id": None, "gene": None}


# ------------------------------------------------------------------------------------------------- Build
def _checksums(fpath):
    """(md5, sha256) of the file in a single pass."""
    m, s = hashlib.md5(), hashlib.sha256()
    with open(fpath, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            m.update(block)
            s.update(block)
    return m.hexdigest(), s.hexdigest()


def _check_header(vcf: Path):
    """(fileDate, error message). Header must be ClinVar for GRCh38 and have a fileDate."""
    try:
        header = seqverdict_core.read_header(vcf)
    except seqverdict_core.CoreError as ex:
        return None, f"not a ClinVar VCF for GRCh38: {ex}"
    source, reference, date_str = "", "", ""
    for z in header.meta:
        if z.startswith("##source="):
            source = z[9:]
        elif z.startswith("##reference="):
            reference = z[12:]
        elif z.startswith("##fileDate="):
            date_str = z[11:].strip()
    if source != "ClinVar" or reference != "GRCh38":
        return None, f"not a ClinVar VCF for GRCh38: ##source={source or '(missing)'} " \
                     f"##reference={reference or '(missing)'}"
    if not date_str:
        return None, f"not a ClinVar VCF for GRCh38: ##fileDate is missing in {vcf.name}"
    if not _DATE.fullmatch(date_str):        # V1-G: becomes a folder name, so never a path
        return None, f"not a ClinVar VCF for GRCh38: unexpected ##fileDate={date_str[:40]} in {vcf.name}"
    return date_str, ""


def _normalize_with_genome(zb, chrom, pos, ref, alt, cnt):
    """Check REF against the genome and normalise a non-SNV. If REF does not match (or the
    chromosome is missing): take it unchanged and count it (ref_different), never normalise halfway."""
    gname = seqverdict_core.genome_name(chrom, zb)
    if gname is None or pos - 1 + len(ref) > zb.length(gname):
        cnt["ref_different"] += 1
        return pos, ref, alt
    if zb.fetch(gname, pos - 1, pos - 1 + len(ref)) != ref:
        cnt["ref_different"] += 1
        return pos, ref, alt
    fresh = variants.normalize(pos, ref, alt, lambda s, e: zb.fetch(gname, s, e))
    if fresh != (pos, ref, alt):
        cnt["changed"] += 1
    return fresh


def build_index(vcf, sources, assembly=None, url="", md5="", fresh=False, progress_cb=None, cancel_event=None) -> Path:
    """Build the index from a ClinVar VCF (GRCh38) (or return the finished one) and deliver the path.
    assembly = path to hg38.2bit: then every non-SNV is normalised; with fresh=True always rebuild."""
    vcf = Path(vcf)
    sources = Path(sources)
    if not vcf.is_file():
        raise ClinVarIndexError(f"ClinVar VCF not found: {vcf}")
    date_str, err = _check_header(vcf)
    if err:
        raise ClinVarIndexError(err)
    md5_file, sha256 = _checksums(vcf)
    if md5 and md5.lower() != md5_file:
        raise ClinVarIndexError(f"md5 wrong for {vcf.name}: given {md5}, the file has {md5_file}; no index was built")
    target_path = sources / "clinvar" / date_str / "clinvar.sqlite"
    if not fresh and target_path.is_file():
        try:
            with ClinVarIndex(target_path) as present:
                if present.meta.get("sha256") == sha256:
                    return target_path           # this version is already built
        except ClinVarIndexError:
            pass                          # broken or wrong schema: rebuild
    target_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = target_path.with_name(target_path.name + ".tmp")
    size = vcf.stat().st_size
    report = seqverdict_download._throttled(progress_cb or seqverdict_download._none_text)
    cnt = {"lines": 0, "without_alt": 0, "not_mappable": 0, "changed": 0, "ref_different": 0}
    zb = seqverdict_core.TwoBit(assembly) if assembly else None
    con = None
    try:
        tmp.unlink(missing_ok=True)       # V1-G: leftover of a build killed hard (otherwise "table meta already exists")
        con = sqlite3.connect(tmp)
        con.executescript(f"""
            PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;
            CREATE TABLE meta(name TEXT PRIMARY KEY, value TEXT) WITHOUT ROWID;
            CREATE TABLE v(chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, variation_id INTEGER, clnsig TEXT, stars INTEGER,
                           onc TEXT, onc_stars INTEGER, sci TEXT, sci_stars INTEGER, gene TEXT,
                           PRIMARY KEY(chrom, pos, ref, alt, variation_id)) WITHOUT ROWID;
        """)
        buffer = []
        with open(vcf, "rb") as raw_f, gzip.GzipFile(fileobj=raw_f, mode="rb") as gz:
            for line in io.TextIOWrapper(gz, encoding="utf-8", errors="replace", newline=""):
                if cancel_event is not None and cancel_event.is_set():
                    raise seqverdict_core.Cancelled()
                z = line.rstrip("\r\n")
                if not z or z.startswith("#"):
                    continue
                cnt["lines"] += 1
                fields = z.split("\t")
                if len(fields) < 8:
                    cnt["not_mappable"] += 1
                    continue
                alt, vid_s, ref = fields[4], fields[2], fields[3]
                if alt in (".", ""):
                    cnt["without_alt"] += 1
                    continue
                if "," in alt or not vid_s.isdigit() or not BASES.match(ref) or not BASES.match(alt) \
                        or not fields[1].isdigit():
                    cnt["not_mappable"] += 1
                    continue
                chrom = variants.chrom_sort_key(fields[0])
                pos, vid = int(fields[1]), int(vid_s)
                if zb is not None and not (len(ref) == 1 and len(alt) == 1):
                    pos, ref, alt = _normalize_with_genome(zb, fields[0], pos, ref, alt, cnt)
                i = _info_fields(fields[7])
                buffer.append((chrom, pos, ref, alt, vid,
                               i.get("CLNSIG") or None,
                               None if "CLNREVSTAT" not in i else STARS.get(i.get("CLNREVSTAT", ""), 0),
                               i.get("ONC") or None,
                               None if "ONCREVSTAT" not in i else STARS_SOMATIC.get(i.get("ONCREVSTAT", ""), 0),
                               i.get("SCI") or None,
                               None if "SCIREVSTAT" not in i else STARS_SOMATIC.get(i.get("SCIREVSTAT", ""), 0),
                               _gene(i.get("GENEINFO"))))
                if len(buffer) >= _INSERT_BLOCK:
                    con.executemany("INSERT OR IGNORE INTO v VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", buffer)
                    buffer.clear()
                report("building", raw_f.tell(), size)
        if buffer:
            con.executemany("INSERT OR IGNORE INTO v VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", buffer)
        variants_n = con.execute("SELECT count(*) FROM v").fetchone()[0]
        multiple = con.execute("SELECT count(*) FROM (SELECT chrom, pos, ref, alt FROM v GROUP BY "
                               "chrom, pos, ref, alt HAVING count(DISTINCT variation_id) > 1)").fetchone()[0]
        meta = {
            "source": "ClinVar", "version": date_str, "file_path": vcf.name,
            "md5": md5_file, "sha256": sha256, "bytes": str(size), "url": url or "",
            "reference": "GRCh38", "built_at": datetime.now().astimezone().isoformat(timespec="seconds"),
            "program": f"{seqverdict_core.PROGRAM} {seqverdict_core.VERSION}", "schema": str(SCHEMA),
            "lines": str(cnt["lines"]), "variants": str(variants_n), "without_alt": str(cnt["without_alt"]),
            "not_mappable": str(cnt["not_mappable"]), "multi_keys": str(multiple),
            "normalized": "yes" if zb is not None else "no",
            "assembly": Path(assembly).name if assembly else "", "normalization_changed": str(cnt["changed"]),
            "ref_different": str(cnt["ref_different"]), "license_info": LICENSE_TEXT,
        }
        con.executemany("INSERT INTO meta VALUES (?,?)", sorted(meta.items()))
        con.commit()
        con.close()
        con = None
        os.replace(tmp, target_path)
    except BaseException as ex:
        if con is not None:
            con.close()
        tmp.unlink(missing_ok=True)      # never leave a half-built index behind
        if isinstance(ex, sqlite3.Error):  # V1-G (review): e.g. disk full, locked file
            raise ClinVarIndexError(f"the search index could not be written ({ex}); check the free disk space "
                              f"(about 300 MB) in {target_path.parent}") from None
        raise
    finally:
        if zb is not None:
            zb.close()
    return target_path


# ----------------------------------------------------------------------------------------------- Read
class ClinVarIndex:
    """Read-only access to the ClinVar index. Checks the schema; on errors the hint to rebuild the
    ClinVar data."""

    def __init__(self, fpath):
        self.fpath = Path(fpath)
        uri = self.fpath.resolve().as_uri() + "?mode=ro"     # spaces and umlauts stay valid
        self._con = None
        try:
            self._con = sqlite3.connect(uri, uri=True)
            meta = dict(self._con.execute("SELECT name, value FROM meta").fetchall())
        except sqlite3.Error as ex:
            self.close()                # otherwise the file stays open (then it cannot be deleted on Windows)
            raise ClinVarIndexError(f"ClinVar index {self.fpath} is not readable ({ex}); rebuild the ClinVar data "
                              "(clinvar_stage.py build or download)") from None
        if meta.get("schema") != str(SCHEMA):
            self.close()
            raise ClinVarIndexError(f"ClinVar index {self.fpath} has schema {meta.get('schema') or '(none)'}, this "
                              f"SeqVerdict needs schema {SCHEMA}; rebuild the ClinVar data")
        self.meta = meta

    def lookup(self, chrom_key, pos, ref, alt) -> list:
        """All rows for one key (chrom in ClinVar spelling, pos/ref/alt normalised)."""
        sql = "SELECT chrom, pos, ref, alt, variation_id, clnsig, stars, onc, onc_stars, sci, sci_stars, gene " \
              "FROM v WHERE chrom=? AND pos=? AND ref=? AND alt=?"
        return [dict(zip(COLUMNS, z)) for z in self._con.execute(sql, (chrom_key, pos, ref, alt))]

    def close(self):
        if self._con is not None:
            self._con.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()


def _conflict(sig, onc, sci) -> bool:
    """Germline on the P side and somatic fields on the B side (or the other way round)."""
    oncs = {t for t in (onc or "").split("|") if t}
    scis = [t for t in (sci or "").split("|") if t]
    if sig in _P_SIDE:
        return bool(oncs & _ONC_B) or any(t.startswith("Tier_IV") for t in scis)
    if sig in _B_SIDE:
        return bool(oncs & _ONC_P) or any(t.startswith(("Tier_I_", "Tier_II_")) for t in scis)
    return False


def _text_or_number(values_list):
    """Display value across all rows: one number/text, several joined with "; ", None when the field is missing."""
    if not values_list:
        return None
    if len(values_list) == 1:
        return values_list[0]
    return "; ".join(str(w) for w in values_list)


def score(hits: list) -> dict:
    """Rule "unambiguous" (V1, germline field only) across all rows of one key; plus the display
    values (source values with spaces instead of underscores, several rows joined)."""
    out_dir = _empty()
    if hits:
        out_dir["germline"] = _text_or_number([t["clnsig"].replace("_", " ") for t in hits if t["clnsig"]])
        out_dir["stars"] = _text_or_number([t["stars"] for t in hits if t["stars"] is not None])
        out_dir["onc"] = _text_or_number([t["onc"].replace("_", " ") for t in hits if t["onc"]])
        out_dir["onc_stars"] = _text_or_number([t["onc_stars"] for t in hits if t["onc_stars"] is not None])
        out_dir["sci"] = _text_or_number([t["sci"].replace("_", " ") for t in hits if t["sci"]])
        out_dir["sci_stars"] = _text_or_number([t["sci_stars"] for t in hits if t["sci_stars"] is not None])
        out_dir["variation_id"] = hits[0]["variation_id"] if len(hits) == 1 else "; ".join(str(t["variation_id"]) for t in hits)
        gene = list(dict.fromkeys(g for t in hits for g in (t["gene"] or "").split("|") if g))
        out_dir["gene"] = ", ".join(gene) or None
    if not hits:
        out_dir["status"] = "not in ClinVar"
        return out_dir
    if len(hits) > 1:
        out_dir["status"] = "not clear: several ClinVar records"
        return out_dir
    t = hits[0]
    sig = t["clnsig"]
    if not sig:
        out_dir["status"] = "not clear: no germline classification"
        return out_dir
    if sig == "Uncertain_significance":
        out_dir["status"] = "not clear: VUS"
        return out_dir
    if sig.startswith("Conflicting"):
        out_dir["status"] = "not clear: conflicting"
        return out_dir
    if sig not in CLASS_FROM_CLINVAR:
        out_dir["status"] = "not clear: other ClinVar term"
        return out_dir
    if (t["stars"] or 0) < 2:
        out_dir["status"] = "not clear: fewer than 2 stars"
        return out_dir
    if _conflict(sig, t["onc"], t["sci"]):
        out_dir["status"] = "not clear: somatic fields contradict"
        return out_dir
    out_dir["status"] = "clear"
    out_dir["class_name"] = CLASS_FROM_CLINVAR[sig]
    return out_dir


def for_allele(index, a, zb, assembly) -> dict:
    """Everything the run needs for one allele: status, class, normalized (text from key_text
    or empty) and the display values. Call right after seqverdict_core.prepare(a, zb, assembly); index may be
    None. Alleles that are too long are looked up too (the model cannot handle them, ClinVar maybe)."""
    out_dir = _empty()
    if not a.scorable:
        out_dir["status"] = "not looked up: allele not usable"
        return out_dir
    if a.ref_check.startswith(seqverdict_core.REF_DIFFERENT):
        out_dir["status"] = "not looked up: REF does not match the genome"
        return out_dir
    pos, ref, alt = variants.normalize(a.pos, a.ref, a.alt, lambda s, e: zb.fetch(a.gname, s, e))
    chrom = variants.chrom_sort_key(a.chrom)
    out_dir["normalized"] = variants.key_text(chrom, pos, ref, alt)
    if index is None:
        out_dir["status"] = "not looked up: no ClinVar data"
        return out_dir
    if assembly == "hg19":
        out_dir["status"] = "not looked up: genome hg19 (ClinVar data are GRCh38)"
        return out_dir
    res = score(index.lookup(chrom, pos, ref, alt))
    res["normalized"] = out_dir["normalized"]      # evaluate() does not know about the normalisation
    out_dir.update(res)
    return out_dir


# ------------------------------------------------------------------------------------------- Versions
def installed(sources) -> list:
    """Installed ClinVar versions, newest first. Per entry version, fpath and (schema and meta)
    or err; a folder without an index counts with err."""
    base = Path(sources) / "clinvar"
    out_dir = []
    if not base.is_dir():
        return out_dir
    for front in sorted((p for p in base.iterdir() if p.is_dir()), key=lambda p: p.name, reverse=True):
        fpath = front / "clinvar.sqlite"
        entry = {"version": front.name, "fpath": str(fpath)}
        if not fpath.is_file():
            entry["err"] = "clinvar.sqlite is missing (index not built yet or incomplete)"
        else:
            try:
                with ClinVarIndex(fpath) as ix:
                    entry["schema"] = ix.meta.get("schema", "")
                    entry["meta"] = dict(ix.meta)
            except ClinVarIndexError as ex:
                entry["err"] = str(ex)
        out_dir.append(entry)
    return out_dir


def newest_index(sources):
    """Path of the valid index of the newest version, or None."""
    for e in installed(sources):
        if "meta" in e:
            return Path(e["fpath"])
    return None


def delete_version(sources, version) -> int:
    """Deletes only <sources>/clinvar/<version>/ and returns the bytes freed."""
    if not version or "/" in version or "\\" in version or version in (".", ".."):
        return 0                          # not a path component: never delete outside clinvar/
    front = Path(sources) / "clinvar" / version
    free_space = 0
    if front.is_dir():
        for p in front.rglob("*"):
            if p.is_file():
                free_space += p.stat().st_size
        shutil.rmtree(front)
    return free_space


def versions(sources) -> list:
    """V1-G (download window): for each folder under <sources>/clinvar/, newest first, the fields from installed()
    plus valid (index readable), gz (path of the finished ClinVar VCF next to it or ""), part (leftover .part of a
    download) and bytes (everything in the folder)."""
    out_dir = []
    for e in installed(sources):
        front = Path(e["fpath"]).parent
        try:
            files_list = [p for p in front.rglob("*") if p.is_file()]
            sizes = [p.stat().st_size for p in files_list]
        except OSError:                  # V1-G (review): folder is disappearing right now (another program)
            continue
        e["valid"] = "meta" in e
        e["gz"] = next((str(p) for p in sorted(files_list) if _NAME_DATE.fullmatch(p.name)), "")
        e["part"] = any(p.name.endswith(seqverdict_download.PART) for p in files_list)
        e["bytes"] = sum(sizes)
        out_dir.append(e)
    return out_dir


# -------------------------------------------------------------------------------------------- Download
def _md5_line(text: str):
    """(md5, filename) from clinvar.vcf.gz.md5; in the md5sum form or "MD5 (name) = sum"."""
    m = re.search(r"^MD5\s*\(([^)]+)\)\s*=\s*([0-9a-fA-F]{32})", text, re.M)
    if m:
        name, checksum = m.group(1).strip(), m.group(2)
    else:
        m = re.search(r"^([0-9a-fA-F]{32})\s+(\S+)", text, re.M)
        if not m:
            raise seqverdict_download.DownloadError(f"unexpected content in the ClinVar md5 file: "
                                          f"\"{text[:100].strip()}\"")
        checksum, name = m.group(1), m.group(2)
    name = name.lstrip("*").replace("\\", "/").rsplit("/", 1)[-1]   # NCBI writes an internal path in front
    if not _NAME_DATE.fullmatch(name):
        raise seqverdict_download.DownloadError(f"unexpected file name in the ClinVar md5 file: {name}")
    return checksum, name


def _head_size(op, url, timeout):
    """Content-Length of a HEAD request, or None."""
    with op.open(urllib.request.Request(url, method="HEAD"), timeout=timeout) as r:
        length = r.headers.get("Content-Length")
        return int(length) if length and length.isdigit() else None


def newest_file(opener=None, basis_url=URL_BASE, timeout=30) -> seqverdict_download.Entry:
    """Newest ClinVar VCF from NCBI as a catalog entry (read the md5 file, size via HEAD request).
    If the dated file answers with 404, clinvar.vcf.gz applies (the md5 check during download catches a
    change of week)."""
    op = opener or seqverdict_download._opener()
    basis_url = basis_url.rstrip("/")
    try:
        with op.open(urllib.request.Request(basis_url + "/clinvar.vcf.gz.md5"), timeout=timeout) as r:
            text = r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as ex:
        ex.close()
        raise seqverdict_download.DownloadError(f"The server answered {ex.code} {ex.reason} for the ClinVar md5 file."
                                      ) from None
    except (urllib.error.URLError, OSError) as ex:
        raise seqverdict_download.DownloadError(f"No connection to {urllib.parse.urlparse(basis_url).hostname}: "
                                      f"{seqverdict_download._network_text(ex)}") from None
    checksum, name = _md5_line(text)
    url = f"{basis_url}/{name}"
    try:
        size = _head_size(op, url, timeout)
        if size is None:
            raise seqverdict_download.DownloadError(f"The server gives no size for the ClinVar file ({url}).")
    except urllib.error.HTTPError as ex:
        ex.close()
        if ex.code != 404:
            raise seqverdict_download.DownloadError(f"The server answered {ex.code} {ex.reason} for {url}.") from None
        url = basis_url + "/clinvar.vcf.gz"          # current week already rotated away: the fixed address
        try:
            size = _head_size(op, url, timeout)
        except urllib.error.HTTPError as ex2:
            ex2.close()
            raise seqverdict_download.DownloadError(f"The server answered {ex2.code} {ex2.reason} for {url}.") from None
        if size is None:
            raise seqverdict_download.DownloadError(f"The server gives no size for the ClinVar file ({url}).")
    return seqverdict_download.Entry(key_str="clinvar", kind="source", file_path=name, bytes=size, algo="md5",
                                checksum=checksum, url=url, title_text="ClinVar (NCBI), GRCh38",
                                note="Weekly file from NCBI, about 200 MB; the index is built once.")


def download_and_build(sources, assembly=None, progress_cb=None, cancel_event=None, opener=None) -> Path:
    """Download the newest ClinVar VCF (resumable, md5-checked) and build the index; returns the path.
    If a valid index with this md5 is already there, nothing is downloaded."""
    sources = Path(sources)
    e = newest_file(opener=opener)
    m = _NAME_DATE.fullmatch(e.file_path)
    version = f"{m.group(1)}-{m.group(2)}-{m.group(3)}"          # YYYY-MM-DD from the filename
    folder = sources / "clinvar" / version
    fpath = folder / "clinvar.sqlite"
    if fpath.is_file():
        try:
            with ClinVarIndex(fpath) as ix:
                if ix.meta.get("md5") == e.checksum:
                    return fpath
        except ClinVarIndexError:
            pass
    try:
        seqverdict_download.download_entry(e, folder, progress_cb=progress_cb, cancel_event=cancel_event, opener=opener)
    except seqverdict_download.Cancelled:
        raise seqverdict_core.Cancelled() from None    # the run only knows seqverdict_core.Cancelled
    return build_index(folder / e.file_path, sources, assembly=assembly, url=e.url, md5=e.checksum,
                      progress_cb=progress_cb, cancel_event=cancel_event)


def adopt_file(vcf, sources, assembly=None, progress_cb=None, cancel_event=None) -> Path:
    """V1-G ("Use a file…"): copy an existing ClinVar VCF (e.g. loaded in a browser) to
    <sources>/clinvar/<fileDate>/clinvar_<YYYYMMDD>.vcf.gz and build the index; returns the path.
    The header is checked before copying: another VCF (such as a patient VCF) is never copied.
    progress_cb(phase, n, total) with phase 'copy', then 'building'."""
    vcf, sources = Path(vcf), Path(sources)
    if not vcf.is_file():
        raise ClinVarIndexError(f"file not found: {vcf}")
    try:
        date_str, err = _check_header(vcf)
    except (OSError, EOFError, zlib.error, UnicodeDecodeError) as ex:
        date_str, err = None, f"not a ClinVar VCF for GRCh38 ({type(ex).__name__}: {ex})"
    if err:
        raise ClinVarIndexError(f"{vcf.name}: {err}")
    target_path = sources / "clinvar" / date_str / f"clinvar_{date_str.replace('-', '')}.vcf.gz"
    target_path.parent.mkdir(parents=True, exist_ok=True)
    equal = target_path.is_file() and os.path.samefile(vcf, target_path)
    if not equal:
        try:
            _, part = seqverdict_download._copy(vcf, target_path, None, seqverdict_download._throttled(progress_cb or
                                                                                         seqverdict_download._none_text), cancel_event)
        except seqverdict_download.Cancelled:
            raise seqverdict_core.Cancelled() from None
        except OSError as ex:            # V1-G (review): drive gone, disk full; the .part is already deleted
            raise ClinVarIndexError(f"{vcf.name} could not be copied ({ex.strerror or ex}); nothing was changed. "
                              "Try again, or copy the file to the local disk first.") from None
        os.replace(part, target_path)
    try:
        return build_index(target_path, sources, assembly=assembly, progress_cb=progress_cb, cancel_event=cancel_event)
    except (EOFError, zlib.error, gzip.BadGzipFile) as ex:
        raise ClinVarIndexError(f"{vcf.name} is damaged or incomplete ({ex}); no index was built. Download it again "
                          "or use \"Download\".") from None


# ------------------------------------------------------------------------------------------ Command line
def _sources_arg(val: str) -> Path:
    return Path(val) if val else seqverdict_core.program_folder() / "sources"


def _query_value(fpath, key_str, zb):
    """(meta, chrom, assessment) for a key chrom-pos-ref-alt (normalised with --assembly)."""
    parts = key_str.split("-")
    if len(parts) != 4 or not parts[1].isdigit() or not BASES.fullmatch(parts[2]) \
            or not BASES.fullmatch(parts[3]):
        raise ClinVarIndexError(f'invalid key "{key_str}", expected chromosome-position-REF-ALT '
                          "(e.g. 17-7675088-C-T)")
    chrom, pos, ref, alt = parts[0], int(parts[1]), parts[2].upper(), parts[3].upper()
    if zb is not None:
        gname = seqverdict_core.genome_name(chrom, zb)
        if gname:
            pos, ref, alt = variants.normalize(pos, ref, alt, lambda s, e: zb.fetch(gname, s, e))
    chrom = variants.chrom_sort_key(chrom)
    with ClinVarIndex(fpath) as ix:
        return ix.meta, chrom, score(ix.lookup(chrom, pos, ref, alt))


def _stars_text(n):
    return f"{n} star" + ("" if n == 1 else "s")


def _yes_no_en(val):
    """meta "normalized" as yes/no for the output."""
    return {"yes": "yes", "no": "no"}.get(val, val)


def main(argv=None) -> int:
    try:
        sys.stdout.reconfigure(errors="replace")
    except (AttributeError, ValueError):
        pass
    ap = argparse.ArgumentParser(description="ClinVar index for SeqVerdict: build, download, show status, "
                                             "queries")
    sub = ap.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build", help="Build the index from a ClinVar VCF (GRCh38)")
    b.add_argument("vcf")
    b.add_argument("--sources", default="", help="sources folder (default: <program>/sources)")
    b.add_argument("--assembly", default="", help="hg38.2bit, to normalise indels")
    b.add_argument("--rebuild", dest="fresh", action="store_true", help="rebuild the existing index of this version")
    l = sub.add_parser("download", help="download the newest ClinVar VCF and build the index")
    l.add_argument("--sources", default="", help="sources folder (default: <program>/sources)")
    l.add_argument("--assembly", default="", help="hg38.2bit, to normalise indels")
    s = sub.add_parser("status", help="show the installed ClinVar versions")
    s.add_argument("--sources", default="", help="sources folder (default: <program>/sources)")
    a = sub.add_parser("query", help="look up the key chrom-pos-ref-alt in the index")
    a.add_argument("index", help="path to the index file or auto (newest under --sources)")
    a.add_argument("key_str", nargs="+")
    a.add_argument("--assembly", default="", help="hg38.2bit, to normalise before the lookup")
    a.add_argument("--sources", default="", help="for index=auto (default: <program>/sources)")
    args = ap.parse_args(argv)
    sources = _sources_arg(args.sources)
    try:
        if args.command == "build":
            fpath = build_index(args.vcf, sources, assembly=args.assembly or None, fresh=args.fresh)
            with ClinVarIndex(fpath) as ix:
                m = ix.meta
            print(f"built {fpath}")
            print(f"file date {m['version']}, {m['variants']} variants, {m['lines']} lines, "
                  f"normalized: {_yes_no_en(m['normalized'])}" + (f" with {m['assembly']}" if m["assembly"] else "")
                  + f", changed by normalization: {m['normalization_changed']}, REF not matching: "
                    f"{m['ref_different']}, without ALT: {m['without_alt']}, not mappable: "
                    f"{m['not_mappable']}, keys with several IDs: {m['multi_keys']}")
            return 0
        if args.command == "download":
            fpath = download_and_build(sources, assembly=args.assembly or None)
            print(f"ready {fpath}")
            return 0
        if args.command == "status":
            entries = installed(sources)
            print(f"sources folder: {sources}")
            if not entries:
                print("no ClinVar data installed (clinvar_stage.py download)")
                return 0
            for e in entries:
                if "err" in e:
                    print(f"{e['version']}: ERROR {e['err']}")
                    continue
                m = e["meta"]
                print(f"{e['version']}: {m['variants']} variants, schema {e['schema']}, built {m['built_at']} "
                      f"by {m['program']}, normalized: {_yes_no_en(m['normalized'])}"
                      + (f" with {m['assembly']}" if m["assembly"] else "") + f", file {m['file_path']}, md5 {m['md5']}")
            print(f"newest: {newest_index(sources)}")
            return 0
        # query
        fpath = Path(args.index)
        if str(args.index) == "auto":
            fpath = newest_index(sources)
            if fpath is None:
                print(f"ERROR: no valid ClinVar index in {sources}")
                return 1
        zb = seqverdict_core.TwoBit(args.assembly) if args.assembly else None
        try:
            for key_str in args.key_str:
                meta, chrom, res = _query_value(fpath, key_str, zb)
                print(f"{key_str}")
                print(f"  status: {res['status']}")
                if res["class_name"]:
                    print(f"  class: {res['class_name']}")
                if res["germline"]:
                    print(f"  germline classification: {res['germline']} ({_stars_text(res['stars'])})")
                if res["onc"]:
                    print(f"  oncogenicity (ClinVar term): {res['onc']}"
                          + (f" ({_stars_text(res['onc_stars'])})" if res["onc_stars"] is not None else ""))
                if res["sci"]:
                    print(f"  somatic clinical impact (ClinVar term): {res['sci']}"
                          + (f" ({_stars_text(res['sci_stars'])})" if res["sci_stars"] is not None else ""))
                if res["variation_id"] is not None:
                    print(f"  ClinVar variation ID: {res['variation_id']}")
                if res["gene"]:
                    print(f"  gene: {res['gene']}")
            print(f"index: {fpath}, file date {meta.get('version', '?')}, {meta.get('variants', '?')} variants")
        finally:
            if zb is not None:
                zb.close()
        return 0
    except (ClinVarIndexError, seqverdict_core.CoreError, seqverdict_download.DownloadError, OSError) as ex:
        print(f"ERROR: {ex}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
