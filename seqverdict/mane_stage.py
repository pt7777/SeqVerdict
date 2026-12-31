#!/usr/bin/env python3
"""SeqVerdict pre-stage 2: MANE transcript columns and the gene list (display only).

The run shows, next to the ClinVar columns, the MANE transcripts of each normalized allele
(mane.py: consequences and HGVS c./p. within 5000 bp of the variant) and whether the allele
lies in the region of a gene list file. Nothing of this goes into the classification of the
DNA model: the columns are display only, like the ClinVar columns.

Call from seqverdict_core.py (no own command line): the Run opens one Stage for each pass
(pre-check, run, Excel) via open_stage(). seqverdict_gui.py reads a chosen gene list with
read_gene_list() and deletes the cache with remove_cache(); the names and checksums of the two
MANE files for the download are in seqverdict_download.py.
"""
from __future__ import annotations

import hashlib
import re
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import seqverdict_core            # noqa: E402  (no circular import: loaded only inside functions)

# Value columns of the Variants sheet (after the status column; joined with "; " per shown transcript)
VALUE_COLUMNS = ("gene", "transcript", "refseq", "consequence", "hgvsc", "hgvsp")

# Consequences that do not describe the transcript itself; such entries are hidden unless
# nothing else would remain (mane.py calls them far away)
FAR = {"upstream_gene_variant", "downstream_gene_variant"}

GERMLINE_KNOWN = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
ONC_KNOWN = {"Oncogenic", "Likely oncogenic"}
_TIER = re.compile(r"Tier II?\b")

GFF_NAME = "MANE.GRCh38.v1.5.ensembl_genomic.gff.gz"
SUMMARY_NAME = "MANE.GRCh38.v1.5.summary.txt.gz"

NOT_USABLE = "not looked up: allele not usable"
REF_DIFFERENT_STATUS = "not looked up: REF does not match the genome"
NO_MANE = "not looked up: no MANE data"
HG19_STATUS = "not looked up: genome hg19 (MANE data are GRCh38)"
NO_TRANSCRIPT = "no MANE transcript within 5000 bp"

LIST_MAX_BYTES = 1_000_000               # all MANE symbols together have about 140 kB


class ManeStageError(seqverdict_core.CoreError):
    """Error with the MANE data or the gene list (message in English)."""


def _sha256(fpath) -> str:
    h = hashlib.sha256()
    with open(fpath, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def mane_files(mane_dir) -> tuple:
    """(GFF, summary) of the folder; both must exist for --mane auto."""
    d = Path(mane_dir)
    return d / GFF_NAME, d / SUMMARY_NAME


def is_mane_dir(mane_dir) -> bool:
    gff, summary = mane_files(mane_dir)
    return gff.is_file() and summary.is_file()


def auto_mane_dir() -> str:
    """Folder for --mane auto: <program folder>/mane if both MANE files are there, else ""."""
    d = seqverdict_core.program_folder() / "mane"
    return str(d) if is_mane_dir(d) else ""


def read_gene_list(fpath) -> list:
    """Symbols of the gene list file: one symbol per line, # comments, blank lines ignored,
    duplicates once. UTF-8, or UTF-16 with a byte order mark ("Unicode Text" of Excel).
    Raises ManeStageError when the file is missing, not readable or far too large."""
    p = Path(fpath)
    try:
        if p.stat().st_size > LIST_MAX_BYTES:
            raise ManeStageError(f"gene list is too large (over {LIST_MAX_BYTES // 1000} kB): {p}")
        raw = p.read_bytes()
        text = raw.decode("utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig")
    except FileNotFoundError:
        raise ManeStageError(f"gene list not found: {p}") from None
    except (OSError, UnicodeDecodeError) as ex:
        raise ManeStageError(f"gene list cannot be read: {p} ({ex})") from None
    symbols = []
    for line in text.splitlines():
        s = line.split("#")[0].strip()
        if s and s not in symbols:
            symbols.append(s)
    return symbols


def _load_db(mane_dir):
    """ManeDB of the folder; the cache folder <MANE folder>/cache is used when it can be
    created (ManeDB.load makes it), otherwise the data are loaded without a cache."""
    import mane
    cache = Path(mane_dir) / "cache"
    try:
        cache.mkdir(parents=True, exist_ok=True)
    except OSError:
        cache = None
    try:
        return mane.ManeDB.load(Path(mane_dir), cache_dir=cache)
    except OSError as ex:
        raise ManeStageError(f"MANE data cannot be read: {ex}") from None
    except (EOFError, zlib.error, ValueError, LookupError) as ex:         # e.g. an interrupted download
        raise ManeStageError("MANE data cannot be read, a file is incomplete or damaged (delete both files and "
                             f"download them again): {ex}") from None


def remove_cache(mane_dir) -> int:
    """Deletes what _load_db() keeps in <MANE folder>/cache, and the folder if nothing else is in
    it; returns the bytes freed. OSError (file in use) goes to the caller."""
    folder, freed = Path(mane_dir) / "cache", 0
    for p in [*folder.glob("mane_cache_v*.pkl"), *folder.glob("mane_cache_v*.tmp")]:
        freed += p.stat().st_size
        p.unlink()
    try:
        folder.rmdir()
    except OSError:
        pass                              # not there, or something else in it
    return freed


def _empty_status():
    return {"status": "", **{k: None for k in VALUE_COLUMNS}, "gene_list": None}


def _parts(val) -> list:
    """Parts of a display value (ClinVar joins several with "; ", the source with "|")."""
    return [p.strip() for p in re.split(r"[;|]", str(val or "")) if p.strip()]


def _known_position(cv: dict, genes: set) -> bool:
    """Known position rule: ClinVar gene of the listed genes and a known pathogenic
    classification in the germline, ONC or SCI field. cv is the clinvar_stage dict of
    the allele (gene: symbols joined with ", ")."""
    if not cv or not cv.get("gene"):
        return False
    clin_genes = {g.strip() for g in cv["gene"].split(",") if g.strip()}
    if not clin_genes & genes:
        return False
    if any(x in GERMLINE_KNOWN for x in _parts(cv.get("germline"))):
        return True
    if any(x in ONC_KNOWN for x in _parts(cv.get("onc"))):
        return True
    return any(_TIER.match(x) for x in _parts(cv.get("sci")))


def _load_gene_list(gene_list):
    """A gene list file as a gene_lists.GeneList (text list or Excel); its errors are
    ManeStageErrors, like the errors of read_gene_list()."""
    import gene_lists
    try:
        return gene_lists.load(Path(gene_list))
    except gene_lists.GeneListError as ex:
        raise ManeStageError(str(ex)) from None


class Stage:
    """One open MANE pass: MANE database, genome and gene list region for a run.
    for_allele() is called for every allele row of the pass; the results are cached per
    (normalized) allele, so a control run with several windows per allele annotates once."""

    def __init__(self, mane_dir, genome_folder, assembly, gene_list="", gene_pad=50):
        import mane
        self.mane_dir = Path(mane_dir)
        self.assembly = assembly
        self.gene_pad = gene_pad
        if not is_mane_dir(mane_dir):
            raise ManeStageError(f"not a MANE folder (expects {GFF_NAME} and {SUMMARY_NAME}): {mane_dir}")
        self.gff_sha = _sha256(self.mane_dir / GFF_NAME)
        self.db = _load_db(self.mane_dir)
        # the gene list is read and validated before the genome is opened, so a missing or
        # unusable list cannot leave the genome file open; a gene_lists.GeneList (an opened
        # Excel file, read once per Run) or a path of a text list (the GUI still passes one)
        self.symbols = []          # entries of the gene list (as written)
        self.found = set()         # matched MANE gene symbols
        self.not_found = []        # entries without a MANE match, and the cells of a panel
        self.mapped = []           # "FAM46C -> TENT5C (previous symbol)" per mapped entry
        self.label = ""           # label of the gene list (file, sheet, panels) or ""
        self.names = ""           # names version of hgnc_names.tsv, or "" without a list
        self.list_sha = ""
        self.spans = {}
        if gene_list:
            import gene_lists
            gl = gene_list if isinstance(gene_list, gene_lists.GeneList) else \
                _load_gene_list(gene_list)   # missing/unreadable file -> ManeStageError
            try:
                resolved = gene_lists.resolve(gl, {t.gene: t.hgnc_id for t in self.db.transcripts})
            except gene_lists.GeneListError as ex:
                raise ManeStageError(str(ex)) from None
            self.symbols = list(gl.entries) + list(gl.cells)
            self.found = set(resolved.genes)
            self.not_found = list(resolved.not_found)
            self.mapped = list(resolved.mapped)
            self.label = gl.label
            self.names = gene_lists.names_version()
            self.list_sha = gl.sha[:12]
            self.notes = list(gl.notes)
            if gl.sheet is not None and gl.sheet.panels:
                # a sheet whose "panel names" are gene symbols: the row with the panel names
                # is probably missing, so the genes were read as panel names
                upper = {t.gene.upper() for t in self.db.transcripts}
                hits = sum(1 for p in gl.sheet.panels if p.name.upper() in upper)
                if 2 * hits > len(gl.sheet.panels):
                    self.notes.append(f'Gene list, sheet "{gl.sheet.name}": most panel names are gene '
                                      "symbols, is the row with the panel names missing?")
            for t in self.db.transcripts:
                if t.gene in self.found:
                    self.spans.setdefault(t.chrom, []).extend(
                        (x.start - gene_pad, x.end + gene_pad) for x in t.exons)
        else:
            self.notes = []
        # hg19: MANE data are GRCh38, nothing is annotated (the gene list is still validated)
        self.genome = None if assembly == "hg19" else mane._CachedTwoBit(str(Path(genome_folder) / f"{assembly}.2bit"))
        self._cache = {}

    def close(self):
        if self.genome is not None:
            self.genome.close()
            self.genome = None
        self.db = None

    def region_of(self, chrom_key, pos, ref, alt) -> bool:
        """Gene list region: any base of the (normalized) allele lies in an exon of a listed
        gene, widened by gene_pad. chrom_key is the chrom_sort_key form (e.g. "chr17")."""
        if not self.found or self.assembly == "hg19":
            return False
        db_chrom = chrom_key if chrom_key.startswith("chr") else "chr" + chrom_key
        start = pos + (1 if ref[0] == alt[0] else 0)
        end = pos + len(ref) - 1
        if end < start:                          # insertion between the bases pos and pos+1
            start, end = pos, pos + 1
        return any(s <= end and e >= start for s, e in self.spans.get(db_chrom, ()))

    def for_allele(self, a, zb, assembly, cv=None) -> dict:
        """Everything the run needs for one allele: status, the six value columns and the
        gene list value. Call right after seqverdict_core.prepare(a, zb, assembly); for the
        known-position rule the clinvar_stage dict of the same allele (cv) is needed."""
        import mane
        import variant_notation as variants
        out_dir = _empty_status()
        if not a.scorable:
            out_dir["status"] = NOT_USABLE
            return out_dir
        if a.ref_check.startswith(seqverdict_core.REF_DIFFERENT):
            out_dir["status"] = REF_DIFFERENT_STATUS
            return out_dir
        if assembly == "hg19":
            out_dir["status"] = HG19_STATUS
            return out_dir
        pos, ref, alt = variants.normalize(a.pos, a.ref, a.alt,
                                            lambda s, e: zb.fetch(a.gname, s, e))
        key = (a.chrom, pos, ref, alt)
        hit = self._cache.get(key)
        if hit is None:
            anns = mane.annotate(self.db, self.genome, a.chrom, pos, ref, alt)
            near = [x for x in anns if not set(x.consequence) <= FAR]
            shown = sorted(near or anns, key=lambda x: (x.mane_status != "MANE_Select", x.gene, x.transcript))
            hit = []
            for x in shown:
                row = {k: getattr(x, k) for k in VALUE_COLUMNS}
                row["consequence"] = ",".join(row["consequence"])
                hit.append(row)
            self._cache[key] = hit
        if not hit:
            out_dir["status"] = NO_TRANSCRIPT
            if self.found:
                out_dir["gene_list"] = self._gene_list_value(a, pos, ref, alt, cv)
        else:
            # an error entry keeps the values of the correctly annotated transcripts: the
            # identity fields and the consequence term are filled like with "annotated",
            # only MANE_Status differs
            err = any(x["consequence"] == "annotation_error" for x in hit)
            out_dir["status"] = "annotation error" if err else "annotated"
            for k in VALUE_COLUMNS:
                vals = [x[k] or "-" for x in hit]
                if any(v != "-" for v in vals):
                    out_dir[k] = "; ".join(vals)
            if self.found:
                out_dir["gene_list"] = self._gene_list_value(a, pos, ref, alt, cv)
        return out_dir

    def _gene_list_value(self, a, pos, ref, alt, cv):
        """Gene_List of a looked-up allele: in scope / in scope (known position) / outside."""
        import variant_notation as variants
        if self.region_of(variants.chrom_sort_key(a.chrom), pos, ref, alt):
            return "in scope"
        if _known_position(cv, self.found):
            return "in scope (known position)"
        return "outside"


def open_stage(mane_dir, genome_folder, assembly, gene_list="", gene_pad=50) -> Stage:
    """Stage of a pass; raises ManeStageError (a CoreError) when the folder is not a MANE
    folder or the gene list is unusable. gene_list is a gene_lists.GeneList or a path of a
    text list."""
    if not is_mane_dir(mane_dir):
        raise ManeStageError(f"not a MANE folder (expects {GFF_NAME} and {SUMMARY_NAME}): {mane_dir}")
    return Stage(mane_dir, genome_folder, assembly, gene_list=gene_list, gene_pad=gene_pad)


def for_allele(stage, a, zb, assembly, cv=None) -> dict:
    """Columns of one allele like clinvar_stage.for_allele(): stage None = no MANE data
    (only the status column is filled then)."""
    if stage is not None:
        return stage.for_allele(a, zb, assembly, cv)
    out_dir = _empty_status()
    if not a.scorable:
        out_dir["status"] = NOT_USABLE
    elif a.ref_check.startswith(seqverdict_core.REF_DIFFERENT):
        out_dir["status"] = REF_DIFFERENT_STATUS
    else:
        out_dir["status"] = NO_MANE
    return out_dir
