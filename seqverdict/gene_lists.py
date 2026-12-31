#!/usr/bin/env python3
"""Gene lists of a run: text files with one symbol per line, or Excel files with gene panels.

A laboratory keeps its panels in one Excel file: a sheet with one column per panel, the panel
name above the genes, often with old gene names. gene_lists.load() reads such a file or a
plain text list, resolve() finds the MANE gene behind every name, with the previous and
newer symbols of hgnc_names.tsv. The reader of the result must be able to
check everything: which file, sheet and panel, which name became which gene, what was not
found. A gene must never get lost silently, and nothing is guessed silently.

Called by seqverdict_core.py and mane_stage.py. The graphical interface opens an Excel file as
PanelBook, shows its sheets and panels, and takes the chosen ones with from_book().
"""
from __future__ import annotations

import datetime
import hashlib
import io
import re
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import seqverdict_core            # noqa: E402  (no circular import: core does not import this module)

# an Excel file is a zip file and starts with these bytes; the older .xls format (also used by
# password-protected files) starts with a compound document header
ZIP_MAGIC = b"PK\x03\x04"
XLS_MAGIC = bytes.fromhex("d0cf11e0a1b11ae1")

BOOK_MAX_BYTES = 20_000_000               # an Excel file with panels is not larger
LIST_MAX_BYTES = 1_000_000                # plain text list; all MANE symbols together have about 140 kB

NAMES_FILE = HERE / "hgnc_names.tsv"      # previous and newer symbols of the MANE genes
NAME_KINDS = ("previous", "newer")

# invisible characters that sneak into copied gene names, and dashes that look like a hyphen
INVISIBLE = dict.fromkeys(map(ord, "\u200b\u200c\u200d\u2060\ufeff\u00ad"))
DASHES = dict.fromkeys(map(ord, "\u2010\u2011\u2012\u2013\u2014\u2015\u2212"), "-")


class GeneListError(seqverdict_core.CoreError):
    """Every error of this module: an unusable gene list file or the names file."""


def tidy(text) -> str:
    """Cleaned form of a name or a cell text: without the invisible characters, dashes as
    hyphen, every run of whitespace (also a line break or a no-break space) as one blank,
    without surrounding blanks. An empty result is an empty cell."""
    return " ".join(str(text).translate(INVISIBLE).translate(DASHES).split())


def is_workbook(path) -> bool:
    """Excel file or text list? The first bytes decide, not the file name. Raises
    GeneListError when the file is missing or unreadable, when it is an old .xls file or
    protected by a password, or when it is an Excel file over the size limit."""
    p = Path(path)
    try:
        with open(p, "rb") as f:
            head = f.read(8)
        size = p.stat().st_size
    except FileNotFoundError:
        raise GeneListError(f"gene list not found: {p}") from None
    except OSError as ex:
        raise GeneListError(f"gene list cannot be read: {p} ({ex})") from None
    if head == XLS_MAGIC:
        raise GeneListError(f"gene list cannot be read: {p} (old .xls format or protected by a password; "
                            "save it as .xlsx without a password)")
    if head[:4] == ZIP_MAGIC:
        if size > BOOK_MAX_BYTES:
            raise GeneListError(f"gene list is too large (over {BOOK_MAX_BYTES // 1_000_000} MB): {p}")
        return True
    return False


class GeneList:
    """The gene list of a run, as the pre-check has shown it: the entries (cleaned names),
    the cells that hold something else than text, warnings, and for an Excel file the sheet
    they come from. The file itself is not needed any more."""

    def __init__(self, label, sha, entries, cells, notes, sheet):
        self.label = label               # file name, with sheet and panels for an Excel file
        self.sha = sha                   # SHA-256 of the file, 64 hex digits
        self.entries = list(entries)     # cleaned names, each once, in the order found
        self.cells = list(cells)         # cells that hold no text, with address and reason
        self.notes = list(notes)         # warnings about the file or the sheet
        self.sheet = sheet               # PanelSheet of an Excel file, None for a text list

    @property
    def count(self):
        """Number of symbols the list holds: entries plus the other cells."""
        return len(self.entries) + len(self.cells)


def _load_text(p) -> GeneList:
    """A plain text list: one symbol per line, # comments, blank lines ignored, duplicates
    once. UTF-8, or UTF-16 with a byte order mark ("Unicode Text" of Excel)."""
    try:
        if p.stat().st_size > LIST_MAX_BYTES:
            raise GeneListError(f"gene list is too large (over {LIST_MAX_BYTES // 1000} kB): {p}")
        raw = p.read_bytes()
        text = raw.decode("utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig")
    except FileNotFoundError:
        raise GeneListError(f"gene list not found: {p}") from None
    except (OSError, UnicodeDecodeError) as ex:
        raise GeneListError(f"gene list cannot be read: {p} ({ex})") from None
    entries, seen = [], set()
    for line in text.splitlines():
        s = tidy(line.split("#")[0])
        if s and s not in seen:
            seen.add(s)
            entries.append(s)
    if not entries:
        raise GeneListError(f"gene list contains no gene symbol: {p.name}")
    return GeneList(p.name, hashlib.sha256(raw).hexdigest(), entries, [], [], None)


def _read_names() -> tuple:
    """(version, rows) of hgnc_names.tsv, a row = [name, HGNC ID, kind]. A file that is missing,
    cut off or changed is an error: with a part of the names, genes would be reported as not
    found although the program knows them."""
    try:
        text = NAMES_FILE.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as ex:
        raise GeneListError(f"gene names file cannot be read: {NAMES_FILE} ({ex})") from None
    lines = text.splitlines()
    version = re.fullmatch(r"# (HGNC \d{4}-\d\d-\d\d)", lines[0]) if lines else None
    head, *rows = [x.split("\t") for x in lines if not x.startswith("#")] or [[]]
    if version is None or head != ["name", "hgnc_id", "kind"] or not rows or not text.endswith("\n") \
            or any(len(r) != 3 or r[2] not in NAME_KINDS for r in rows):
        raise GeneListError(f"gene names file is damaged or incomplete: {NAMES_FILE}")
    return version.group(1), rows


def names_version() -> str:
    """Version of hgnc_names.tsv, e.g. "HGNC 2026-12-01"."""
    return _read_names()[0]


def _content(cell, formula) -> tuple:
    """(text, other) of a cell: the cleaned text of a text cell, or what else the cell holds,
    with its address, e.g. "B5 (date 2026-09-09)"; ("", "") for an empty cell, also when it
    holds only blanks. formula = the cell holds a formula: without a stored value it looks
    like an empty cell."""
    v = cell.value
    if v is None:
        return "", f"{cell.coordinate} (formula without a stored value)" if formula else ""
    if cell.data_type == "e":
        other = f"error value {v}"
    elif isinstance(v, str):
        return tidy(v), ""
    elif isinstance(v, (int, float)) and not isinstance(v, bool):
        other = f"number {_number(v)}"
    elif isinstance(v, datetime.date):                 # also a datetime
        other = f"date {v:%Y-%m-%d}"
    else:
        other = f"value {v}"
    return "", f"{cell.coordinate} ({other})"


def _number(v) -> str:
    """A number as text, a whole number without decimals."""
    return str(int(v) if isinstance(v, float) and v.is_integer() else v)


class Panel:
    """One column of a sheet: the panel name, its column letter, the text cells below the
    header row as entries, and the cells that hold something else than text."""

    def __init__(self, name, column):
        self.name = name                 # cleaned panel name
        self.column = column             # column letter, e.g. "B"
        self.entries = []                # cleaned names of the text cells
        self.cells = []                  # cells that hold no text, with address and reason


class PanelSheet:
    """One sheet of an Excel file, read once: its header row, the panels (one per named
    column) and the columns that hold genes without a panel name above them."""

    def __init__(self, name, rows, formulas):
        self.name = name
        self.header_row = 0              # from 1; 0 = no row with panel names found
        self.panels, self.unnamed = [], []
        used = {}                        # column -> {row: (text, other)} of its non-empty cells
        for r, row in enumerate(rows, 1):
            for c, cell in enumerate(row, 1):
                content = _content(cell, (r, c) in formulas)
                if any(content):
                    used.setdefault(c, {})[r] = content
        # the header row is the first row in which more than half of the used columns contain
        # text; numbers and error values above the names (e.g. a row that counts) are no text
        for r in range(1, len(rows) + 1):
            if 2 * sum(bool(col.get(r, ("", ""))[0]) for col in used.values()) > len(used):
                self.header_row = r
                break
        if not self.header_row:
            return
        header = rows[self.header_row - 1]
        for c, col in sorted(used.items()):
            below = [content for r, content in sorted(col.items()) if r > self.header_row]
            panel = Panel(_panel_name(header[c - 1].value) if c <= len(header) else "", _column_letter(c))
            if panel.name:
                # the same entry twice counts once, order = first occurrence
                panel.entries = list(dict.fromkeys(text for text, _ in below if text))
                panel.cells = [other for _, other in below if other]
                self.panels.append(panel)
            elif below:
                self.unnamed.append(panel.column)


def _panel_name(value) -> str:
    """Cleaned panel name of a header cell, "" for an empty one; a whole number without decimals (500)."""
    if value is None:
        return ""
    is_number = isinstance(value, (int, float)) and not isinstance(value, bool)
    return tidy(_number(value) if is_number else value)


def _column_letter(index) -> str:
    """1-based column index as a letter (1 -> "A")."""
    from openpyxl.utils import get_column_letter
    return get_column_letter(index)


class PanelBook:
    """An opened Excel file with gene panels. The file is read into memory once (the
    laboratory must be able to save its file while the program runs); the sheets are
    read on first use, then kept."""

    def __init__(self, path):
        p = Path(path)
        if not is_workbook(p):               # missing, unreadable, old .xls, too large
            raise GeneListError(f"gene list cannot be read: {p} (not an Excel file)")
        try:
            raw = p.read_bytes()
        except OSError as ex:
            raise GeneListError(f"gene list cannot be read: {p} ({ex})") from None
        self.path = p
        self.sha = hashlib.sha256(raw).hexdigest()
        self._data = raw
        self._sheets = {}                    # name -> PanelSheet, read on first use
        self.sheet_names = self._load_sheet_names()

    def _load_sheet_names(self) -> list:
        """Sheet names in workbook order, without chart sheets."""
        from openpyxl import load_workbook
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                wb = load_workbook(io.BytesIO(self._data), read_only=True)
                names = [ws.title for ws in wb.worksheets]
                wb.close()
            except Exception as ex:                            # noqa: BLE001  openpyxl raises nearly anything
                raise GeneListError(f"gene list cannot be read: {self.path} ({ex})") from None
        return names

    def sheet(self, name) -> PanelSheet:
        """One sheet of the file, read on first use, then kept."""
        if name not in self._sheets:
            if name not in self.sheet_names:
                names_text = ", ".join("\"" + s + "\"" for s in self.sheet_names)
                raise GeneListError(f'gene list {self.path.name} has no sheet "{name}" (sheets: {names_text})')
            self._sheets[name] = self._read_sheet(name)
        return self._sheets[name]

    def _read_sheet(self, name) -> PanelSheet:
        """One sheet, cell by cell. Two loads are needed: with data_only=True a formula
        without a stored value looks like an empty cell, only the second load without
        stored values shows it. read_only reads only the sheet you ask for (real files
        have many sheets and thousands of formulas), but the stored sheet size can be
        wrong, so reset_dimensions() before reading; rows can then have different
        lengths."""
        from openpyxl import load_workbook
        rows, formulas = [], set()
        for data_only in (True, False):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    wb = load_workbook(io.BytesIO(self._data), read_only=True, data_only=data_only)
                    ws = wb[name]
                    ws.reset_dimensions()
                    if data_only:
                        rows = [list(r) for r in ws.iter_rows()]
                    else:
                        formulas = {(c.row, c.column) for r in ws.iter_rows() for c in r if c.data_type == "f"}
                    wb.close()
                except Exception as ex:                        # noqa: BLE001  a damaged file raises nearly anything
                    raise GeneListError(f"gene list cannot be read: {self.path} ({ex})") from None
        return PanelSheet(name, rows, formulas)


def _quote(text) -> str:
    return '"' + str(text) + '"'


def _dedup(items):
    """The same item twice counts once: keep the first occurrence, also when it was given
    in different spellings."""
    out, seen = [], set()
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def load(path, panels=(), sheet="") -> GeneList:
    """The gene list of a file: a text list, or the chosen panels of an Excel file.
    panels are the panel names as given by the user (cleaned, exact then ignoring case,
    the same name twice once); sheet is the sheet name, "" = the only sheet of the file."""
    p = Path(path)
    if panels or sheet:
        if not is_workbook(p):
            raise GeneListError(f"panels need an Excel file as gene list: {p.name}")
        return _load_panels(p, panels, sheet)
    if is_workbook(p):
        # no panel named: take the named or only sheet, then tell its panels
        return _load_panels(p, (), sheet)
    return _load_text(p)


def _load_panels(p, panels, sheet) -> GeneList:
    """The chosen panels of an Excel file; every reason why there are none is an error."""
    return from_book(PanelBook(p), panels, sheet)


def from_book(book, panels, sheet="") -> GeneList:
    """Like load() for an Excel file that is already open (the graphical interface shows its
    panels first): the list comes from the contents that were shown."""
    p = book.path
    if sheet:
        s = book.sheet(sheet)                 # unknown sheet -> GeneListError
    else:
        if len(book.sheet_names) > 1:
            names = ", ".join(_quote(x) for x in book.sheet_names)
            raise GeneListError(f"gene list {p.name} has several sheets, name one: {names}")
        if not book.sheet_names:
            raise GeneListError(f"gene list cannot be read: {p} (no sheet)")
        s = book.sheet(book.sheet_names[0])
    if not s.panels and s.header_row == 0:
        raise GeneListError(f'sheet "{s.name}" has no panels (expected: one column per panel, '
                            "the panel name above the genes)")
    if not panels:
        names = ", ".join(_quote(x.name) for x in s.panels)
        raise GeneListError(f"gene list {p.name} is an Excel file, name at least one panel: "
                            f'sheet "{s.name}" has {names}')
    wanted = []                              # cleaned names, each once, in the order given
    for name in panels:
        c = tidy(name)
        if c not in wanted:
            wanted.append(c)
    chosen = []                               # Panel objects in the order given by the user
    for name in wanted:
        exact = [x for x in s.panels if x.name == name]
        if not exact:
            lower = [x for x in s.panels if x.name.lower() == name.lower()]
            if not lower:
                names = ", ".join(_quote(x.name) for x in s.panels)
                raise GeneListError(f'sheet "{s.name}" has no panel {_quote(name)} '
                                    f"(panels: {names})")
            exact = lower
        if len(exact) > 1:
            cols = ", ".join(x.column for x in exact)
            raise GeneListError(f"panel {_quote(name)} is there twice in sheet {_quote(s.name)} "
                                f"(columns {cols})")
        chosen.append(exact[0])
    chosen = _dedup(chosen)                  # the same panel twice counts once
    entries, cells, seen = [], [], set()
    for panel in chosen:
        for e in panel.entries:
            if e not in seen:
                seen.add(e)
                entries.append(e)
        for c in panel.cells:
            if c not in cells:
                cells.append(c)
    if not entries and not cells:
        raise GeneListError(f"gene list contains no gene symbol: {_label(p.name, s, chosen)}")
    names = ", ".join(_quote(x.name) for x in chosen)
    gl = GeneList(_label(p.name, s, chosen), book.sha, entries, cells, [], s)
    if s.unnamed:
        gl.notes.append(f'Gene list, sheet "{s.name}": columns without a panel name are not used: '
                        + ", ".join(s.unnamed))
    return gl


def _label(file_name, sheet, chosen) -> str:
    """Label of a gene list: the file name, for an Excel file with sheet and panels in
    the order given by the user."""
    names = ", ".join(_quote(x.name) for x in chosen)
    word = "panels" if len(chosen) > 1 else "panel"
    return f'{file_name}, sheet "{sheet.name}", {word} {names}'


class _Names:
    """Which MANE gene a name means: the MANE symbols, their upper-case forms and the
    previous and newer symbols of hgnc_names.tsv (only those whose HGNC ID is in MANE)."""

    def __init__(self, mane_ids):
        self.ids = mane_ids
        self.any_case = {g.upper(): g for g in mane_ids}
        by_id = {i: g for g, i in mane_ids.items() if i}
        self.other = {}
        for name, hgnc_id, kind in _read_names()[1]:
            if hgnc_id in by_id:
                self.other[name.upper()] = (by_id[hgnc_id], f"{kind} symbol")

    def one(self, name):
        """(gene, how) of a single name; how = "" or "case" or "previous/newer symbol"."""
        if name in self.ids:
            return name, ""
        if name.upper() in self.any_case:
            return self.any_case[name.upper()], "case"
        return self.other.get(name.upper(), (None, ""))


class Resolved:
    """Result of resolve(): the MANE genes of the list, one text per mapped entry and the
    texts of everything that was not found."""

    def __init__(self, genes, mapped, not_found):
        self.genes = genes                  # MANE symbols, each once, in the order found
        self.mapped = mapped                # "FAM46C -> TENT5C (previous symbol)" per entry
        self.not_found = not_found          # entries and cells without a MANE gene


def resolve(gene_list, mane_ids) -> Resolved:
    """The MANE genes behind the entries of a gene list, with a text per entry that was not
    a MANE symbol itself and the texts of everything that was not found. mane_ids maps each
    MANE symbol to its HGNC ID."""
    names = _Names(mane_ids)
    genes, mapped, not_found = [], [], []
    for e in gene_list.entries:
        gene, how = names.one(e)
        if gene is None:
            # not a symbol itself: look at its words (remarks in brackets left out)
            words = [w for w in re.split(r"[\s,;/+&|]+", re.sub(r"\([^)]*\)|\[[^\]]*\]", " ", e)) if w]
            hits = [names.one(w) for w in words]
            found = {g for g, _ in hits if g}
            if len(found) > 1:
                not_found.append(f"{e} (several genes in one entry)")
                continue
            elif hits and hits[0][0] is not None:
                gene = hits[0][0]
                how = "first word" + (f", {hits[0][1]}" if hits[0][1] else "")
        if gene is None:
            not_found.append(e)
        else:
            if gene not in genes:
                genes.append(gene)
            if how:
                mapped.append(f"{e} -> {gene} ({how})")
    not_found += list(gene_list.cells)
    if not genes:
        raise GeneListError("no symbol of the gene list was found in MANE: " + "; ".join(not_found))
    return Resolved(genes, mapped, not_found)
