#!/usr/bin/env python3
"""Tests for the gene list module of SeqVerdict (gene_lists.py: text lists and Excel
panels, name cleaning, resolution of old gene names via hgnc_names.tsv).

Call: python test_gene_lists.py -v

Synthetic data only: the workbooks are built with openpyxl in temp folders; the
resolution tests use the previous/newer symbols of the real hgnc_names.tsv (the file of
the program folder). For the two cases openpyxl cannot write itself (a formula with a
stored value, a wrong stored dimension), the XML of the saved workbook is patched via
zipfile.
"""
from __future__ import annotations

import hashlib
import io
import sys
import tempfile
import unittest
import unittest.mock
import warnings
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gene_lists as G                    # noqa: E402

from openpyxl import Workbook             # noqa: E402
from openpyxl.chart import BarChart, Reference    # noqa: E402

# a cut-down MANE: the symbols of hgnc_names.tsv stand for these HGNC IDs, so the
# resolution tests work without loading a real MANE database
TENT5C_ID = "HGNC:24712"     # FAM46C is a previous symbol of TENT5C
KMT2A_ID = "HGNC:7132"       # MLL is a previous symbol of KMT2A
TMEM199_ID = "HGNC:26742"    # ASPNAT is a newer symbol of TMEM199
MANE_IDS = {"TENT5C": TENT5C_ID, "KMT2A": KMT2A_ID, "TMEM199": TMEM199_ID,
            "MET": "HGNC:4276", "KRAS": "HGNC:6407", "NRAS": "HGNC:7989",
            "JAK2": "HGNC:6192", "NPM1": "HGNC:7616", "NKX2-1": "HGNC:11825", "TTF1": "HGNC:12397"}


def patch_sheet_xml(fpath, old, new) -> None:
    """Rewrite the XML of the first worksheet of a saved workbook (openpyxl cannot write a
    formula with a stored value or a wrong stored dimension itself). old must be there exactly
    once, otherwise the test would run on an unchanged file."""
    with zipfile.ZipFile(fpath) as z:
        items = [(i, z.read(i.filename)) for i in z.infolist()]
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for info, data in items:
            if info.filename == "xl/worksheets/sheet1.xml":
                if data.count(old) != 1:
                    raise AssertionError(f"{old} is there {data.count(old)} times")
                data = data.replace(old, new)
            z.writestr(info, data)
    fpath.write_bytes(out.getvalue())


def build_book(path, sheets: dict, header_row: int = 1, title_rows: int = 0) -> Path:
    """Save a workbook with one column per given panel: {panel name: [cells below the
    header]}; title_rows writes that many unnamed text rows above the header."""
    wb = Workbook()
    first = True
    for name, (panel_names, columns) in sheets.items():
        ws = wb.active if first else wb.create_sheet()
        first = False
        ws.title = name
        for r in range(title_rows):
            ws.cell(row=r + 1, column=1, value=f"note above {r}")
        row0 = title_rows + header_row
        for c, panel in enumerate(panel_names, 1):
            ws.cell(row=row0, column=c, value=panel)
        longest = max((len(cells) for cells in columns), default=0)
        for i in range(longest):
            for c, cells in enumerate(columns, 1):
                if i < len(cells):
                    ws.cell(row=row0 + 1 + i, column=c, value=cells[i])
    wb.save(path)
    return path


def build_panel_book(path) -> Path:
    """The main test workbook: two panels with entries of every kind."""
    build_book(path, {"Panels": (["Solid A", "Blood"], [
        ["TP53", "KRAS", "FAM46C", "MLL (KMT2A)", "MET Exon 14", "NOTAGENE1", "KRAS"],
        ["NPM1", "JAK2", 12, "KRAS/NRAS"],
    ])})
    return path


class BookBase(unittest.TestCase):
    """One temp folder per test; helpers to build workbooks and text lists."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def text_list(self, name: str, text: str) -> Path:
        p = self.tmp / name
        p.write_text(text, encoding="utf-8")
        return p

    def error_of(self, fn, *args, **kw) -> str:
        with self.assertRaises(G.GeneListError) as cm:
            fn(*args, **kw)
        return str(cm.exception)


class TestNamesFile(unittest.TestCase):
    """hgnc_names.tsv itself: version line, only previous/newer kinds, no name twice."""

    def test_version_line(self):
        self.assertEqual(G.names_version(), "HGNC 2026-12-01")

    def test_rows(self):
        lines = (HERE / "hgnc_names.tsv").read_text(encoding="utf-8").splitlines()
        self.assertEqual(lines[0], "# HGNC 2026-12-01")
        seen, n = {}, 0
        for line in lines[1:]:
            if line.startswith("#") or line == "name\thgnc_id\tkind":
                continue
            f = line.split("\t")
            self.assertEqual(len(f), 3, line)
            self.assertIn(f[2], ("previous", "newer"), line)
            self.assertRegex(f[1], r"^HGNC:\d+$", line)
            key = f[0].upper()
            self.assertNotIn(key, seen, f"{line} and {seen.get(key)}")
            seen[key] = line
            n += 1
        self.assertGreater(n, 8000)
        self.assertEqual(n, len(lines) - 5)     # four comment lines and the header

    def test_missing_file(self):
        with unittest.mock.patch.object(G, "NAMES_FILE", Path("/does/not/exist.tsv")):
            with self.assertRaises(G.GeneListError) as cm:
                G._read_names()
        self.assertTrue(str(cm.exception).startswith(
            "gene names file cannot be read: /does/not/exist.tsv ("))

    def test_damaged_file(self):
        """Without a check, the genes behind the lost names would only be reported as not found."""
        text = (HERE / "hgnc_names.tsv").read_text(encoding="utf-8")
        row = "FAM46C\tHGNC:24712\tprevious"
        self.assertEqual(text.count(row), 1)
        columns = "\nname\thgnc_id\tkind\n"
        head = text[:text.index(columns) + len(columns)]
        with tempfile.TemporaryDirectory() as td:
            bad = Path(td) / "bad.tsv"
            for what, damaged in (("empty", ""), ("no version line", text.split("\n", 1)[1]), ("no names", head),
                                  ("cut off within a row", text[:text.index(row) + 9]),
                                  ("cut off at the end of a row", text[:text.index(row) + len(row)]),
                                  ("a field is missing", text.replace(row, "FAM46C\tHGNC:24712")),
                                  ("unknown kind", text.replace(row, "FAM46C\tHGNC:24712\tprev"))):
                with self.subTest(what), unittest.mock.patch.object(G, "NAMES_FILE", bad):
                    bad.write_text(damaged, encoding="utf-8")
                    gl = G.GeneList("x.txt", "", ["KRAS"], [], [], None)
                    for call in (G.names_version, lambda: G.resolve(gl, MANE_IDS)):
                        with self.assertRaises(G.GeneListError) as cm:
                            call()
                        self.assertEqual(str(cm.exception), f"gene names file is damaged or incomplete: {bad}")


class TestTidy(unittest.TestCase):
    """Cleaning of names: invisible characters, dashes, whitespace runs."""

    def test_invisible_characters(self):
        for ch in ("\u200b", "\u200c", "\u200d", "\u2060", "\ufeff", "\u00ad"):
            self.assertEqual(G.tidy(f"A{ch}BC"), "ABC", hex(ord(ch)))

    def test_dashes(self):
        for ch in ("\u2010", "\u2011", "\u2012", "\u2013", "\u2014", "\u2015", "\u2212"):
            self.assertEqual(G.tidy(f"NKX2{ch}1"), "NKX2-1", hex(ord(ch)))

    def test_whitespace_runs(self):
        self.assertEqual(G.tidy(" A\u00a0B\n C\t D\r\n"), "A B C D")
        self.assertEqual(G.tidy("   "), "")

    def test_non_text(self):
        self.assertEqual(G.tidy(500), "500")
        self.assertEqual(G.tidy(None), "None")     # callers never pass None


class TestWorkbookLoading(BookBase):
    """is_workbook, PanelBook, sheet names, the messages of a unusable file."""

    def test_is_workbook_by_content(self):
        book = build_book(self.tmp / "panels.xlsx", {"P": (["A"], [["JAK2"]])})
        self.assertTrue(G.is_workbook(book))
        copy = self.text_list("book_as.csv", "")          # an Excel file named .csv
        copy.write_bytes(book.read_bytes())
        self.assertTrue(G.is_workbook(copy))
        self.assertFalse(G.is_workbook(self.text_list("plain.txt", "JAK2\n")))

    def test_missing_file(self):
        missing = self.tmp / "no.xlsx"
        self.assertEqual(self.error_of(G.is_workbook, missing),
                         f"gene list not found: {missing}")
        self.assertEqual(self.error_of(G.PanelBook, missing),
                         f"gene list not found: {missing}")

    def test_old_xls_magic(self):
        p = self.tmp / "old.xls"
        p.write_bytes(bytes.fromhex("d0cf11e0a1b11ae1") + b"\x00" * 600)
        self.assertEqual(self.error_of(G.is_workbook, p),
                         f"gene list cannot be read: {p} (old .xls format or protected by a "
                         "password; save it as .xlsx without a password)")

    def test_too_large(self):
        p = self.tmp / "large.xlsx"
        p.write_bytes(b"PK\x03\x04" + b"\x00" * (20_000_001 - 4))
        self.assertEqual(self.error_of(G.is_workbook, p),
                         f"gene list is too large (over 20 MB): {p}")

    def test_cut_off_file(self):
        book = build_panel_book(self.tmp / "cut.xlsx")
        cut = self.tmp / "cut_off.xlsx"
        cut.write_bytes(book.read_bytes()[:3000])
        self.assertTrue(self.error_of(G.PanelBook, cut).startswith(
            f"gene list cannot be read: {cut} ("))

    def test_damaged_file(self):
        p = self.tmp / "damaged.xlsx"
        p.write_bytes(b"PK\x03\x04not a zip file at all")
        self.assertTrue(self.error_of(G.PanelBook, p).startswith(
            f"gene list cannot be read: {p} ("))

    def test_sheet_names_without_charts(self):
        path = self.tmp / "s.xlsx"
        wb = Workbook()
        wb.active.title = "One"
        wb.active["A1"], wb.active["A2"] = "Solid", 5
        chart = BarChart()
        chart.add_data(Reference(wb.active, min_col=1, min_row=2, max_row=2))
        wb.create_chartsheet("Chart").add_chart(chart)
        wb.create_sheet("Two")
        wb.save(path)
        self.assertEqual(wb.sheetnames, ["One", "Chart", "Two"])
        b = G.PanelBook(path)
        self.assertEqual(b.sheet_names, ["One", "Two"])
        self.assertEqual(b.path, path)
        self.assertEqual(b.sha, hashlib.sha256(path.read_bytes()).hexdigest())

    def test_named_sheet_is_read(self):
        book = build_book(self.tmp / "two.xlsx", {"A": (["P"], [["JAK2"]]), "B": (["P"], [["KRAS"]])})
        gl = G.load(book, panels=("P",), sheet="B")
        self.assertEqual((gl.label, gl.entries), ('two.xlsx, sheet "B", panel "P"', ["KRAS"]))

    def test_unknown_sheet(self):
        book = build_book(self.tmp / "two.xlsx", {"A": (["P1"], [["JAK2"]]),
                                                 "B": (["P2"], [["KRAS"]])})
        self.assertEqual(self.error_of(G.load, book, panels=("P1",), sheet="X"),
                         'gene list two.xlsx has no sheet "X" (sheets: "A", "B")')

    def test_several_sheets_none_named(self):
        book = build_book(self.tmp / "two.xlsx", {"A": (["P1"], [["JAK2"]]),
                                                 "B": (["P2"], [["KRAS"]])})
        self.assertEqual(self.error_of(G.load, book, panels=("P1",)),
                         'gene list two.xlsx has several sheets, name one: "A", "B"')

    def test_one_sheet_need_not_be_named(self):
        book = build_book(self.tmp / "one.xlsx", {"Only": (["P"], [["JAK2"]])})
        gl = G.load(book, panels=("P",))
        self.assertEqual(gl.entries, ["JAK2"])
        self.assertEqual(gl.sheet.name, "Only")


class TestPanelSheet(BookBase):
    """Header row search, panels, unnamed columns, cells with other values than text."""

    def test_sheet_structure(self):
        book = build_panel_book(self.tmp / "p.xlsx")
        s = G.PanelBook(book).sheet("Panels")
        self.assertEqual(s.header_row, 1)
        self.assertEqual(s.unnamed, [])
        self.assertEqual([p.name for p in s.panels], ["Solid A", "Blood"])
        self.assertEqual([p.column for p in s.panels], ["A", "B"])
        solid = s.panels[0]
        self.assertEqual(solid.entries, ["TP53", "KRAS", "FAM46C", "MLL (KMT2A)",
                                          "MET Exon 14", "NOTAGENE1"])    # KRAS once
        blood = s.panels[1]
        self.assertEqual(blood.entries, ["NPM1", "JAK2", "KRAS/NRAS"])
        self.assertEqual(blood.cells, ["B4 (number 12)"])
        kept = G.PanelBook(book)
        self.assertIs(kept.sheet("Panels"), kept.sheet("Panels"))       # read once, then kept

    def test_panel_name_number(self):
        book = build_book(self.tmp / "n.xlsx", {"S": ([500, "Kidney", "Skin"],
                                                [["JAK2"], ["KRAS"], ["TP53"]])})
        s = G.PanelBook(book).sheet("S")
        self.assertEqual([p.name for p in s.panels], ["500", "Kidney", "Skin"])

    def test_header_row_below_title(self):
        book = build_book(self.tmp / "t.xlsx", {"Title": (["Kidney", "Skin"], [["JAK2"], ["KRAS"]])},
                          title_rows=2)
        s = G.PanelBook(book).sheet("Title")
        self.assertEqual(s.header_row, 3)
        self.assertEqual([p.name for p in s.panels], ["Kidney", "Skin"])
        self.assertEqual(s.unnamed, [])

    def test_no_header_row(self):
        book = self.tmp / "none.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = 12
        wb.active["B1"] = True
        wb.save(book)
        s = G.PanelBook(book).sheet("S")
        self.assertEqual(s.header_row, 0)
        self.assertEqual(s.panels, [])
        self.assertEqual(self.error_of(G.load, book, panels=("X",), sheet="S"),
                         'sheet "S" has no panels (expected: one column per panel, '
                         "the panel name above the genes)")

    def test_unnamed_column(self):
        book = self.tmp / "u.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = "Solid"
        wb.active["B1"] = "Blood"
        wb.active["A2"] = "JAK2"
        wb.active["B2"] = "KRAS"          # named below? no: column C holds genes
        wb.active["C2"] = "TP53"          # no header cell: unnamed, not a panel
        wb.save(book)
        s = G.PanelBook(book).sheet("S")
        self.assertEqual([p.name for p in s.panels], ["Solid", "Blood"])
        self.assertEqual(s.unnamed, ["C"])
        gl = G.load(book, panels=("Solid",))
        self.assertEqual(gl.notes, ['Gene list, sheet "S": columns without a panel name '
                                   "are not used: C"])
        self.assertEqual(gl.entries, ["JAK2"])

    def test_cells_of_all_kinds(self):
        import datetime
        book = self.tmp / "c.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = "Blood"
        wb.active["A2"] = datetime.datetime(2026, 9, 9)
        wb.active["A3"] = 12
        wb.active["A4"] = "#N/A"
        wb.active["A5"] = '=UPPER("ntrk1")'          # formula without a stored value
        wb.active["A6"] = True
        wb.active["A7"] = "JAK2"
        wb.save(book)
        s = G.PanelBook(book).sheet("S")
        blood = s.panels[0]
        self.assertEqual(blood.entries, ["JAK2"])
        self.assertEqual(blood.cells, ["A2 (date 2026-09-09)", "A3 (number 12)",
                                       "A4 (error value #N/A)",
                                       "A5 (formula without a stored value)", "A6 (value True)"])

    def test_formula_with_stored_value(self):
        book = self.tmp / "f.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = "Blood"
        wb.active["A2"] = '=UPPER("jak2")'
        wb.save(book)
        # openpyxl writes <c r="A2"><f>…</f><v /></c>; with a stored value the cell is a
        # normal entry, so the XML is patched as Excel would have written it
        patch_sheet_xml(book, b'<c r="A2"><f>UPPER("jak2")</f><v /></c>',
                        b'<c r="A2" t="str"><f>UPPER("jak2")</f><v>JAK2</v></c>')
        s = G.PanelBook(book).sheet("S")
        self.assertEqual(s.panels[0].entries, ["JAK2"])
        self.assertEqual(s.panels[0].cells, [])

    def test_wrong_stored_dimension(self):
        # with this stored size openpyxl stops after the first cell, without an error
        book = build_book(self.tmp / "d.xlsx", {"S": (["Solid", "Blood"], [["JAK2", "KRAS"], ["NPM1"]])})
        patch_sheet_xml(book, b'<dimension ref="A1:B3" />', b'<dimension ref="A1" />')
        s = G.PanelBook(book).sheet("S")
        self.assertEqual([(p.name, p.entries) for p in s.panels], [("Solid", ["JAK2", "KRAS"]), ("Blood", ["NPM1"])])

    def test_column_without_visible_name(self):
        """A header cell that only looks empty, or a column of formulas without stored values: the
        column is reported, its genes are not lost silently."""
        book = build_book(self.tmp / "v.xlsx", {"S": (["Solid", "  ", "\u200b", "Blood", "Skin", "Lung", None], [
            ["JAK2"], ["KRAS"], ["NRAS"], ["NPM1"], ["MET"], ['=UPPER("tp53")'], ['=UPPER("braf")']])})
        s = G.PanelBook(book).sheet("S")
        self.assertEqual(s.header_row, 1)
        self.assertEqual([(p.name, p.entries, p.cells) for p in s.panels],
                         [("Solid", ["JAK2"], []), ("Blood", ["NPM1"], []), ("Skin", ["MET"], []),
                          ("Lung", [], ["F2 (formula without a stored value)"])])
        self.assertEqual(s.unnamed, ["B", "C", "G"])
        self.assertEqual(G.load(book, panels=("Solid",)).notes,
                         ['Gene list, sheet "S": columns without a panel name are not used: B, C, G'])

    def test_blank_cells_do_not_count(self):
        # columns that hold only blanks are not used columns: the header row is found, no warning
        book = build_book(self.tmp / "b.xlsx", {"S": (["Solid", "Blood"], [["JAK2"], ["NPM1"], *[["  "]] * 5])})
        s = G.PanelBook(book).sheet("S")
        self.assertEqual((s.header_row, [p.name for p in s.panels], s.unnamed), (1, ["Solid", "Blood"], []))

    def test_error_values_above_the_names(self):
        # a row that counts the genes can hold error values: they are no text, so no header row
        book = self.tmp / "err.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        for row in (["#REF!", "#NAME?"], ["Solid", "Blood"], ["JAK2", "NPM1"]):
            wb.active.append(row)
        wb.save(book)
        s = G.PanelBook(book).sheet("S")
        self.assertEqual((s.header_row, [(p.name, p.entries) for p in s.panels]),
                         (2, [("Solid", ["JAK2"]), ("Blood", ["NPM1"])]))

    def test_number_out_of_range(self):
        book = build_book(self.tmp / "inf.xlsx", {"S": (["Solid"], [["JAK2", 7, 1.5]])})
        patch_sheet_xml(book, b"<v>7</v>", b"<v>1E999</v>")
        self.assertEqual(G.PanelBook(book).sheet("S").panels[0].cells, ["A3 (number inf)", "A4 (number 1.5)"])

    def test_empty_cells_between_entries(self):
        book = self.tmp / "e.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = "Solid"
        wb.active["A2"] = "JAK2"
        wb.active["A4"] = "  "          # spaces only: an empty cell
        wb.active["A5"] = "KRAS"
        wb.save(book)
        s = G.PanelBook(book).sheet("S")
        self.assertEqual(s.panels[0].entries, ["JAK2", "KRAS"])
        self.assertEqual(s.panels[0].cells, [])

    def test_cleaning_of_entries(self):
        book = self.tmp / "clean.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = "Solid"
        wb.active["A2"] = "IDH1\u200b"                      # zero-width space
        wb.active["A3"] = "NKX2\u20111"                     # non-breaking hyphen
        wb.active["A4"] = "\u00a0IDH2 "                     # non-breaking space + blank
        wb.active["B1"] = "Blood\nV2"                       # newline in the panel name
        wb.save(book)
        s = G.PanelBook(book).sheet("S")
        self.assertEqual(s.panels[0].name, "Solid")
        self.assertEqual(s.panels[0].entries, ["IDH1", "NKX2-1", "IDH2"])
        self.assertEqual(s.panels[1].name, "Blood V2")

    def test_no_file_left_open(self):
        book = build_panel_book(self.tmp / "open.xlsx")
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResourceWarning)
            b = G.PanelBook(book)
            b.sheet("Panels")
            b.sheet("Panels")                        # cached read, no new handle
        book.unlink()                                # while PanelBook still exists
        self.assertEqual([p.name for p in b.sheet("Panels").panels], ["Solid A", "Blood"])


class TestPanelChoice(BookBase):
    """Panel choice by name, exact then case-insensitive; and the message of every error."""

    def setUp(self):
        super().setUp()
        self.book = build_panel_book(self.tmp / "p.xlsx")

    def test_label_and_order(self):
        gl = G.load(self.book, panels=("Blood", "Solid A"))
        self.assertEqual(gl.label, 'p.xlsx, sheet "Panels", panels "Blood", "Solid A"')
        self.assertEqual(gl.entries, ["NPM1", "JAK2", "KRAS/NRAS", "TP53", "KRAS", "FAM46C",
                                       "MLL (KMT2A)", "MET Exon 14", "NOTAGENE1"])
        self.assertEqual(gl.count, len(gl.entries) + len(gl.cells))
        self.assertEqual(gl.sha, hashlib.sha256(self.book.read_bytes()).hexdigest())

    def test_same_panel_twice_counts_once(self):
        gl = G.load(self.book, panels=("Blood", "Blood", "blood"))
        self.assertEqual(gl.label, 'p.xlsx, sheet "Panels", panel "Blood"')

    def test_entry_in_two_panels_counts_once(self):
        book = build_book(self.tmp / "o.xlsx", {"S": (["One", "Two"], [["JAK2", "KRAS", "KRAS"], ["KRAS", "NPM1"]])})
        self.assertEqual(G.load(book, panels=("Two", "One")).entries, ["KRAS", "NPM1", "JAK2"])

    def test_empty_panel_name(self):
        for panels in (("",), ("Blood", " ")):
            self.assertEqual(self.error_of(G.load, self.book, panels=panels),
                             'sheet "Panels" has no panel "" (panels: "Solid A", "Blood")')

    def test_case_insensitive(self):
        gl = G.load(self.book, panels=("solid a",))
        self.assertEqual(gl.entries[0], "TP53")

    def test_unknown_panel(self):
        self.assertEqual(self.error_of(G.load, self.book, panels=("X",), sheet="Panels"),
                         'sheet "Panels" has no panel "X" (panels: "Solid A", "Blood")')

    def test_panel_twice_in_sheet(self):
        book = self.tmp / "twice.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = "First"
        wb.active["B1"] = "Second"
        wb.active["E1"] = "Twice"
        wb.active["F1"] = "Twice"
        wb.active["A2"] = "JAK2"
        wb.active["B2"] = "KRAS"
        wb.active["E2"] = "TP53"
        wb.active["F2"] = "NPM1"
        wb.save(book)
        self.assertEqual(self.error_of(G.load, book, panels=("Twice",), sheet="S"),
                         'panel "Twice" is there twice in sheet "S" (columns E, F)')

    def test_no_panel_named(self):
        self.assertEqual(self.error_of(G.load, self.book, sheet="Panels"),
                         'gene list p.xlsx is an Excel file, name at least one panel: '
                         'sheet "Panels" has "Solid A", "Blood"')

    def test_panel_without_entries(self):
        book = self.tmp / "nothing.xlsx"
        wb = Workbook()
        wb.active.title = "S"
        wb.active["A1"] = "Nothing"
        wb.active["B1"] = "Solid"
        wb.active["B2"] = "JAK2"
        wb.save(book)
        self.assertEqual(self.error_of(G.load, book, panels=("Nothing",)),
                         'gene list contains no gene symbol: nothing.xlsx, sheet "S", '
                         'panel "Nothing"')

    def test_panel_with_text_list(self):
        txt = self.text_list("list.txt", "JAK2\n")
        self.assertEqual(self.error_of(G.load, txt, panels=("P",)),
                         "panels need an Excel file as gene list: list.txt")
        self.assertEqual(self.error_of(G.load, txt, sheet="S"),
                         "panels need an Excel file as gene list: list.txt")

    def test_excel_named_csv(self):
        # the content decides, not the file name
        book = build_book(self.tmp / "list.csv", {"Panels": (["Solid B", "Solid A"],
                                                            [["JAK2"], ["KRAS", "TP53"]])})
        gl = G.load(book, panels=("Solid B",))
        self.assertEqual(gl.count, 1)
        self.assertEqual(gl.label, 'list.csv, sheet "Panels", panel "Solid B"')


class TestFromBook(BookBase):
    """from_book(): the graphical interface shows an opened file and takes the panels from it."""

    def test_same_as_load(self):
        path = build_panel_book(self.tmp / "panels.xlsx")
        book = G.PanelBook(path)
        for panels in (("Solid A",), ("Solid A", "Blood")):
            opened, loaded = G.from_book(book, panels, "Panels"), G.load(path, panels, "Panels")
            for k in ("label", "sha", "entries", "cells", "notes"):
                self.assertEqual(getattr(opened, k), getattr(loaded, k), (panels, k))

    def test_contents_as_shown(self):
        # the file changes or disappears after it was opened: the list is the one that was shown
        path = build_book(self.tmp / "p.xlsx", {"S": (["P"], [["JAK2", "KRAS"]])})
        book = G.PanelBook(path)
        book.sheet("S")
        build_book(path, {"S": (["P"], [["TP53"]])})
        path.unlink()
        self.assertEqual(G.from_book(book, ["P"], "S").entries, ["JAK2", "KRAS"])
        self.assertIn('has no panel "Q"', self.error_of(G.from_book, book, ["Q"], "S"))


class TestTextList(BookBase):
    """Text lists: comments, blanks, duplicates, encodings of Excel, size."""

    def test_entries(self):
        gl = G.load(self.text_list("t.txt", "# comment\nJAK2\n\njak2\n# x\nKRAS\nJAK2 # again\n"))
        self.assertEqual(gl.entries, ["JAK2", "jak2", "KRAS"])
        self.assertEqual(gl.cells, [])
        self.assertEqual(gl.count, 3)
        self.assertEqual(gl.label, "t.txt")
        self.assertIsNone(gl.sheet)

    def test_encodings(self):
        # "Unicode Text" of Excel is UTF-16 with a byte order mark and CRLF, "CSV UTF-8" has a UTF-8 one
        text = "# comment \u00e4\r\nJAK2\r\nKRAS\r\n"
        for codec, bom in (("utf-16-le", b"\xff\xfe"), ("utf-16-be", b"\xfe\xff"), ("utf-8", b"\xef\xbb\xbf")):
            p = self.tmp / f"{codec}.txt"
            p.write_bytes(bom + text.encode(codec))
            self.assertEqual(G.load(p).entries, ["JAK2", "KRAS"], codec)

    def test_empty(self):
        self.assertEqual(self.error_of(G.load, self.text_list("e.txt", "# only\n\n")),
                         "gene list contains no gene symbol: e.txt")

    def test_too_large(self):
        p = self.tmp / "big.txt"
        p.write_bytes(b"JAK2\n" * (1_000_000 // 5 + 1))
        self.assertEqual(self.error_of(G.load, p),
                         f"gene list is too large (over 1000 kB): {p}")


class TestResolve(unittest.TestCase):
    """Which gene a name means, with the real hgnc_names.tsv."""

    def gl(self, entries):
        return G.GeneList("x.txt", "0" * 64, entries, [], [], None)

    def test_rules_one_to_three(self):
        r = G.resolve(self.gl(["KRAS", "kras", "FAM46C", "MLL", "ASPNAT"]), MANE_IDS)
        self.assertEqual(r.genes, ["KRAS", "TENT5C", "KMT2A", "TMEM199"])
        self.assertEqual(r.mapped, ["kras -> KRAS (case)",
                                     "FAM46C -> TENT5C (previous symbol)",
                                     "MLL -> KMT2A (previous symbol)",
                                     "ASPNAT -> TMEM199 (newer symbol)"])
        self.assertEqual(r.not_found, [])

    def test_words(self):
        r = G.resolve(self.gl(["MET Exon 14", "MLL (KMT2A)", "KRAS/NRAS", "CALR, MPL",
                               "NOTAGENE1", "HER2"]), MANE_IDS)
        self.assertEqual(r.genes, ["MET", "KMT2A"])
        self.assertEqual(r.mapped, ["MET Exon 14 -> MET (first word)",
                                    "MLL (KMT2A) -> KMT2A (first word, previous symbol)"])
        self.assertEqual(r.not_found, ["KRAS/NRAS (several genes in one entry)",
                                        "CALR, MPL", "NOTAGENE1", "HER2"])

    def test_first_word_case_and_previous(self):
        r = G.resolve(self.gl(["kras exon 14", "FAM46C (TENT5C)"]), MANE_IDS)
        self.assertEqual(r.mapped, ["kras exon 14 -> KRAS (first word, case)",
                                    "FAM46C (TENT5C) -> TENT5C (first word, previous symbol)"])

    def test_remarks_in_brackets(self):
        # a remark in brackets is removed, the first word gives the gene
        r = G.resolve(self.gl(["JAK2 [kinase]", "NPM1; other"]), MANE_IDS)
        self.assertEqual(r.mapped, ["JAK2 [kinase] -> JAK2 (first word)",
                                     "NPM1; other -> NPM1 (first word)"])
        self.assertEqual(r.genes, ["JAK2", "NPM1"])

    def test_other_gene_in_brackets(self):
        # the remark names another gene (TTF1 is also an old alias of NKX2-1): it does not count
        r = G.resolve(self.gl(["NKX2-1 (TTF1)"]), MANE_IDS)
        self.assertEqual((r.genes, r.mapped, r.not_found), (["NKX2-1"], ["NKX2-1 (TTF1) -> NKX2-1 (first word)"], []))

    def test_only_the_first_word_counts(self):
        r = G.resolve(self.gl(["Exon 14 MET", "(KRAS)", "NRAS"]), MANE_IDS)
        self.assertEqual((r.genes, r.mapped, r.not_found), (["NRAS"], [], ["Exon 14 MET", "(KRAS)"]))

    def test_cells_count_as_not_found(self):
        gl = G.GeneList("x.xlsx", "0" * 64, ["JAK2"], ["B6 (number 12)"], [], None)
        r = G.resolve(gl, MANE_IDS)
        self.assertEqual(r.genes, ["JAK2"])
        self.assertEqual(r.not_found, ["B6 (number 12)"])

    def test_nothing_found(self):
        with self.assertRaises(G.GeneListError) as cm:
            G.resolve(self.gl(["NOTAGENE1", "HER2"]), MANE_IDS)
        self.assertEqual(str(cm.exception),
                         "no symbol of the gene list was found in MANE: NOTAGENE1; HER2")

    def test_gene_twice_across_entries(self):
        r = G.resolve(self.gl(["KRAS", "kras", "KRAS/NRAS"]), MANE_IDS)
        self.assertEqual(r.genes, ["KRAS"])
        self.assertEqual(r.mapped, ["kras -> KRAS (case)"])
        self.assertEqual(r.not_found, ["KRAS/NRAS (several genes in one entry)"])

    def test_hgnc_id_not_in_mane(self):
        # a previous symbol whose gene is not in the given MANE IDs: nothing found
        with self.assertRaises(G.GeneListError) as cm:
            G.resolve(self.gl(["FAM46C"]), {"KRAS": "HGNC:6407"})
        self.assertEqual(str(cm.exception),
                         "no symbol of the gene list was found in MANE: FAM46C")


if __name__ == "__main__":
    unittest.main()
