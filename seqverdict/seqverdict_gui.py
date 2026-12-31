#!/usr/bin/env python3
"""SeqVerdict: graphical interface for scientists (S2; S3: devices,
device test, model choice; 0.4.0: interface in English, button "Advanced settings…", device name from the server log;
0.5.0: name SeqVerdict, logo (logo/), settings file seqverdict.json, Excel name always with the model file;
0.5.2: button "Download…" for models and genomes, "Use a file…", the package comes without models).

Choose VCF -> pre-check (genome version, counting, REF comparison, progress file) -> start: launch llama-server
hidden, feed every variant to the model (Carbon-X), Excel file next to the VCF. Pure research tool for
DNA variants (germline or somatic), no diagnostics.

Start:  python seqverdict_gui.py [VCF] [--llama-server PATH] [--llama-vulkan PATH] [--model-file GGUF] [--genome-folder DIR]
                             [--settings FILE] [--device auto|cpu|gpu] [--autostart]
                             [--gene-list FILE [--panel NAME ...] [--panel-sheet NAME]]
        Defaults in the program directory (next to the .exe, otherwise one level above the source folder): llama/cpu/ and
        llama/vulkan/ (each with llama-server(.exe); without llama/cpu/ the first llama-server under llama/), the
        .gguf files in models/ (several: choose in the interface), genome/ with hg19.2bit and hg38.2bit.
        Excel and progress file are named <VCF name>.<model file without .gguf>.xlsx/.jsonl
        (e.g. test10_hg38.carbon-x-q8_0.xlsx).
        Settings: seqverdict.json next to it (measured times, device test, last folder, last model);
        Logs: logs/ next to the settings file (program.log, device test logs);
        not writable: temp folder.
        A VCF as argument is checked right away (e.g. dropped onto SeqVerdict.exe).
        --device cpu|gpu forces a device (for tests, takes precedence over "Advanced settings…"). --autostart starts
        after the pre-check and closes at the end; the result is in logs/autostart.json (for the package test).

Structure like the NAS copier: Tk runs in the main thread. Pre-check and run proceed one after the other in the
worker thread (Run.precheck_result(), Run.run_all()); progress and messages come back via a queue and are
processed with after() in the main thread. Tk is never touched from the worker thread.
Device (S3, seqverdict_devices.py): llama/vulkan/llama-server --list-devices names the graphics card. On the first
start (per machine, model and build) a device test measures the same test variant on graphics card and CPU; the
faster path is in seqverdict.json. If the graphics card crashes, the run continues on the CPU (Device column).
"Advanced settings…" (0.4.0): device "Automatic" or "CPU only" (seqverdict.json "device_choice", stays until
changed) and "Repeat device test". Displayed and in Excel is only the device llama.cpp really uses
("using device" in the server log); the list from --list-devices stays the key for times and fingerprint.
Logo (0.5.0): logo/seqverdict-<px>.png as iconphoto (window and taskbar instead of the Tk feather), on Windows
additionally its own AppUserModelID (own group in the taskbar); the .ico only for the exe (PyInstaller --icon),
not for Tk (see _set_logo). Created by a separate logo script; in the package under _internal/logo/ (--add-data).
Download (0.5.2, seqverdict_download.py; "Delete" per row from 0.5.3): button "Download…" opens the list (Carbon-X Q5_K_M recommended from 0.5.4, Q8_0, Q4_K_M; genomes
hg38/hg19, which are in the package but can also be loaded). Resumable (.part), checksum, cancel; "Use a
file…" embeds an existing .gguf/.2bit (same drive: hard-linked, otherwise copied). If at start
the model or all genomes are missing, the list opens by itself (not with --autostart). The download runs in a
own thread of the dialog; only this window goes to the internet.
ClinVar (0.5.6, V1-G; core and index from clinvar_stage.py): row "ClinVar (NCBI), GRCh38" in the download
window (Download/Update = newest weekly file from NCBI, md5-checked, resumable, then index build with progress; "Use a
file…" also takes a ClinVar .vcf.gz; "Delete" removes all ClinVar versions). The index lies under
<program directory>/sources/clinvar/<fileDate>/clinvar.sqlite; the newest valid one is used. Row "ClinVar" in the
pre-check (status, clear/skipped). "Advanced settings…": switch "Skip the DNA model when ClinVar is clear"
(seqverdict.json "clinvar_decides", on by default). ClinVar is optional: without an index
everything runs as in 0.5.5.
MANE and gene list (0.5.10; mane_stage.py): row "MANE 1.5 (NCBI), GRCh38" in the download window (two files in
<program directory>/mane/, SHA-256 checked; "Use a file…" also takes them; "Delete" removes them with their cache).
With both files the MANE columns of the Excel file are filled. Row "Genes (MANE)" with the button "Gene list…": a text
file with one gene symbol per line for the column Gene_List. The list stays until it is changed, removed or the
program is closed: it is deliberately not remembered, because a list left over from another panel would be worse
than an empty column. Display only: neither ClinVar nor the DNA model is affected.
Gene panels (0.5.11, gene_lists.py): "Gene list…" also takes an Excel file with one column per panel. A window shows
its sheets and panels (PanelDialog). File and sheet are remembered (seqverdict.json "gene_list_book"), the panels are
not, for the same reason. --gene-list, --panel and --panel-sheet do the same at the start (for the package test).
"Advanced settings…" → "Gene list": how far from an exon a variant is still in scope (seqverdict.json "gene_pad").
"""
from __future__ import annotations

import argparse
import json
import os
import queue
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
import tkinter as tk
import tkinter.font as tkfont
import traceback
from pathlib import Path
from tkinter import filedialog, ttk

import seqverdict_devices as GE
import seqverdict_core as K
import seqverdict_download as L
import seqverdict_server as S
import clinvar_stage as C
import gene_lists as GL
import mane_stage as M

L.CLIENT = f'{K.PROGRAM}/{K.VERSION}'

TITLE = K.PROGRAM
SETTINGS_FILE = "seqverdict.json"
APP_ID = "SeqVerdict.App"      # Windows taskbar: own group with own logo
MAX_TABLE = 200          # how many results the table shows (all are in the Excel file)
assert MAX_TABLE <= K.CLINVAR_LIST_MAX     # 0.5.7 (B3): otherwise ClinVar rows are missing at the top of the table
MAX_LOG = 1000       # lines in the log

F = {
    'hg': '#1e1f22', 'field_name': '#2b2d30', 'frame': '#43454a', 'button': '#393b40', 'button_active': '#4e5157',
    'text': '#dfe1e5', 'pale': '#8c8f94', 'selection': '#2e5fb5', 'accent': '#3574f0', 'accent_active': '#4a85f7',
    'good': '#6aab73', 'warn': '#e0b04f', 'err': '#ef7b82',
}
LABEL_STYLE = {'good': 'Good.TLabel', 'warn': 'Warn.TLabel', 'err': 'Error.TLabel', 'accent': 'Accent.TLabel',
              'pale': 'Pale.TLabel', 'text': 'TLabel'}
VERDICT_TAG = {'pathogenic': ('pathogen', 'err'), 'benign': ('benign', 'good'), K.UNCLEAR: ('unclear', 'warn'),
              K.NOT_SCORABLE: ('nb', 'pale')}
CLOSE = ('Close the program?',
              'The current run will be cancelled. Finished variants are saved; with the same VCF, Resume later '
              'computes only the rest.',
              (('Keep running', False), ('Cancel and close', True)))
INFO_LINES = (('assembly', 'Genome'), ('variants', 'Variants'), ('ref', 'REF check'), ('clinvar', 'ClinVar'),
               ('mane', 'Genes (MANE)'), ('device', 'Device'),
               ('model_file', 'Model'), ('timestamp', 'Estimated time'), ('output', 'Excel file'),
               ('progress', 'Saved progress'), ('warning', 'Warning'))
GENE_PAD_MAX = 1000       # "Advanced settings…" → "Gene list": largest margin around an exon in bases
CHECKBOX_PX = 13          # checkboxes and radio buttons at 100 % (clam default 10 px, does not grow with scaling)


# ---------------------------------------------------------------- Helpers

number = GE.number              # numbers with decimal point (English interface)


def duration_text(s) -> str:
    m = round(max(0.0, float(s)) / 60)
    if m < 1:
        return 'under 1 min'
    return f'{m} min' if m < 60 else f'{m // 60} h {m % 60:02d} min'


def approx(s) -> str:
    """'under 1 min' or '≈ 12 min'."""
    d = duration_text(s)
    return d if d.startswith('under') else '≈ ' + d


def clock_text(s) -> str:
    s = int(s)
    return f'{s // 3600}:{s // 60 % 60:02d}:{s % 60:02d}' if s >= 3600 else f'{s // 60}:{s % 60:02d}'


def capital(x) -> str:
    """Text of an error with a capital letter at the start."""
    return str(x)[:1].upper() + str(x)[1:]


def pad_number(text):
    """Whole number from 0 to GENE_PAD_MAX, otherwise None."""
    s = str(text).strip()
    return int(s) if s.isascii() and s.isdigit() and len(s) < 6 and int(s) <= GENE_PAD_MAX else None


def size_text(n) -> str:
    return number(n / 1e9, 1) + ' GB' if n >= 1e8 else number(n / 1e6, 1) + ' MB'


def vcf_state(fpath):
    st = os.stat(fpath)
    return st.st_mtime_ns, st.st_size


def folder_writable(folder) -> bool:
    try:
        with tempfile.NamedTemporaryFile(dir=folder, prefix='.seqverdict-write-test-'):
            return True
    except OSError:
        return False


def find_llama_server(folder: Path):
    return GE.find_paths(folder)['cpu']


def find_model(folder: Path):
    hits = GE.find_models(folder)
    return hits[0] if hits else None


def logo_folder() -> Path:
    """logo/ next to seqverdict_gui.py; in the PyInstaller package _internal/logo/ (sys._MEIPASS)."""
    return Path(getattr(sys, '_MEIPASS', Path(__file__).resolve().parent)) / 'logo'


def log_folder_for(folder: Path) -> Path:
    """logs/ in the program folder, otherwise (read-only) in the temp folder."""
    for candidate in (Path(folder) / 'logs', Path(tempfile.gettempdir()) / 'SeqVerdict'):
        try:
            candidate.mkdir(parents=True, exist_ok=True)
            if folder_writable(candidate):
                return candidate
        except OSError:
            pass
    return Path(tempfile.gettempdir())


class SettingsFile:
    """seqverdict.json next to the program: measured times and the last used folder. If it is not
    writable (e.g. read-only network drive), the program still runs and just remembers nothing."""

    def __init__(self, fpath):
        self.fpath = Path(fpath) if fpath else None
        self.d = {}
        if self.fpath and self.fpath.is_file():
            try:
                d = json.loads(self.fpath.read_text(encoding='utf-8'))
                self.d = d if isinstance(d, dict) else {}
            except (OSError, ValueError):
                self.d = {}

    def get(self, key_str, standard=None):
        return self.d.get(key_str, standard)

    def set_value(self, key_str, val) -> None:
        self.d[key_str] = val
        if not self.fpath:
            return
        try:
            tmp = self.fpath.with_name(self.fpath.name + '.tmp')
            tmp.write_text(json.dumps(self.d, ensure_ascii=False, indent=1), encoding='utf-8')
            os.replace(tmp, self.fpath)
        except OSError:
            pass

    def timestamp(self, kind, key_str):
        val = (self.d.get(kind) or {}).get(key_str)
        return float(val) if isinstance(val, (int, float)) and val > 0 else None

    def remember_time(self, kind, key_str, seconds) -> None:
        d = dict(self.d.get(kind) or {})
        d[key_str] = round(float(seconds), 2)
        self.set_value(kind, d)


class SavedClient:
    """Everything is already in the progress file: run_all() only writes the Excel file, without llama-server."""

    def __init__(self, model_file, build):
        self._info = {'props': {'model_path': str(model_file), 'build_info': build or ''}}

    def info(self) -> dict:
        return self._info

    def chat(self, body) -> dict:
        raise K.ServerError('no llama-server started (everything is in the saved progress)')


# ---------------------------------------------------------------- Appearance (like the NAS copier)

def theme(root: tk.Tk, scale: float = 1.0) -> int:
    """Dark ttk theme without an extra package (based on clam). Returns the line height of the font.
    scale: Windows scaling (1.25 at 125 %); the checkboxes grow with it, the font does by itself."""
    for name in ('TkDefaultFont', 'TkTextFont', 'TkMenuFont', 'TkHeadingFont', 'TkCaptionFont'):
        try:
            tkfont.nametofont(name).configure(size=10)
        except tk.TclError:
            pass
    base = tkfont.nametofont('TkDefaultFont')
    bold_font = base.copy()
    bold_font.configure(weight='bold')
    title_text = base.copy()
    title_text.configure(size=14, weight='bold')
    root.bold_font, root.title_font = bold_font, title_text
    line = base.metrics('linespace')
    st = ttk.Style(root)
    st.theme_use('clam')
    st.configure('.', background=F['hg'], foreground=F['text'], fieldbackground=F['field_name'],
                 bordercolor=F['frame'], lightcolor=F['hg'], darkcolor=F['hg'], troughcolor=F['field_name'],
                 focuscolor=F['accent'], selectbackground=F['selection'], selectforeground='#ffffff',
                 insertcolor=F['text'], arrowcolor=F['text'])
    st.map('.', foreground=[('disabled', F['pale'])])
    st.configure('TButton', background=F['button'], padding=(10, 3))
    st.map('TButton', background=[('disabled', F['hg']), ('pressed', F['selection']), ('active', F['button_active'])])
    st.configure('Accent.TButton', background=F['accent'], foreground='#ffffff')
    st.map('Accent.TButton', background=[('disabled', F['hg']), ('pressed', F['selection']),
                                         ('active', F['accent_active'])])
    st.configure('Treeview', background=F['field_name'], fieldbackground=F['field_name'], foreground=F['text'],
                 rowheight=round(line * 1.4))
    st.map('Treeview', background=[('selected', F['selection'])], foreground=[('selected', '#ffffff')])
    st.configure('Treeview.Heading', background=F['button'], foreground=F['text'], padding=(6, 2))
    st.map('Treeview.Heading', background=[('active', F['button_active'])])
    st.configure('TEntry', fieldbackground=F['field_name'])
    st.map('TEntry', fieldbackground=[('readonly', F['field_name'])], foreground=[('readonly', F['text'])])
    st.configure('TCombobox', fieldbackground=F['field_name'], background=F['button'], arrowcolor=F['text'])
    st.map('TCombobox', fieldbackground=[('readonly', F['field_name']), ('disabled', F['hg'])],
           foreground=[('readonly', F['text']), ('disabled', F['pale'])],
           selectbackground=[('readonly', F['field_name'])], selectforeground=[('readonly', F['text'])],
           background=[('active', F['button_active'])])
    st.configure('TSpinbox', fieldbackground=F['field_name'], background=F['button'], arrowcolor=F['text'],
                 arrowsize=round(10 * scale))
    st.map('TSpinbox', background=[('active', F['button_active'])])
    root.option_add('*TCombobox*Listbox.background', F['field_name'])
    root.option_add('*TCombobox*Listbox.foreground', F['text'])
    root.option_add('*TCombobox*Listbox.selectBackground', F['selection'])
    root.option_add('*TCombobox*Listbox.selectForeground', '#ffffff')
    st.configure('TProgressbar', background=F['accent'], troughcolor=F['field_name'], lightcolor=F['accent'],
                 darkcolor=F['accent'], bordercolor=F['frame'])
    st.configure('TScrollbar', background=F['button'], troughcolor=F['hg'], bordercolor=F['hg'],
                 arrowcolor=F['pale'], gripcount=0)
    st.map('TScrollbar', background=[('active', F['button_active'])])
    for style_name in ('TCheckbutton', 'TRadiobutton'):
        st.configure(style_name, indicatorbackground=F['field_name'], indicatorforeground=F['text'],
                     upperbordercolor=F['frame'], lowerbordercolor=F['frame'],
                     indicatorsize=round(CHECKBOX_PX * scale))
        st.map(style_name, background=[('active', F['hg'])],
               indicatorbackground=[('pressed', F['button']), ('disabled', F['hg'])])
    st.configure('Bold.TLabel', font=bold_font)
    st.configure('Title.TLabel', font=title_text)
    for name, style_name in LABEL_STYLE.items():
        if name != 'text':
            st.configure(style_name, foreground=F[name])
    root.configure(background=F['hg'])
    return line


# ---------------------------------------------------------------- Dialogs (like the NAS copier)

class Dialog(tk.Toplevel):
    """Dialog in the dark theme. wait() shows it modally and returns the value of the pressed button."""

    def __init__(self, parent_widget, title_text: str, text: str = '', buttons=(('OK', True),), standard: int = 0,
                 width_px: int = 520):
        super().__init__(parent_widget)
        self.withdraw()
        self.title(title_text)
        self.configure(background=F['hg'])
        self.transient(parent_widget.winfo_toplevel())
        self.result = None
        self._default = buttons[standard][1] if buttons else None
        self.toolbar = ttk.Frame(self, padding=(16, 6, 16, 14))
        self.toolbar.pack(side='bottom', fill='x')
        self.content_value = ttk.Frame(self, padding=(16, 14, 16, 6))
        self.content_value.pack(fill='both', expand=True)
        if text:
            ttk.Label(self.content_value, text=text, wraplength=width_px, justify='left').pack(anchor='w', fill='x')
        self.buttons = {}
        for i, (label_text, val) in reversed(list(enumerate(buttons))):
            k = ttk.Button(self.toolbar, text=label_text, style='Accent.TButton' if i == standard else 'TButton',
                           command=lambda w=val: self.done(w))
            k.pack(side='right', padx=(8, 0))
            self.buttons[label_text] = k
        self.protocol('WM_DELETE_WINDOW', lambda: self.done(None))
        self.bind('<Escape>', lambda e: self.done(None))
        if buttons:
            self.bind('<Return>', lambda e: self.done(self._default))

    def display(self) -> None:
        self.update_idletasks()
        el = self.master.winfo_toplevel()
        x = el.winfo_rootx() + max(0, (el.winfo_width() - self.winfo_reqwidth()) // 2)
        y = el.winfo_rooty() + max(0, (el.winfo_height() - self.winfo_reqheight()) // 3)
        height_px = self.winfo_screenheight()
        if 0 <= y < height_px:      # 0.5.11: buttons above the taskbar (with the title bar about 80 px at 100 %)
            y = max(0, min(y, height_px - round(80 * getattr(el, 'scale', 1.0)) - self.winfo_reqheight()))
        self.geometry(f'+{x}+{y}')
        self.deiconify()
        self.lift()

    def wait(self):
        self.display()
        try:
            self.wait_visibility()
            self.grab_set()
        except tk.TclError:
            pass
        self.focus_set()
        self.wait_window()
        return self.result

    def done(self, val) -> None:
        self.result = val
        self.destroy()


class AdvancedDialog(Dialog):
    """"Advanced settings…": device (Automatic / CPU only), "Repeat device test", (0.5.6) "Skip the DNA model when
    ClinVar is clear" and (0.5.11) how far from an exon the gene list reaches. Everything applies only with OK;
    result = {'device': 'auto'|'cpu', 'test_new': bool, 'clinvar_decides': bool, 'gene_pad': int}, None on Cancel."""

    def __init__(self, app):
        super().__init__(app, 'Advanced settings', '', (('OK', True), ('Cancel', None)))
        self.picked = tk.StringVar(self, value='cpu' if app.file_path.get('device_choice') == 'cpu' else 'auto')
        self.test_new = False
        width_px = app.px(470)
        i = self.content_value
        ttk.Label(i, text='Device', style='Bold.TLabel').pack(anchor='w')
        self.radio = {}
        for val, text, help_text in (('auto', 'Automatic (recommended)',
                                   'The device test picks the faster way: graphics card or CPU.'),
                                  ('cpu', 'CPU only', 'Never uses the graphics card, e.g. if its driver causes '
                                                      'problems.')):
            self.radio[val] = ttk.Radiobutton(i, text=text, value=val, variable=self.picked)
            self.radio[val].pack(anchor='w', pady=(8, 0))
            ttk.Label(i, text=help_text, style='Pale.TLabel', wraplength=width_px, justify='left').pack(
                anchor='w', padx=(app.px(CHECKBOX_PX + 10), 0))
        if app.force != 'auto':
            ttk.Label(i, text=f'The command line option --device {app.force} overrides this choice.',
                      style='Warn.TLabel', wraplength=width_px, justify='left').pack(anchor='w', pady=(8, 0))
        ttk.Label(i, text='Device test', style='Bold.TLabel').pack(anchor='w', pady=(18, 0))
        self.test_button = ttk.Button(i, text='Repeat device test', command=self._test_remember)
        self.test_button.pack(anchor='w', pady=(8, 0))
        text, possible = app.test_note()
        self.test_label = ttk.Label(i, text=text, style='Pale.TLabel', wraplength=width_px, justify='left')
        self.test_label.pack(anchor='w', fill='x', pady=(6, 0))
        if not possible:
            self.test_button.state(['disabled'])
        ttk.Label(i, text='ClinVar', style='Bold.TLabel').pack(anchor='w', pady=(18, 0))
        self.clinvar_choice = tk.BooleanVar(self, value=app.clinvar_decides())
        self.clinvar_button = ttk.Checkbutton(i, text='Skip the DNA model when ClinVar is clear (recommended)',
                                             variable=self.clinvar_choice)
        self.clinvar_button.pack(anchor='w', pady=(8, 0))
        ttk.Label(i, text='Clear: exactly one ClinVar record, germline classification pathogenic, likely pathogenic, '
                          'benign or likely benign, at least 2 stars, no contradicting somatic field. Such variants '
                          'take their class from ClinVar (the mixed classes "Pathogenic/Likely pathogenic" and '
                          '"Benign/Likely benign" count as likely) without a DNA model request. Off: the DNA model '
                          'assesses them too (slower, e.g. for comparisons).',
                  style='Pale.TLabel', wraplength=width_px, justify='left').pack(
            anchor='w', padx=(app.px(CHECKBOX_PX + 10), 0))
        if app.clinvar is None:
            ttk.Label(i, text='No ClinVar data installed: "Download…" → ClinVar. Until then every variant goes to '
                              'the DNA model.', style='Warn.TLabel', wraplength=width_px, justify='left').pack(
                anchor='w', pady=(6, 0))
        ttk.Label(i, text='Gene list', style='Bold.TLabel').pack(anchor='w', pady=(18, 0))
        row = ttk.Frame(i)
        row.pack(anchor='w', pady=(8, 0))
        ttk.Label(row, text='Variants up to').pack(side='left')
        self.pad_field = ttk.Spinbox(row, from_=0, to=GENE_PAD_MAX, increment=10, width=5, justify='right')
        self.pad_field.set(app.gene_pad())
        self.pad_field.pack(side='left', padx=6)
        ttk.Label(row, text='bases from an exon of a listed gene are in scope').pack(side='left')
        self.pad_label = ttk.Label(i, text=f'Default: {K.Settings.gene_pad}. Applies to all genes of a list and to all '
                                           'following runs.', style='Pale.TLabel', wraplength=width_px, justify='left')
        self.pad_label.pack(anchor='w', pady=(4, 0))

    def _test_remember(self) -> None:
        self.test_new = True
        self.test_button.state(['disabled'])
        self.test_label.configure(text='The device test will be reset with OK. It runs again at the next start that '
                                      'has variants left to compute (about 1–3 min).', style='Accent.TLabel')

    def done(self, val) -> None:
        pad = pad_number(self.pad_field.get())
        if val and pad is None:                         # the window stays open
            self.pad_label.configure(text=f'Please enter a whole number from 0 to {GENE_PAD_MAX}.',
                                     style='Error.TLabel')
            return self.pad_field.focus_set()
        self.result = {'device': self.picked.get(), 'test_new': self.test_new,
                         'clinvar_decides': self.clinvar_choice.get(), 'gene_pad': pad} if val else None
        self.picked = self.clinvar_choice = None        # release the Tk variables here in the main thread: otherwise the memory cleanup clears them
        self.destroy()          # later, possibly in the worker thread ("main thread is not in main loop")


class PanelDialog(Dialog):
    """"Gene list…" with an Excel file (0.5.11): its sheets and the panels of the chosen sheet with the number of their
    symbols; "Other file…" opens another Excel file or takes a text list. The file is read in the worker thread of the
    app (a large one takes seconds), Tk only in the main thread.
    result = {'path', 'sheet', 'panels', 'gene_list'}, {'path'} for a text list, None on Cancel."""
    HINT = 'Click a panel. For several panels, hold Ctrl (or Shift) while clicking.'

    def __init__(self, app, fpath, sheet=''):
        super().__init__(app, 'Gene list: panels of an Excel file', '', (('Use panels', True), ('Cancel', None)))
        self.app = app
        self.fpath = Path(fpath)
        self.book = self.sheet = self.chosen = None     # PanelBook, PanelSheet, GeneList of the selected panels
        self.panels = ()                                # names of the selected panels
        self._nr = 0                                    # number of the last reading: an older result is ignored
        self._closed = False
        i, width_px = self.content_value, app.px(430)
        head = ttk.Frame(i)
        head.pack(fill='x')
        head.columnconfigure(1, weight=1)
        for row, text in enumerate(('File', 'Sheet')):
            ttk.Label(head, text=text, style='Bold.TLabel').grid(row=row, column=0, sticky='nw', padx=(0, 12),
                                                                 pady=(3 + 7 * row, 0))
        self.file_label = ttk.Label(head, wraplength=width_px, justify='left')
        self.file_label.grid(row=0, column=1, sticky='nw', pady=(3, 0))
        self.other_button = ttk.Button(head, text='Other file…', command=self.choose_file)
        self.other_button.grid(row=0, column=2, sticky='ne', padx=(12, 0))
        self.sheet_field = ttk.Combobox(head, state='readonly', width=40)
        self.sheet_field.grid(row=1, column=1, sticky='w', pady=(7, 0))
        self.sheet_field.bind('<<ComboboxSelected>>', lambda e: self.show_sheet(self.sheet_field.get()))
        tab = ttk.Frame(i)
        tab.pack(fill='both', expand=True, pady=(12, 0))
        b = self.table = ttk.Treeview(tab, columns=('panel', 'symbols'), show='headings', selectmode='extended',
                                      height=12)
        for column_no, title_text, width, anchor_pos in (('panel', 'Panel', 380, 'w'), ('symbols', 'Symbols', 90, 'e')):
            b.heading(column_no, text=title_text, anchor=anchor_pos)
            b.column(column_no, width=app.px(width), stretch=column_no == 'panel', anchor=anchor_pos)
        sb = ttk.Scrollbar(tab, orient='vertical', command=b.yview)
        b.configure(yscrollcommand=sb.set)
        sb.pack(side='right', fill='y')
        b.pack(side='left', fill='both', expand=True)
        b.bind('<<TreeviewSelect>>', lambda e: self._selected())
        b.bind('<Double-1>', lambda e: self.done(True) if b.identify_row(e.y) else None)
        self.info = ttk.Label(i, wraplength=app.px(500), justify='left')
        self.info.pack(anchor='w', fill='x', pady=(8, 0))
        self._open(sheet)

    def _say(self, text, colour='pale') -> None:
        self.info.configure(text=text, style=LABEL_STYLE[colour])

    def _work(self, fn, ok) -> None:
        """fn in the worker thread of the app (it must not refer to this window), then ok(result) in the main thread."""
        self._nr += 1
        nr = self._nr
        self.sheet = self.chosen = None
        self.table.delete(*self.table.get_children())
        self.buttons['Use panels'].state(['disabled'])
        self._say('Reading the Excel file …')

        def current(then):
            return lambda val: then(val) if nr == self._nr and not self._closed else None
        self.app.order(fn, current(ok), current(self._read_error))

    def _read_error(self, x) -> None:
        self._say(capital(x) if isinstance(x, K.CoreError) else f'Program error: {type(x).__name__}: {x}', 'err')
        if not isinstance(x, K.CoreError):
            self.app.program_error(x)

    def _open(self, sheet) -> None:
        """Opens self.fpath; then the given sheet or, if the file has only one, that one."""
        self.book = None
        self.file_label.configure(text=str(self.fpath))
        self.sheet_field.configure(values=())
        self.sheet_field.set('')
        fpath = self.fpath
        self._work(lambda: GL.PanelBook(fpath), lambda book: self._opened(book, sheet))

    def _opened(self, book, sheet) -> None:
        self.book = book
        names = book.sheet_names
        self.sheet_field.configure(values=names, height=min(20, max(1, len(names))))
        if sheet in names or len(names) == 1:
            return self.show_sheet(sheet if sheet in names else names[0])
        self._say('Choose the sheet with the gene panels.' if names else 'This file has no sheet with cells.',
                  'accent' if names else 'err')

    def show_sheet(self, name) -> None:
        if self.book is None:
            return                              # the file is still being read
        self.sheet_field.set(name)
        book = self.book
        self._work(lambda: book.sheet(name), self._sheet_read)

    def _sheet_read(self, sheet) -> None:
        self.sheet = sheet
        for k, p in enumerate(sheet.panels):
            self.table.insert('', 'end', iid=str(k), values=(p.name, len(p.entries) + len(p.cells)))
        if not sheet.panels:
            return self._say('This sheet has no panels. Expected: one column per panel, the panel name above its genes.',
                             'err')
        self.table.focus_set()
        self.table.focus('0')
        self._say(self.HINT)

    def _selected(self) -> None:
        """Number of symbols of the selected panels, or why they cannot be used (empty, the same name twice)."""
        if self.sheet is None:
            return                              # the rows of the previous sheet are gone, the next one is being read
        picked = [self.sheet.panels[int(k)].name for k in self.table.selection()]
        self.panels, self.chosen = tuple(picked), None
        if not picked:
            self._say(self.HINT)
        else:
            try:
                self.chosen = gl = GL.from_book(self.book, picked, self.sheet.name)
            except GL.GeneListError as x:
                self._say(capital(x), 'err')
            else:
                several = len(picked) > 1
                text = (f'{len(picked)} panels chosen' if several else f'Panel "{picked[0]}" chosen') + \
                    f': {gl.count} symbols' + (' (a gene in several panels counts once).' if several else '.')
                self._say('\n'.join([text, *gl.notes]), 'warn' if gl.notes else 'text')
        self.buttons['Use panels'].state(['!disabled'] if self.chosen else ['disabled'])

    def choose_file(self) -> None:
        """"Other file…": another Excel file stays in this window, a text list closes it."""
        fpath = self.app.gene_list_file(self, self.fpath.parent)
        if not fpath:
            return
        try:
            workbook = GL.is_workbook(fpath)
        except GL.GeneListError as x:
            return self._say(capital(x), 'err')
        if not workbook:
            return self.done({'path': fpath})
        sheet = self.sheet_field.get() if Path(fpath) == self.fpath else ''    # the same file, e.g. after a change
        self.fpath = Path(fpath)
        self._open(sheet)

    def done(self, val) -> None:
        if val is True:
            if self.chosen is None:
                return                          # Return key or double click without a usable panel
            val = {'path': str(self.fpath), 'sheet': self.sheet.name, 'panels': self.panels, 'gene_list': self.chosen}
        self._closed = True
        super().done(val)


class DownloadDialog(Dialog):
    """"Download…" (0.5.2): catalogue (models, genomes) with the status of each file, download (resumable), "Use a
    file…", from 0.5.3 "Delete" per row (file, download remainder), from 0.5.6 the ClinVar row (Download/Update, "Resume",
    "Build" = index from the already loaded file, "Delete" = all versions; "Use a file…" takes a
    ClinVar .vcf.gz), from 0.5.10 the MANE row (two files, one row). The work runs in its own thread, messages come via a queue (after(), Tk only in the
    main thread). While something runs, the buttons are locked; closing asks."""

    def __init__(self, app):
        super().__init__(app, 'Download', '', (('Close', None),))
        self.app = app
        self.q = queue.Queue()
        self.cancel_event = threading.Event()
        self.thread = None
        self.kind = None                 # load | file (what is running right now)
        self.title_text = ''                 # name of what is running right now (for the log when closing)
        self.installed = False        # something was added or removed in the program directory (the app then re-checks the VCF)
        self._closed = False
        self._samples = []               # (time, bytes) of the last seconds for the speed
        self._phase = None
        self._clinvar_t0, self._clinvar_loaded, self._clinvar_from = 0.0, 0, 0     # 0.5.7 (B4)
        self.lines = {}
        width_px = app.px(760)          # 0.5.10: wider texts instead of a higher window (one more row)
        i = self.content_value
        ttk.Label(i, text='Only this window connects to the internet: models come from Hugging Face '
                          '(HuggingFaceBio/Carbon-X-GGUF), genomes from UCSC, ClinVar and MANE from NCBI. VCF files and '
                          'results never leave this PC.', style='Pale.TLabel', wraplength=width_px, justify='left').pack(anchor='w', fill='x')
        for text in app.drive_notes():
            ttk.Label(i, text=text, style='Warn.TLabel', wraplength=width_px, justify='left').pack(
                anchor='w', fill='x', pady=(8, 0))
        tab = ttk.Frame(i)
        tab.pack(fill='x', pady=(4, 0))
        tab.columnconfigure(0, weight=1)
        line = 0
        for kind, title_text in (('model_file', 'Models'), ('assembly', 'Reference genomes')):
            ttk.Label(tab, text=title_text, style='Bold.TLabel').grid(row=line, column=0, columnspan=5, sticky='w',
                                                                  pady=(12, 2))
            line += 1
            for e in L.catalog(kind):
                line = self._file_row(tab, line, e.key_str, (e,))
        # 0.5.6: ClinVar (not a catalogue entry: NCBI only knows name and size, the index is built afterwards)
        ttk.Label(tab, text='Databases (optional)', style='Bold.TLabel').grid(
            row=line, column=0, columnspan=5, sticky='w', pady=(12, 2))
        line += 1
        ttk.Label(tab, text='ClinVar (NCBI), GRCh38').grid(row=line, column=0, sticky='w')
        self.clinvar_size = ttk.Label(tab, text='', style='Pale.TLabel')
        self.clinvar_size.grid(row=line, column=1, sticky='e', padx=(12, 0))
        state_info = ttk.Label(tab, text='', width=22)
        state_info.grid(row=line, column=2, sticky='w', padx=(16, 0))
        button = ttk.Button(tab, text='Download', width=10, command=self.clinvar_download)
        button.grid(row=line, column=3, sticky='e', padx=(8, 0))
        delete_button = ttk.Button(tab, text='Delete', width=8, command=self.clinvar_delete)
        delete_button.grid(row=line, column=4, sticky='e', padx=(6, 0))
        line += 1
        ttk.Label(tab, text='Weekly file from NCBI; "Update" fetches a newer week. A search index is built once '
                            '(1–2 min, about 300 MB).', style='Pale.TLabel', wraplength=width_px,
                  justify='left').grid(row=line, column=0, columnspan=5, sticky='w', pady=(0, 4))
        line = self._file_row(tab, line + 1, 'mane', tuple(L.catalog('mane')))          # 0.5.10
        self.clinvar_line = (state_info, button, delete_button)
        self._clinvar_what = 'download_entry'
        self._clinvar_action = ('download_entry', None)      # what the ClinVar button does: load | build (with the path of the .vcf.gz)
        d = ttk.Frame(i)
        d.pack(fill='x', pady=(14, 0))
        self.file_button = ttk.Button(d, text='Use a file…', command=self.choose_file)
        self.file_button.pack(side='left', anchor='n')
        ttk.Label(d, text='A model (.gguf), genome (.2bit), ClinVar or MANE file (.gz) from the web browser, a USB '
                          'stick or a network drive: it is linked or copied into the program folder and checked.',
                  style='Pale.TLabel', wraplength=width_px - app.px(130), justify='left').pack(
            side='left', fill='x', expand=True, padx=(10, 0))
        self.bar = ttk.Progressbar(i, mode='determinate', maximum=1, value=0)
        self.bar.pack(fill='x', pady=(16, 0))
        self.text = ttk.Label(i, text='', style='Pale.TLabel', wraplength=width_px, justify='left')
        self.text.pack(anchor='w', fill='x', pady=(4, 0))
        self.stop_button = ttk.Button(self.toolbar, text='Cancel download', command=self.cancel)
        self.stop_button.pack(side='right', padx=(8, 0))
        self.show_state()
        self.after(100, self._fetch)

    def _file_row(self, tab, line, key_str, files) -> int:
        """Row of a catalogue file, or of files that belong together (MANE): title, size, state, "Download", "Delete",
        below it the note. Returns the next free line of the table."""
        e = files[0]
        ttk.Label(tab, text=e.title_text + ('  (recommended)' if e.recommended else '')).grid(
            row=line, column=0, sticky='w')
        ttk.Label(tab, text=size_text(sum(x.bytes for x in files)), style='Pale.TLabel').grid(
            row=line, column=1, sticky='e', padx=(12, 0))
        state_info = ttk.Label(tab, text='', width=22)
        state_info.grid(row=line, column=2, sticky='w', padx=(16, 0))
        button = ttk.Button(tab, text='Download', width=10, command=lambda: self.download_entry(files))
        button.grid(row=line, column=3, sticky='e', padx=(8, 0))
        delete_button = ttk.Button(tab, text='Delete', width=8, command=lambda: self.remove(files))
        delete_button.grid(row=line, column=4, sticky='e', padx=(6, 0))
        ttk.Label(tab, text=e.note, style='Pale.TLabel').grid(row=line + 1, column=0, columnspan=5, sticky='w',
                                                              pady=(0, 4))
        self.lines[key_str] = (files, state_info, button, delete_button)
        return line + 2

    # ------------------------------------------------------------ Display
    def busy(self) -> bool:
        return self.thread is not None and self.thread.is_alive()

    def show_state(self) -> None:
        idle = not self.busy()
        for files, state_info, button, delete_button in self.lines.values():
            z, n = L.set_state(self.app.folder_for(files[0].kind), files)
            total = sum(e.bytes for e in files)
            if z == 'present':
                text, style_name, button_text, switched_on = 'installed', 'Good.TLabel', 'Download', False
            elif z == 'part':
                text, style_name, button_text, switched_on = f'{min(99, n * 100 // total)} % downloaded', 'Warn.TLabel', 'Resume', \
                    True
            elif z == 'other':
                text, style_name, button_text, switched_on = 'other file (size differs)', 'Warn.TLabel', 'Download', False
            else:
                text, style_name, button_text, switched_on = 'not installed', 'Pale.TLabel', 'Download', True
            state_info.configure(text=text, style=style_name)
            button.configure(text=button_text)
            button.state(['!disabled'] if switched_on and idle else ['disabled'])
            delete_button.state(['!disabled'] if z != 'missing' and idle else ['disabled'])
        self._show_clinvar(idle)
        self.file_button.state(['!disabled'] if idle else ['disabled'])
        self.stop_button.state(['!disabled'] if not idle else ['disabled'])
        self.stop_button.configure(text={'file_path': 'Cancel copy', 'clinvar': 'Cancel'}.get(self.kind, 'Cancel download'))

    def _versions(self) -> list:
        """C.versions() of the program directory; a read error (folder is disappearing right now) counts as empty."""
        try:
            return C.versions(self.app.folder_for('source'))
        except OSError:
            return []

    def _show_clinvar(self, idle) -> None:
        """ClinVar row: installed (newest valid version) / download incomplete / index not built / not installed;
        the button is called Download, Update (looks for a newer week), Resume (download remainder) or Build (index from the
        finished file, without internet)."""
        state_info, button, delete_button = self.clinvar_line
        vs = self._versions()
        valid = next((v for v in vs if v['valid']), None)
        open_ = next((v for v in vs if not v['valid'] and (valid is None or v['version'] > valid['version'])),
                     None)
        if open_ is not None and open_['gz']:
            self._clinvar_action, button_text, text = ('building', open_['gz']), 'Build', 'index not built'
        elif open_ is not None and open_['part']:
            self._clinvar_action, button_text, text = ('download_entry', None), 'Resume', 'download incomplete'
        else:
            self._clinvar_action, button_text, text = ('download_entry', None), 'Update' if valid else 'Download', \
                'not installed'
        if valid is not None:
            text, style_name = f'installed ({valid["version"]})', 'Good.TLabel'
        else:
            style_name = 'Pale.TLabel' if text == 'not installed' else 'Warn.TLabel'
        state_info.configure(text=text, style=style_name)
        self.clinvar_size.configure(text=size_text(sum(v['bytes'] for v in vs)) if vs else 'about 200 MB')
        button.configure(text=button_text)
        button.state(['!disabled'] if idle else ['disabled'])
        delete_button.state(['!disabled'] if vs and idle else ['disabled'])

    def message(self, text, colour='pale') -> None:
        self.text.configure(text=text, style=LABEL_STYLE[colour])

    def _progress(self, title_text, phase, n, total) -> None:
        now = time.monotonic()
        if phase != self._phase:
            if self.kind == 'clinvar' and phase == 'building' and self._clinvar_loaded:   # 0.5.7 (B4)
                further = (f'; resumed at {number(self._clinvar_from / 1e6, 1)} MB' if self._clinvar_from > L.BLOCK
                          else '')          # Review 0.5.7: on Resume the time counts only this session
                self.app.log_sink(f'ClinVar download finished ({number(self._clinvar_loaded / 1e6, 1)} MB in '
                                   f'{now - self._clinvar_t0:.0f} s{further})')
                self._clinvar_loaded = 0
            self._phase, self._samples = phase, []
        if self.kind == 'clinvar' and phase == 'download_entry':
            if not self._clinvar_loaded:
                self._clinvar_from = n                         # first message comes after at most one block (L.BLOCK)
            self._clinvar_loaded = total                   # file size (on Resume including the already loaded part)
        self._samples = [p for p in self._samples if now - p[0] <= 8] + [(now, n)]
        self.bar.configure(maximum=max(1, total), value=n)
        state_info = f'{size_text(n)} of {size_text(total)}'
        if phase == 'check':
            return self.message(f'{title_text}: checking {state_info} …')
        bps = None
        (t0, n0), (t1, n1) = self._samples[0], self._samples[-1]
        if t1 - t0 >= 1 and n1 > n0:
            bps = (n1 - n0) / (t1 - t0)
        if phase == 'building':                # 0.5.6: ClinVar index (n = bytes read of the .vcf.gz)
            remainder = f'  ·  {approx((total - n) / bps)} left' if bps else ''
            return self.message(f'{title_text}: building the search index, {min(99, n * 100 // max(1, total))} %{remainder}')
        speed = f'  ·  {number(bps / 1e6, 1)} MB/s  ·  {approx((total - n) / bps)} left' if bps else ''
        self.message(f'{"Downloading" if phase == "download_entry" else "Copying"} {title_text}: {state_info}{speed}')

    # ------------------------------------------------------------ Work
    def _start_run(self, kind, title_text, fn) -> None:
        if self.app.download_thread_active():
            return self.message('The previous download is still stopping. Please try again in a moment.', 'warn')
        self.cancel_event.clear()
        self.kind, self.title_text = kind, title_text
        q, cancel_event = self.q, self.cancel_event

        def report(phase, n, total):
            q.put(('progress_cb', title_text, phase, n, total))

        def runner():
            try:
                q.put(('ok', fn(report, cancel_event)))
            except (L.Cancelled, K.Cancelled):           # K: ClinVar-Index (0.5.6)
                q.put(('aborted', title_text))
            except (L.DownloadError, K.CoreError) as x:         # K.CoreError: C.ClinVarIndexError
                q.put(('err', f'{title_text}: {x}'))
            except Exception as x:           # program error: back to the main thread
                q.put(('program_error', x))
        self.thread = threading.Thread(target=runner, name='seqverdict-download', daemon=True)
        self.app.download_thread = self.thread
        self._phase = None
        self.bar.configure(maximum=1, value=0)
        self.thread.start()
        self.show_state()

    def download_entry(self, files) -> None:
        """Download/Resume of a row: the files that are not there yet."""
        if self.busy():
            return
        folder, e = self.app.folder_for(files[0].kind), files[0]
        files = [x for x in files if L.app_state(folder, x)[0] != 'present']
        self.message(f'{e.title_text}: connecting to {e.url.split("/")[2]} …')
        for x in files:
            self.app.log_sink(f'Download started: {x.file_path} from {x.url}')
        self._start_run('download_entry', e.title_text, lambda report, cancel_event: (
            'download_entry', files, L.download_set(files, folder, report, cancel_event)))

    def choose_file(self, fpath=None) -> None:
        if self.busy():
            return
        if fpath is None:
            start = Path.home() / 'Downloads'
            fpath = filedialog.askopenfilename(
                parent=self, title='Choose a model (.gguf), genome (.2bit), ClinVar (.vcf.gz) or MANE (MANE….gz) file',
                initialdir=str(start) if start.is_dir() else None,
                filetypes=[('Model, genome, ClinVar or MANE', '*.gguf *.2bit *.vcf.gz *.gff.gz *.txt.gz'),
                           ('All files', '*')])
        if not fpath:
            return
        name = Path(fpath).name
        if name.lower().endswith('.vcf.gz'):         # 0.5.6: ClinVar (the header is checked before copying)
            return self._clinvar_start(f'{name}: checking …', f'ClinVar file chosen: {fpath}',
                                         lambda sources, assembly, report, cancel_event: C.adopt_file(
                                             fpath, sources, assembly, report, cancel_event), what='file_path')
        self.message(f'{name}: …')
        if L.kind_from_name(name) == 'mane':         # 0.5.10: the second file comes along if it lies next to it
            target_folder = self.app.folder_for('mane')
            return self._start_run('file_path', name, lambda report, cancel_event: ('mane', fpath, L.adopt_set(
                fpath, target_folder, report, cancel_event)))
        folder = {'model_file': self.app.folder_for('model_file'), 'assembly': self.app.folder_for('assembly')}
        self._start_run('file_path', name, lambda report, cancel_event: ('file_path', fpath, L.adopt(
            fpath, progress_cb=report, cancel_event=cancel_event, folder=folder)))

    def remove(self, files) -> None:
        """"Delete" of a row: asks, deletes file(s) and download remainder, for MANE also the cache, reports it to the
        app (model choice, gene list, re-check the VCF)."""
        if self.busy():
            return
        e = files[0]
        folder = self.app.folder_for(e.kind)
        z, n = L.set_state(folder, files)
        if z == 'missing':
            return self.show_state()
        target_path = Path(folder) / e.file_path
        names = ' and '.join(x.file_path for x in files)
        it, is_ = ('it', 'is') if len(files) == 1 else ('them', 'are')
        link = z != 'part' and L.linked(target_path)
        if z == 'part':
            title_text = f'Delete the downloaded part of {e.title_text}?'
            text = f'{size_text(n)} downloaded so far. A new download starts from the beginning.'
        else:
            title_text = f'Delete {e.title_text}?'
            text = (f'{names} ({size_text(n)}) {is_} removed from the program folder. '
                    + ('It is linked to your own copy (Use a file…): that copy stays, no disk space is freed. '
                       if link and len(files) == 1 else '')
                    + ('Without it, VCF files on ' + e.key_str + ' cannot be checked. ' if e.kind == 'assembly' else '')
                    + ('Without them, the columns MANE_… and Gene_List of the Excel file stay empty. '
                       if e.kind == 'mane' else '')
                    + f'"Download" or "Use a file…" brings {it} back.')
        if not self.app.ask(title_text, text, (('Keep', False), ('Delete', True)), standard=0):
            return
        try:
            free_space = sum(L.remove(folder, x) for x in files) + (M.remove_cache(folder) if e.kind == 'mane' else 0)
        except OSError as x:
            text = (f'{names}: could not be deleted ({x.strerror or x}). Close other programs that use {it}, then '
                    'try again.')
            self.message(text, 'err')
            self.app.log_sink(text)
            if e.kind == 'mane':
                self.installed = True               # perhaps one of the two files is gone already
                self.app.mane_changed()
            return self.show_state()
        self.installed = True
        what = 'downloaded part' if z == 'part' else ('link' if link else 'file') + ('s' if len(files) > 1 else '')
        text = (f'{names}: {what} deleted from {folder}' + (f' ({size_text(free_space)} freed).' if free_space else '.'))
        self.message(text, 'good')
        self.app.deleted(target_path, text)
        self.show_state()

    # ------------------------------------------------------------ ClinVar (0.5.6)
    def _clinvar_start(self, message, log_sink, fn, what='download_entry') -> None:
        self._clinvar_what = what                     # load | file (text, if nothing changes)
        self._clinvar_t0, self._clinvar_loaded = time.monotonic(), 0     # 0.5.7 (B4): log "download finished"
        sources = self.app.folder_for('source')
        assembly = self.app.hg38_for_clinvar()
        before = self.app.clinvar_id()
        self.message(message)
        self.app.log_sink(log_sink)

        def work(report, cancel_event):                  # worker thread
            try:
                return 'clinvar', before, fn(sources, assembly, report, cancel_event)
            except (OSError, sqlite3.Error) as x:    # the rest (creating folders, renaming …); copy, index build and
                cause = getattr(x, 'strerror', None) or str(x)       # download report their errors themselves
                raise K.CoreError(f'{cause} ({type(x).__name__}). Check that {sources} is writable and has about '
                                   '500 MB free.') from None
        self._start_run('clinvar', 'ClinVar', work)

    def clinvar_download(self) -> None:
        """Download/Update/Resume (newest week from NCBI, then index) or Build (index from the finished file)."""
        if self.busy():
            return
        kind, gz = self._clinvar_action
        if kind == 'building':
            return self._clinvar_start('ClinVar: building the search index …', f'ClinVar index build started: {gz}',
                                         lambda sources, assembly, report, cancel_event: C.adopt_file(
                                             gz, sources, assembly, report, cancel_event))
        host = C.URL_BASE.split('/')[2]
        self._clinvar_start(f'ClinVar: connecting to {host} …', f'ClinVar download started from {C.URL_BASE}',
                              lambda sources, assembly, report, cancel_event: C.download_and_build(
                                  sources, assembly=assembly, progress_cb=report, cancel_event=cancel_event))

    def _clinvar_done(self, before, fpath) -> None:
        fpath = Path(fpath)
        try:
            with C.ClinVarIndex(fpath) as ix:
                meta = dict(ix.meta)
        except C.ClinVarIndexError:
            meta = {}
        version = meta.get('version') or fpath.parent.name
        if before is not None and before == self.app.clinvar_id(fpath):
            text = (f'ClinVar {version} is already installed, nothing changed.' if self._clinvar_what == 'file_path' else
                    f'ClinVar {version} is the newest version and already installed.')
            self.message(text, 'good')
            self.app.log_sink(text)
            return
        self.installed = True
        n = meta.get('variants', '')
        suffix_text = ', indels left-aligned with hg38' if meta.get('normalized') == 'yes' else ''
        text = (f'ClinVar {version}: ' + ('downloaded (md5 checked), ' if meta.get('url') else '')
                + 'search index built' + (f' ({int(n):,} variants{suffix_text})' if n.isdigit() else '') + '.')
        vs = self._versions()
        newer = next((v['version'] for v in vs if v['valid'] and v['version'] > version), None)
        if newer:                                    # e.g. "Use a file…" with an older week
            text += f' SeqVerdict keeps using the newer version {newer}.'
        self.message(text, 'warn' if newer else 'good')
        self.app.clinvar_changed(text)
        old_items = [v for v in vs if v['version'] < version]
        if newer or not old_items:
            return
        free_space = sum(v['bytes'] for v in old_items)
        if self.app.ask('Delete older ClinVar data?',
                          f'ClinVar {", ".join(v["version"] for v in old_items)} ({size_text(free_space)}) is no longer used: '
                          f'SeqVerdict always uses the newest version ({version}). Excel files made with an older '
                          'version keep its date and checksum in the sheet "Run".',
                          (('Keep', False), ('Delete', True)), standard=0):
            self._clinvar_gone(old_items, 'older ClinVar data deleted')

    def clinvar_delete(self) -> None:
        """"Delete": all ClinVar versions (index, file, download remainder) after asking."""
        if self.busy():
            return
        vs = self._versions()
        if not vs:
            return self.show_state()
        free_space = sum(v['bytes'] for v in vs)
        if not self.app.ask('Delete the ClinVar data?',
                              f'ClinVar {", ".join(v["version"] for v in vs)} ({size_text(free_space)}) is removed from '
                              'the program folder (sources\\clinvar\\). Without it every variant goes to the DNA '
                              'model. "Download" brings it back.', (('Keep', False), ('Delete', True)), standard=0):
            return
        self._clinvar_gone(vs, 'ClinVar data deleted')

    def _clinvar_gone(self, versions, what) -> None:
        sources = self.app.folder_for('source')
        free_space = 0
        try:
            for v in versions:
                free_space += C.delete_version(sources, v['version'])
        except OSError as x:
            text = (f'ClinVar: could not be deleted ({x.strerror or x}). Close other programs that use it, then '
                    'try again.')
            self.message(text, 'err')
            self.app.clinvar_changed(text)         # partially deleted: search for the index again
        else:
            text = f'{what}: {", ".join(v["version"] for v in versions)} ({size_text(free_space)} freed).'
            self.message(text, 'good')
            self.app.clinvar_changed(text)
        self.installed = True
        self.show_state()

    def _cancel_texts(self, window_closed=False) -> tuple:
        """(question, explanation, button, message) for cancel depending on what is running right now; window_closed: message for the
        log if the window is closed while cancelling."""
        closed_ = ' (window closed)' if window_closed else ''
        if self.kind == 'file_path' or (self.kind == 'clinvar' and self._phase == 'copy'):
            return ('Cancel the copy?', 'The file in the program folder is not changed.', 'Cancel copy',
                    f'{self.title_text}: copy cancelled{closed_}, nothing was changed.')
        if self.kind == 'clinvar' and self._phase == 'building':
            return ('Cancel the index build?', 'The downloaded ClinVar file is kept: "Build" builds the index later, '
                    'without the internet.', 'Cancel',
                    f'{self.title_text}: index build cancelled{closed_}. The downloaded file is kept: "Build" builds the index '
                    'later.')
        return ('Cancel the download?', 'The downloaded part is kept: "Resume" continues later, also after a '
                'restart.', 'Cancel download',
                f'{self.title_text}: download cancelled{closed_}. The downloaded part is kept: "Resume" continues, also after a '
                'restart.')

    def cancel(self) -> None:
        if self.busy():
            self.cancel_event.set()
            self.message('Stopping …')
            self.stop_button.state(['disabled'])

    def _fetch(self) -> None:
        if self._closed:
            return
        try:
            while True:
                m = self.q.get_nowait()
                self._process(m)
        except queue.Empty:
            pass
        if not self._closed:
            self.after(100, self._fetch)

    def _process(self, m) -> None:
        kind = m[0]
        if kind == 'progress_cb':
            return self._progress(*m[1:])
        self.thread = None
        self.bar.configure(value=0)
        if kind == 'ok':
            how, a, res = m[1]
            if how == 'clinvar':
                self.kind = None
                self._clinvar_done(a, res)
                return self.show_state()
            self.installed = True
            if how == 'download_entry':
                e = a[0]
                self.message(f'{e.title_text}: downloaded and checked ({e.algo.upper().replace("SHA256", "SHA-256")}).',
                             'good')
                for e, fpath in zip(a, res):
                    self.app.installed(fpath, e, f'downloaded from {e.url} ({size_text(e.bytes)}, {e.algo} checked)')
            elif how == 'mane':
                self._mane_adopted(a, res)
            else:
                u = res
                self.message(f'{u.target_path.name}: {self._how(u)}.' + (f'\n{u.warning}' if u.warning else ''),
                             'warn' if u.warning else 'good')
                self.app.installed(u.target_path, u.entry, f'taken from {a} ({self._how(u)})', u.warning)
        elif kind == 'aborted':
            text = self._cancel_texts()[3]
            self.message(text, 'warn')
            self.app.log_sink(text)
        elif kind == 'err':
            self.message(m[1], 'err')
            self.app.log_sink(m[1])
        elif kind == 'program_error':
            self.message(f'Program error: {type(m[1]).__name__}: {m[1]}', 'err')
            self.app.program_error(m[1])
        self.kind = None
        self.show_state()

    @staticmethod
    def _how(u) -> str:
        """How "Use a file…" took over a file, e.g. 'copied, sha256 checked'."""
        return {'linked': 'linked (same drive, no extra space)', 'copied': 'copied',
                'present': 'already in the program folder'}[u.kind] + (
            f', {u.entry.algo} checked' if u.entry and u.kind != 'present' else '')

    def _mane_adopted(self, source, parts) -> None:
        """"Use a file…" with a MANE file (0.5.10): what was taken over, and which file is still missing."""
        for u in parts:
            self.app.installed(u.target_path, u.entry, f'taken from {Path(source).parent} ({self._how(u)})')
        folder = self.app.folder_for('mane')
        missing = [e.file_path for e in L.catalog('mane') if L.app_state(folder, e)[0] != 'present']
        text = '\n'.join(f'{u.target_path.name}: {self._how(u)}.' for u in parts)
        if missing:
            text += f'\nStill missing: {" and ".join(missing)}. "Use a file…" again or "Resume" to download it.'
        self.message(text, 'warn' if missing else 'good')

    def done(self, val) -> None:
        if self.busy():
            ask, explanation, button, _ = self._cancel_texts()
            if not self.app.ask(ask, explanation, (('Keep running', False), (button, True)), standard=0):
                return
            self.cancel_event.set()
            # No one reads the "cancelled" message from the thread anymore (window closed): log here (0.5.3)
            self.app.log_sink(self._cancel_texts(window_closed=True)[3])
        self._closed = True
        super().done(val)


# ---------------------------------------------------------------- worker thread

class Worker(threading.Thread):
    """Runs pre-check and run one after the other. Reports ok/error to the GUI via post()."""

    def __init__(self, post):
        super().__init__(name='seqverdict-worker', daemon=True)
        self.q = queue.Queue()
        self._post = post

    def run(self) -> None:
        while True:
            no, fn = self.q.get()
            try:
                val = fn()
            except BaseException as x:        # everything back to the GUI, the thread keeps running
                self._post(('err', no, x))
            else:
                self._post(('ok', no, val))


# ---------------------------------------------------------------- Main window

class App(tk.Tk):
    def __init__(self, llama_exe=None, model_file=None, genome_folder='', settings=None, gpu_exe=None,
                 models=None, force='auto', log_folder=None, autostart=False, program_folder=None,
                 offer_download=False):
        super().__init__()
        self.title(TITLE)
        self.logo = self._set_logo()
        try:
            if log_folder:
                Path(log_folder).mkdir(parents=True, exist_ok=True)
        except OSError:
            log_folder = None
        try:
            self.scale = min(3.0, max(1.0, self.winfo_fpixels('1i') / 96))
        except tk.TclError:
            self.scale = 1.0
        self.line = theme(self, self.scale)
        self.llama_exe = llama_exe            # CPU build: path, or list (smoke test: [python, fake_server.py])
        self.gpu_exe = gpu_exe                # Vulkan build (llama/vulkan/) or None
        self.file_path = SettingsFile(settings)
        self.models = [Path(m) for m in (models or ([model_file] if model_file else []))]
        last_time = self.file_path.get('model_last')
        picked = Path(model_file) if model_file else next((m for m in self.models if m.name == last_time),
                                                 self.models[0] if self.models else None)
        self.model_file = picked
        self.genome_folder = str(genome_folder or '')
        self.program_folder = Path(program_folder) if program_folder else K.program_folder()   # models/, genome/
        self.download_thread = None               # download/takeover of the "Download…" dialog (may still be running)
        self._download_dlg = None
        self.force = force            # auto | cpu | gpu (command line --device, for tests; see run_mode)
        self.log_folder = Path(log_folder) if log_folder else Path(tempfile.gettempdir()) / 'SeqVerdict'
        self.autostart = autostart
        self.gpus = None                      # None = search running; [] = no graphics card
        self.gpu_message = ''                 # error from --list-devices
        self._run_device = None              # device of the running run (time key; after a crash: CPU)
        self._run_display = None             # its name for display and Excel (only used graphics cards)
        self.build = None                     # 'b12774 (…)' from llama-server --version
        self.app_state = 'empty'                 # empty | check | ready | err | running | stops | done
        self.vcf = None
        self.runner = None                      # run of the checked VCF (stays for start and continue)
        self.v = None                         # result of the pre-check
        self.ps = None                        # preview of the progress file (Run.progress)
        self.vcf_state = None                 # (mtime, size) at the pre-check
        self.writable = True
        self.output_folder = ''              # only set if the folder of the VCF is not writable
        self.excel = None
        self._server = None                   # running llama-server (set by the worker thread)
        self._start = None
        self._closed = False
        self._close_after_run = False
        self._excel_only = False               # run without an open variant: only the Excel file (done in < 1 s)
        self._post = queue.Queue()
        self._callbacks = {}
        self._nr = 0
        self.clinvar = None                   # newest valid ClinVar index (0.5.6) or None
        self.clinvar_meta = {}
        self.mane = None                      # folder with both MANE files (0.5.10) or None
        self.gene_list_clear()                # chosen gene list (not remembered)
        self.worker = Worker(self._post.put)
        self.worker.start()
        self._build()
        self.protocol('WM_DELETE_WINDOW', self.close_window)
        self.after(50, self._fetch)
        self.after(1000, self._clock)
        self.log_sink(f'{K.PROGRAM} {K.VERSION}: {K.PURPOSE}, no diagnostics.')
        if not self.logo:
            self.log_sink(f'Logo missing ({logo_folder()}): window shows the Tk feather.')
        if not self.gpu_exe:
            self.gpus = []
        self.clinvar_read()
        self.mane_read()
        self._show_program_parts()
        self._empty_precheck()
        if self._exe_present():
            self.order(lambda: S.build_text(self.llama_exe or self.gpu_exe), self._build_ok, lambda x: None)
        if self.gpu_exe:
            self.order(lambda: S.device_list(self.gpu_exe), self._devices_ok,
                         lambda x: self._devices_ok(([], f'{type(x).__name__}: {x}')))
        self._set_state('empty')
        self.status('Choose a VCF file (unfiltered, .vcf or .vcf.gz).')
        if offer_download and not autostart:
            self.after(400, self._first_start_download)

    # ------------------------------------------------------------ Layout
    def _set_logo(self) -> list:
        """Logo for window and taskbar (replaces the Tk feather). If logo/ is missing, the feather stays (no error).
        Only iconphoto, also on Windows (Tk picks the matching size per screen). No iconbitmap with the .ico:
        a Windows laptop (0.5.0) showed an empty window icon with it, because Tk 8.6 cannot read the PNG entries of the
        .ico written by Pillow (Explorer can, therefore the exe has the logo)."""
        folder = logo_folder()
        try:
            images = [tk.PhotoImage(master=self, file=str(folder / f'seqverdict-{g}.png'))
                      for g in (256, 48, 32, 24, 16)]
            self.iconphoto(True, *images)
            return images                        # keep the reference, otherwise the image disappears
        except (tk.TclError, OSError):
            return []

    def px(self, n) -> int:
        """Pixels at 100 percent scaling -> pixels on this screen."""
        return round(n * self.scale)

    def _build(self) -> None:
        width_px = min(self.px(960), self.winfo_screenwidth() - 40)      # 150 % on Full HD: not higher than
        height_px = min(self.px(820), self.winfo_screenheight() - 80)      # the screen (the table becomes smaller)
        self.geometry(f'{width_px}x{height_px}')
        self.minsize(min(self.px(800), width_px), min(self.px(600), height_px))
        header = ttk.Frame(self, padding=(16, 12, 16, 2))
        header.pack(fill='x')
        ttk.Label(header, text=K.PROGRAM, style='Title.TLabel').pack(side='left')
        ttk.Label(header, text=f'{K.VERSION}  ·  {K.PURPOSE}  ·  no diagnostics',
                  style='Pale.TLabel').pack(side='left', padx=(10, 0), pady=(5, 0))

        line = ttk.Frame(self, padding=(16, 10, 16, 4))
        line.pack(fill='x')
        ttk.Label(line, text='VCF file', style='Bold.TLabel').pack(side='left')
        self.vcf_text = tk.StringVar(value='')
        ttk.Entry(line, textvariable=self.vcf_text, state='readonly').pack(side='left', fill='x', expand=True,
                                                                             padx=(10, 8))
        self.choose_button = ttk.Button(line, text='Choose …', command=self.vcf_dialog)
        self.choose_button.pack(side='right')

        info = self.info = ttk.Frame(self, padding=(16, 6, 16, 2))
        info.pack(fill='x')
        info.columnconfigure(1, weight=1)
        base = tkfont.nametofont('TkDefaultFont')
        self._key_width = max(base.measure(t) for _, t in INFO_LINES) + 16
        info.columnconfigure(0, minsize=self._key_width)
        self.values_list = {}
        for i, (k, title_text) in enumerate(INFO_LINES):
            key_val = ttk.Label(info, text=title_text, style='Pale.TLabel')
            key_val.grid(row=i, column=0, sticky='nw', pady=1)
            val = ttk.Label(info, text='–', justify='left')
            val.grid(row=i, column=1, columnspan=2, sticky='nw', pady=1)          # with a button: see _wrap()
            self.values_list[k] = (key_val, val)
        self.output_button = ttk.Button(info, text='Choose folder …', command=self.choose_output)
        gene = ttk.Frame(info)                                                    # 0.5.10
        gene.grid(row=[k for k, _ in INFO_LINES].index('mane'), column=2, sticky='ne')
        self.gene_button = ttk.Button(gene, text='Gene list…', command=self.choose_gene_list)
        self.gene_button.pack(side='right', padx=(12, 0))
        self.gene_remove_button = ttk.Button(gene, text='Remove', command=lambda: self.set_gene_list(''))
        info.bind('<Configure>', self._wrap)

        opt = ttk.Frame(self, padding=(16, 8, 16, 2))
        opt.pack(fill='x')
        self.reasoning = tk.BooleanVar(value=False)
        self.reasoning_button = ttk.Checkbutton(
            opt, text='Include reasoning (much slower; the verdict stays the same)',
            variable=self.reasoning, command=self._reasoning_changed)
        self.reasoning_button.pack(side='left')
        self.advanced_button = ttk.Button(opt, text='Advanced settings…', command=self.advanced)
        self.advanced_button.pack(side='right')
        self.download_button = ttk.Button(opt, text='Download…', command=self.download_entry)
        self.download_button.pack(side='right', padx=(0, 8))
        self.model_choice = tk.StringVar(value=self.model_file.name if self.model_file else '')
        self.model_field = ttk.Combobox(opt, textvariable=self.model_choice, state='readonly',
                                        values=[m.name for m in self.models],
                                        width=max([len(m.name) for m in self.models] + [12]) + 2)
        self.model_field.bind('<<ComboboxSelected>>', lambda e: self.model_chosen(self.model_choice.get()))
        self.model_label = ttk.Label(opt, text='Model')
        if len(self.models) > 1:
            self.model_field.pack(side='right', padx=(0, 16))
            self.model_label.pack(side='right', padx=(0, 8))

        fs = ttk.Frame(self, padding=(16, 8, 16, 2))
        fs.pack(fill='x')
        self.bar = ttk.Progressbar(fs, mode='determinate', maximum=1, value=0)
        self.bar.pack(fill='x')
        z = ttk.Frame(fs)
        z.pack(fill='x', pady=(4, 0))
        self.progress_text = ttk.Label(z, text='', style='Pale.TLabel', justify='left')
        self.progress_text.pack(side='left')
        self.clock_text = ttk.Label(z, text='', style='Pale.TLabel')
        self.clock_text.pack(side='right')
        # 0.5.7: long done line (ClinVar part) wraps instead of being cut off on the right
        z.bind('<Configure>', lambda e: self.progress_text.configure(
            wraplength=max(200, e.width - self.clock_text.winfo_reqwidth() - self.px(24))))

        bottom = ttk.Frame(self, padding=(16, 4, 16, 14))
        bottom.pack(side='bottom', fill='x')
        self.status_text = ttk.Label(bottom, text='', style='Pale.TLabel', justify='left')
        self.status_text.pack(fill='x', pady=(0, 8))
        bottom.bind('<Configure>', lambda e: self.status_text.configure(wraplength=max(200, e.width - 36)))
        buttons = ttk.Frame(bottom)
        buttons.pack(fill='x')
        self.start_button = ttk.Button(buttons, text='Start', style='Accent.TButton', command=self.start_run, width=20)
        self.start_button.pack(side='right')
        self.cancel_button = ttk.Button(buttons, text='Cancel', command=self.cancel)
        self.cancel_button.pack(side='right', padx=(0, 8))
        self.excel_button = ttk.Button(buttons, text='Open Excel', command=lambda: self.open_path(self.excel))
        self.excel_button.pack(side='left')
        self.folder_button = ttk.Button(buttons, text='Open folder',
                                       command=lambda: self.open_path(str(Path(self.excel).parent)))
        self.folder_button.pack(side='left', padx=(8, 0))

        middle = ttk.Frame(self, padding=(16, 8, 16, 0))
        middle.pack(fill='both', expand=True)
        middle.columnconfigure(0, weight=1)
        # 0.5.10: in a low window the table shrinks to heading + 4 rows first, only then the log (before, only the log);
        # in a high window the table gets the space
        middle.rowconfigure(1, weight=1000, minsize=5 * int(ttk.Style(self).lookup('Treeview', 'rowheight')) + 16)
        middle.rowconfigure(3, weight=1)
        ttk.Label(middle, text='Results', style='Bold.TLabel').grid(row=0, sticky='w')
        tab = ttk.Frame(middle)
        tab.grid(row=1, sticky='nsew', pady=(4, 8))
        b = self.table = ttk.Treeview(tab, columns=('variant', 'verdict', 'p', 'secs'), show='headings',
                                        selectmode='browse', height=6)
        header_font, font_obj = tkfont.nametofont('TkHeadingFont'), tkfont.nametofont('TkDefaultFont')
        for column_no, title_text, pattern, anchor_pos in (('variant', 'Variant (plus strand)', 'chr12:25245350 CTTGATTCAGGA>C', 'w'),
                                             ('verdict', 'Verdict', max(K.NOT_SCORABLE, 'likely pathogenic '
                                                                       '(ClinVar)', key=font_obj.measure), 'w'),
                                             ('p', 'P(pathogenic)', '0.000', 'e'), ('secs', 'Seconds', '0000.0', 'e')):
            width_px = max(header_font.measure(title_text), font_obj.measure(pattern)) + self.px(28)
            b.heading(column_no, text=title_text, anchor=anchor_pos)
            b.column(column_no, width=width_px, minwidth=width_px if column_no != 'variant' else self.px(120),
                     stretch=column_no == 'variant', anchor=anchor_pos)
        for tag, colour in VERDICT_TAG.values():
            b.tag_configure(tag, foreground=F[colour])
        sb = ttk.Scrollbar(tab, orient='vertical', command=b.yview)
        b.configure(yscrollcommand=sb.set)
        b.pack(side='left', fill='both', expand=True)
        sb.pack(side='right', fill='y')
        ttk.Label(middle, text='Log', style='Bold.TLabel').grid(row=2, sticky='w')
        pr = ttk.Frame(middle)
        pr.grid(row=3, sticky='nsew', pady=(4, 0))
        self.log_field = tk.Text(pr, height=5, wrap='word', background=F['field_name'], foreground=F['text'],
                                      insertbackground=F['text'], relief='flat', highlightthickness=1,
                                      highlightbackground=F['frame'], highlightcolor=F['frame'],
                                      selectbackground=F['selection'], padx=6, pady=4, font='TkDefaultFont',
                                      state='disabled')
        sb2 = ttk.Scrollbar(pr, orient='vertical', command=self.log_field.yview)
        self.log_field.configure(yscrollcommand=sb2.set)
        self.log_field.pack(side='left', fill='both', expand=True)
        sb2.pack(side='right', fill='y')

    def _wrap(self, event=None) -> None:
        """Line wrap of the values: width of the frame minus key column and, in rows with buttons, the button column
        (buttons that are currently shown; winfo_manager() applies immediately, winfo_ismapped() only after drawing)."""
        total = event.width if event is not None else self.info.winfo_width()
        if total < 50:
            return                          # window not drawn yet: the Configure event follows
        buttons = {'output': (self.output_button,), 'mane': (self.gene_button, self.gene_remove_button)}
        for key_str, (_, w) in self.values_list.items():
            used = sum(k.winfo_reqwidth() + 12 for k in buttons.get(key_str, ()) if k.winfo_manager())
            w.grid_configure(columnspan=1 if used else 2)
            w.configure(wraplength=max(200, total - self._key_width - 40 - used))

    # ------------------------------------------------------------ Display
    def val(self, key_str, text, colour='text') -> None:
        key_val, w = self.values_list[key_str]
        w.configure(text=text, style=LABEL_STYLE.get(colour, 'TLabel'))
        if key_str == 'warning':
            for x in (key_val, w):
                x.grid() if text else x.grid_remove()

    def status(self, text, colour='pale') -> None:
        self.status_text.configure(text=text, style=LABEL_STYLE.get(colour, 'Pale.TLabel'))

    def log_sink(self, text) -> None:
        f = self.log_field
        f.configure(state='normal')
        f.insert('end', time.strftime('%H:%M:%S  ') + str(text) + '\n')
        lines = int(f.index('end-1c').split('.')[0])
        if lines > MAX_LOG:
            f.delete('1.0', f'{lines - MAX_LOG}.0')
        f.see('end')
        f.configure(state='disabled')
        try:
            with open(self.log_folder / 'program.log', 'a', encoding='utf-8') as d:
                d.write(time.strftime('%Y-%m-%d %H:%M:%S  ') + str(text) + '\n')
        except OSError:
            pass

    def program_error(self, x) -> None:
        self.status(f'Program error: {type(x).__name__}: {x}', 'err')
        self.log_sink('Program error:\n' + ''.join(traceback.format_exception(x)).rstrip())

    @staticmethod
    def _present(exe) -> bool:
        if isinstance(exe, (list, tuple)):
            return bool(exe)
        return bool(exe) and Path(exe).is_file()

    def _exe_present(self) -> bool:
        return self._present(self.llama_exe) or self._present(self.gpu_exe)

    def _quant(self) -> str:
        return K.model_info(self.model_file)[1] if self.model_file else 'unknown'

    def _name_suffix(self) -> str:
        """0.5.0: always the model file without .gguf in the file name (sample.carbon-x-q8_0.xlsx): shows the model, runs
        with different models do not overwrite each other (until 0.4.1 only with several models, otherwise
        sample.carbon-x.xlsx)."""
        return K.model_stem(self.model_file) if self.model_file else ''

    @property
    def run_mode(self) -> str:
        """Device choice: auto | cpu | gpu. The command line --device (tests) takes precedence over "Advanced settings…"
        (seqverdict.json "device_choice": auto or cpu)."""
        if self.force != 'auto':
            return self.force
        return 'cpu' if self.file_path.get('device_choice') == 'cpu' else 'auto'

    @property
    def device(self):
        """Device of the next (or running) run as key of the measured times: 'CPU', the graphics cards from
        --list-devices (GE.device_name), None = device test still pending. Display: device_display()."""
        if self._run_device:
            return self._run_device
        if self.run_mode == 'cpu' or not self._present(self.gpu_exe) or not self.gpus:
            return 'CPU'
        if self.run_mode == 'gpu':
            return GE.device_name(self.gpus)
        t = self._test_current()
        if t is None:
            return None
        return GE.device_name(self.gpus) if t.get('picked') == 'gpu' else 'CPU'

    def device_display(self):
        """Like device, but for display, log and Device column: for the graphics card only the devices that
        llama.cpp really uses (server log of the device test or of the running run)."""
        if self._run_device:
            return self._run_display or self._run_device
        g = self.device
        return self._gpu_display() if g not in (None, 'CPU') else g

    def _gpu_display(self) -> str:
        """Name of the used graphics card(s) according to the device test, otherwise all from --list-devices."""
        t = self._test_current()
        return GE.display_name(self.gpus, ((t or {}).get('gpu') or {}).get('devices'))

    def _test_current(self):
        """Stored device test for this model, if build, graphics card and model are still the same."""
        if not self.model_file or not self.gpus:
            return None
        t = (self.file_path.get('device_test') or {}).get(self.model_file.name)
        if isinstance(t, dict) and t.get('fingerprint') == GE.fingerprint(self.build, self.gpus, self.model_file):
            return t
        return None

    def _time_key(self, reasoning=None) -> str:
        b = self.reasoning.get() if reasoning is None else reasoning
        return f'{self.device}|{self._quant()}|{"reasoning" if b else "verdict"}'

    def _device_text(self):
        if not self._exe_present():
            return 'llama-server missing (expected in the program folder under llama/cpu/ and llama/vulkan/)', 'err'
        if self.force == 'cpu':
            return 'CPU (forced with --device cpu)', 'warn'
        if self.run_mode == 'cpu':
            return 'CPU only (Advanced settings)', 'text'
        if self.gpus is None:
            return 'Looking for a graphics card …', 'pale'
        name = GE.device_name(self.gpus)
        cards = name + ' (' + ', '.join(f'{number(g.mib / 1024, 1)} GB' + (', integrated' if g.integrated else '')
                                         for g in self.gpus) + ')'
        if not self.gpus:
            if not self._present(self.gpu_exe):
                return 'CPU (llama/vulkan/ missing: no graphics card)', 'text'
            return 'CPU (no graphics card found)' + (f'  ·  Vulkan: {self.gpu_message}' if self.gpu_message
                                                     else ''), 'text'
        if self.force == 'gpu':
            return f'{cards} (forced with --device gpu)', 'warn'
        t = self._test_current()
        if t is None:
            return f'{cards}: device test at the first start (once: graphics card against CPU, about 1–3 min)', \
                'accent'
        display_text = self._gpu_display()
        if t.get('picked') == 'gpu':
            layers = (t.get('gpu') or {}).get('layers')
            return f'{display_text}: faster than the CPU ({GE.test_label(t)}' + \
                (f'; {layers} layers on the graphics card)' if layers else ')'), 'good'
        if t.get('crash'):
            return f'CPU, because {display_text} failed on {t["crash"]} (details in the log)', 'warn'
        return f'CPU: faster than {display_text} ({GE.test_label(t)})', 'text'

    def _show_program_parts(self) -> None:
        text, colour = self._device_text()
        self.val('device', text + (f'  ·  llama.cpp {self.build}' if self.build and self._exe_present() else ''), colour)
        self._wrap()
        if self.model_file and self.model_file.is_file():
            name, quant = K.model_info(self.model_file)
            text = f'{name}  ({quant}, {size_text(self.model_file.stat().st_size)})'
            if len(self.models) > 1:
                text += f'  ·  {len(self.models)} models in the program folder, choose in the field "Model"'
            warning = GE.memory_warning(self.model_file, GE.memory(), self.gpus or [])
            self.val('model_file', text + (f'\n{warning}' if warning else ''), 'warn' if warning else 'text')
        else:
            self.val('model_file', 'missing: no model in the program folder under models\\ yet. Click "Download…": '
                                'download Carbon-X, or use a model file you already have.', 'err')

    def _build_ok(self, text) -> None:
        self.build = text or None
        self._show_program_parts()
        self._after_device_change()

    def _devices_ok(self, res) -> None:
        gpus, message = res
        self.gpus, self.gpu_message = list(gpus), message
        if gpus:
            self.log_sink('Graphics card: ' + '; '.join(f'{g.name} {g.text} ({g.mib} MiB, {g.free_mib} MiB free'
                                                          f'{", integrated" if g.integrated else ""})' for g in gpus))
        elif message:
            self.log_sink(f'No usable graphics card: {message}')
        else:
            self.log_sink('No graphics card found: the CPU computes.')
        self._show_program_parts()
        self._after_device_change()

    def _after_device_change(self) -> None:
        if self.v is not None and self.app_state in ('ready', 'done'):
            self._show_progress()             # the time estimate depends on the device

    def test_reset(self) -> None:
        if self.app_state in ('check', 'running', 'stops') or not self.model_file:
            return
        d = dict(self.file_path.get('device_test') or {})
        d.pop(self.model_file.name, None)
        self.file_path.set_value('device_test', d)
        self.log_sink('Device test reset: the next start that has variants left to compute measures graphics card '
                       'and CPU again.')
        self._show_program_parts()
        self._after_device_change()

    def test_note(self):
        """(text, button "Repeat device test" possible) for the dialog "Advanced settings…"."""
        if not self._present(self.gpu_exe) or self.gpus == []:
            return 'No graphics card found: no device test needed.', False
        if self.gpus is None:
            return 'Looking for a graphics card …', False
        t = self._test_current()
        if t is None:
            return ('The device test runs at the next start that has variants left to compute (about 1–3 min), with '
                    'Device: Automatic.'), False
        date_str = str(t.get('date_str', '')).replace('T', ' ')[:16]
        return (f'Last test ({date_str}, {self.model_file.name}): {GE.test_label(t)}. Repeating it resets the result: the '
                'test runs again at the next start that has variants left to compute (about 1–3 min), with Device: '
                'Automatic.'), True

    def advanced_dialog(self) -> AdvancedDialog:
        return AdvancedDialog(self)

    def advanced(self) -> None:
        if self.app_state in ('check', 'running', 'stops'):
            return
        self.advanced_apply(self.advanced_dialog().wait())

    def advanced_apply(self, res) -> None:
        """Apply the result of the dialog "Advanced settings…" (None = Cancel)."""
        if not res or self.app_state in ('check', 'running', 'stops'):
            return
        if res.get('test_new'):
            self.test_reset()
        again = False                                       # the counting of the pre-check or the Excel file changes
        cv = res.get('clinvar_decides')
        if cv is not None and bool(cv) != self.clinvar_decides():
            self.file_path.set_value('clinvar_decides', bool(cv))
            self.log_sink('ClinVar: clear variants skip the DNA model (Advanced settings).' if cv else
                           'ClinVar: the DNA model also assesses ClinVar-clear variants (Advanced settings).')
            again = True
        pad = res.get('gene_pad')
        if pad is not None and pad != self.gene_pad():
            self.file_path.set_value('gene_pad', pad)
            self.log_sink(f'Gene list: variants up to {pad} bases from an exon are in scope (Advanced settings).')
            if self.gene_list:
                self.excel = None                           # written with the previous number
                again = True
        if again and self.runner is not None and self.vcf:
            self.choose_vcf(self.vcf, assembly=self.runner.e.assembly, anyway=self.runner.e.anyway, new_file=False)
        elif again:
            self._show_clinvar()
            self._show_mane()
        if res.get('device') in ('auto', 'cpu') and res['device'] != self.file_path.get('device_choice', 'auto'):
            self.file_path.set_value('device_choice', res['device'])
            self.log_sink('Device: CPU only (Advanced settings).' if res['device'] == 'cpu' else
                           'Device: automatic (the device test picks graphics card or CPU).')
            self._show_program_parts()
            self._after_device_change()

    def model_chosen(self, name) -> None:
        fresh = next((m for m in self.models if m.name == name), None)
        if fresh is None or fresh == self.model_file:
            return
        if self.app_state in ('check', 'running', 'stops'):
            self.model_choice.set(self.model_file.name if self.model_file else '')
            return
        self.model_file = fresh
        self.file_path.set_value('model_last', fresh.name)
        self.log_sink(f'Model chosen: {fresh.name}')
        self._show_program_parts()
        if self.runner is not None and self.vcf:
            self.excel = None                        # other file name (quantization in the name)
            self.choose_vcf(self.vcf, assembly=self.runner.e.assembly, anyway=self.runner.e.anyway, new_file=False)

    # ------------------------------------------------------------ Download (0.5.2)
    def folder_for(self, kind) -> Path:
        """Target folder for models (models/ in the program directory) or genomes (--genome-folder, otherwise genome/)."""
        if kind == 'model_file':
            return self.program_folder / 'models'
        if kind == 'source':                          # 0.5.6: databases (sources/clinvar/<fileDate>/)
            return self.program_folder / 'sources'
        if kind == 'mane':                            # 0.5.10: as with --mane auto
            return self.program_folder / 'mane'
        return Path(self.genome_folder) if self.genome_folder else self.program_folder / 'genome'

    def hg38_for_clinvar(self):
        """hg38.2bit for the ClinVar index (align indels to the left) or None (then without, the file is already almost
        everywhere left-aligned: the normalization changed 0 entries)."""
        fpath = self.folder_for('assembly') / 'hg38.2bit'
        return str(fpath) if fpath.is_file() else None

    def gene_pad(self) -> int:
        """Bases from an exon that still count as in scope for the gene list (0.5.11, "Advanced settings…")."""
        n = pad_number(self.file_path.get('gene_pad'))
        return K.Settings.gene_pad if n is None else n

    def clinvar_decides(self) -> bool:
        return bool(self.file_path.get('clinvar_decides', True))

    def clinvar_id(self, fpath=None):
        """(path, mtime) of the newest valid index (or of fpath): shows whether a download changed something."""
        try:
            fpath = fpath or C.newest_index(self.folder_for('source'))
            return (str(fpath), Path(fpath).stat().st_mtime_ns) if fpath else None
        except OSError:
            return None

    def clinvar_read(self) -> None:
        """Search for the newest valid ClinVar index (at start and after the download window)."""
        try:
            g = next((v for v in C.versions(self.folder_for('source')) if v['valid']), None)
        except OSError as x:
            self.log_sink(f'ClinVar data cannot be read ({x}): running without ClinVar.')
            g = None
        self.clinvar = Path(g['fpath']) if g else None
        self.clinvar_meta = g['meta'] if g else {}

    def clinvar_changed(self, text) -> None:
        """After download, index build or delete: log, search for the index again, display (VCF checks after_download)."""
        self.log_sink(text)
        self.clinvar_read()
        if self.v is None:
            self._show_clinvar()

    def _show_clinvar(self) -> None:
        """Row "ClinVar": status of the index; after the pre-check, how many alleles are clear."""
        if self.clinvar is None:
            return self.val('clinvar', 'not installed (optional): "Download…" → ClinVar. Without it every variant '
                                        'goes to the DNA model.', 'pale')
        m = self.clinvar_meta
        n = m.get('variants', '')
        state_info = m.get('version', '?') + (f' ({int(n):,} variants)' if n.isdigit() else '')
        v = self.v
        if v is None or not v['clinvar']['version']:
            return self.val('clinvar', f'{state_info}: ' + ('clear variants skip the DNA model' if self.clinvar_decides()
                                                        else 'looked up only, the DNA model assesses every variant '
                                                             '(Advanced settings)'))
        if v['assembly'] == 'hg19':
            return self.val('clinvar', f'{state_info}: not used, this VCF is hg19 (ClinVar data are GRCh38)', 'pale')
        c = v['clinvar']
        st = c['status']
        is_clear = st.get('clear', 0)
        text = f'{v["clinvar"]["version"]}: {is_clear} clear'
        if is_clear:
            text += ' (' + ', '.join(f'{n} {k}' for k, n in sorted(c['classes'].items())) + ')'
            text += (f', DNA model skipped for {c["skipped"]}' if c['skipped'] else
                     ', the DNA model assesses them too (Advanced settings)')
        not_ = sorted(((k.split(': ', 1)[1], n) for k, n in st.items() if k.startswith('not clear: ')),
                       key=lambda t: (-t[1], t[0]))
        if not_:
            text += '; not clear: ' + ', '.join(f'{n} {g}' for g, n in not_)
        for key_val, word in (('not in ClinVar', 'not in ClinVar'),):
            if st.get(key_val):
                text += f'; {st[key_val]} {word}'
        way = sum(n for k, n in st.items() if k.startswith('not looked up'))
        if way:
            text += f'; {way} not looked up (allele not usable or REF mismatch)'
        self.val('clinvar', text)

    # ------------------------------------------------------------ MANE and gene list (0.5.10)
    def mane_read(self) -> None:
        """MANE folder, if both files are complete (at start, before each pre-check, after the download window). Without
        MANE there is no gene list either."""
        folder = self.folder_for('mane')
        self.mane = folder if L.set_state(folder, L.catalog('mane'))[0] == 'present' else None
        if self.mane is None and self.gene_list:
            self.log_sink('Gene list removed: it needs the MANE data.')
            self.gene_list_clear()

    def gene_list_clear(self) -> None:
        """No gene list. Otherwise: path, for an Excel file also panels and sheet (0.5.11), label and number of symbols."""
        self.gene_list, self.gene_panels, self.gene_sheet = '', (), ''
        self.gene_label, self.gene_symbols = '', 0

    def mane_changed(self) -> None:
        """After download, "Use a file…" or "Delete": search again, display (VCF checks after_download)."""
        self.mane_read()
        if self.v is None:
            self._show_mane()
        self._set_state(self.app_state)

    def _show_mane(self) -> None:
        """Row "Genes (MANE)": are the data there, which gene list; after the pre-check how many of its symbols are in
        MANE, after the run how many rows of the Excel file are in scope."""
        if self.gene_list:
            self.gene_remove_button.pack(side='right', padx=(12, 0))
        else:
            self.gene_remove_button.pack_forget()
        self._wrap()
        if self.mane is None:
            return self.val('mane', 'not installed (optional): "Download…" → MANE. It adds genes and HGVS notation to '
                                    'Excel.', 'pale')
        v = self.v
        if v is not None and v['mane']['folder'] and v['assembly'] == 'hg19':
            return self.val('mane', f'{L.MANE_RELEASE}: not used, this VCF is hg19 (MANE data are GRCh38)', 'pale')
        if not self.gene_list:
            return self.val('mane', f'{L.MANE_RELEASE}, no gene list (optional: a text file with one gene symbol per '
                                    'line, or an Excel file with gene panels)')
        checked = v is not None and v['mane']['symbols']
        text = (f'{L.MANE_RELEASE} with gene list {self.gene_label}: {self.gene_symbols} symbols'
                + (self._found_text() if checked else '') + f', exons ±{self.gene_pad()} bp')
        if checked and v['mane']['gene_list']:
            text += '; ' + self._scope_text()
        self.val('mane', text)

    def _found_text(self) -> str:
        """', 19 genes in MANE, 1 not found' as in the sheet "Run" (two entries can mean the same gene)."""
        m = self.v['mane']
        return f', {m["found"]} genes in MANE' + (f', {len(m["not_found"])} not found' if m['not_found'] else '')

    def _scope_text(self) -> str:
        """Counts of the column Gene_List (from K.write_excel), e.g. '12 in scope, 9 outside'."""
        return ', '.join(f'{n} {k}' for k, n in sorted(self.v['mane']['gene_list'].items()))

    def choose_gene_list(self) -> None:
        """"Gene list…": the Excel file used last shows its panels right away (0.5.11), otherwise first the file dialog."""
        if self.mane is None or self.app_state in ('check', 'running', 'stops'):
            return
        book = self.file_path.get('gene_list_book')
        fpath = str(book.get('path') or '') if isinstance(book, dict) else ''
        if fpath and os.path.isfile(fpath):
            return self._choose_panels(fpath, book.get('sheet'))
        if fpath:
            self.log_sink(f'Excel file with the gene panels not found: {fpath}')
        fpath = self.gene_list_file(self)
        if not fpath:
            return
        try:
            workbook = GL.is_workbook(fpath)
        except GL.GeneListError as x:
            return self._gene_list_refused(x)
        if workbook:
            self._choose_panels(fpath)
        else:
            self.set_gene_list(fpath)

    def gene_list_file(self, parent_widget, folder=None) -> str:
        """File dialog for a gene list (text or Excel), '' on Cancel."""
        start = folder or self.file_path.get('gene_list_folder')
        return filedialog.askopenfilename(
            parent=parent_widget, title='Choose a gene list (text file, or Excel file with gene panels)',
            initialdir=str(start) if start and os.path.isdir(start) else None,
            filetypes=[('Gene lists', '*.txt *.csv *.xlsx *.xlsm'), ('All files', '*')]) or ''

    def panel_dialog(self, fpath, sheet='') -> PanelDialog:
        return PanelDialog(self, fpath, sheet)

    def _choose_panels(self, fpath, sheet='') -> None:
        res = self.panel_dialog(fpath, sheet).wait()
        if not res:
            return
        if 'panels' not in res:                 # "Other file…" with a text list; the Excel file stays remembered
            self.set_gene_list(res['path'])
        elif self.set_gene_list(res['path'], res['panels'], res['sheet'], res['gene_list']):
            self.file_path.set_value('gene_list_book', {'path': res['path'], 'sheet': res['sheet']})

    def _gene_list_refused(self, x) -> None:
        self.log_sink(f'Gene list not used: {x}')
        if self.autostart:                      # no window that waits for a click
            return self._autostart_end(False, f'Gene list: {x}')
        self.ask('Gene list not used', f'{capital(x)}\n\nA gene list is a text file with one gene symbol per line, e.g. a '
                 'column copied from Excel into Notepad and saved. Empty lines and comments after # are allowed. An Excel '
                 'file (.xlsx) with one column per panel and the panel name above its genes works too.', (('OK', True),))

    def set_gene_list(self, fpath, panels=(), sheet='', gene_list=None) -> bool:
        """Gene list for the column Gene_List ('' = none), from an Excel file its panels (gene_list = what the panel window
        has already read). An unusable file is refused and the list stays as it was. A chosen VCF is then checked again;
        finished variants stay, only the Excel file is new. True = the list is used."""
        if self.app_state in ('check', 'running', 'stops') or (fpath and self.mane is None):
            return False
        if fpath:
            try:
                gl = gene_list or GL.load(fpath, panels, sheet)
            except GL.GeneListError as x:
                self._gene_list_refused(x)
                return False
            self.file_path.set_value('gene_list_folder', str(Path(fpath).parent))
            self.gene_list, self.gene_panels, self.gene_sheet = str(fpath), tuple(panels), sheet
            self.gene_label, self.gene_symbols = gl.label, gl.count
            # the label starts with the file name; sheet and panels follow after the path
            self.log_sink(f'Gene list chosen: {fpath}{gl.label[len(Path(fpath).name):]} ({gl.count} symbols).')
        else:
            self.gene_list_clear()
            self.log_sink('Gene list removed.')
        if not self.vcf:
            self._show_mane()
            return True
        runner = self.runner
        self.excel = None                       # written with the previous list
        self.choose_vcf(self.vcf, assembly=runner.e.assembly if runner else 'auto', anyway=runner.e.anyway if runner else False,
                         new_file=False)
        return True

    def drive_notes(self) -> list:
        if L.is_fat(self.program_folder):
            return ['This drive uses FAT32: it cannot hold the models (over 4 GB). Copy the whole SeqVerdict folder '
                    'to a drive with NTFS or exFAT, e.g. the local disk, and start it there.']
        if L.removable_drive(self.program_folder):
            return ['SeqVerdict runs from a removable drive (USB stick). That works, but loading the model takes '
                    'longer: for daily use copy the whole SeqVerdict folder to the local disk.']
        return []

    def download_thread_active(self) -> bool:
        return self.download_thread is not None and self.download_thread.is_alive()

    def download_dialog(self) -> DownloadDialog:
        return DownloadDialog(self)

    def download_entry(self) -> None:
        if self.app_state in ('check', 'running', 'stops') or self._download_dlg is not None:
            return
        dlg = self._download_dlg = self.download_dialog()
        try:
            dlg.wait()
        finally:
            self._download_dlg = None
        self.after_download(dlg)

    def after_download(self, dlg) -> None:
        """Dialog closed: if something was embedded, re-check the chosen VCF (model, file name, genome)."""
        if self._closed or not dlg.installed or not self.vcf or self.app_state in ('check', 'running', 'stops'):
            return
        runner = self.runner
        self.excel = None
        self.choose_vcf(self.vcf, assembly=runner.e.assembly if runner else 'auto', anyway=runner.e.anyway if runner else False,
                         new_file=False)

    def installed(self, target_path, entry, how, warning='') -> None:
        """After download or "Use a file…": log, read the models again (the new one is chosen) or MANE, display."""
        target_path = Path(target_path)
        self.log_sink(f'{target_path.name}: {how}.' + (f' {warning}' if warning else ''))
        if target_path.suffix.lower() == '.gguf':
            self.reload_models(target_path)
        elif entry is not None and entry.kind == 'mane':
            self.mane_changed()

    def deleted(self, target_path, text) -> None:
        """After "Delete" (0.5.3): log; if it was a model, read the list again (choose another one if needed)."""
        self.log_sink(text)
        if Path(target_path).suffix.lower() == '.gguf':
            self.reload_models()
        elif L.kind_from_name(Path(target_path).name) == 'mane':
            self.mane_changed()

    def reload_models(self, fresh=None) -> None:
        names = {m.name: m for m in self.models if m.is_file()}
        for m in GE.find_models(self.program_folder):
            names.setdefault(m.name, m)
        self.models = sorted(names.values(), key=lambda m: m.name)
        new_path = names.get(Path(fresh).name) if fresh else None
        if new_path is not None and new_path != self.model_file:
            self.model_file = new_path
            self.file_path.set_value('model_last', new_path.name)
            self.log_sink(f'Model chosen: {new_path.name}')
        elif self.model_file is None or not self.model_file.is_file():
            way = self.model_file is not None                   # chosen model deleted (0.5.3)
            self.model_file = self.models[0] if self.models else None
            if way and self.model_file is not None:
                self.file_path.set_value('model_last', self.model_file.name)
                self.log_sink(f'Model chosen: {self.model_file.name}')
        self.model_field.configure(values=[m.name for m in self.models],
                                   width=max([len(m.name) for m in self.models] + [12]) + 2)
        self.model_choice.set(self.model_file.name if self.model_file else '')
        if len(self.models) > 1 and not self.model_field.winfo_manager():
            self.model_field.pack(side='right', padx=(0, 16), after=self.download_button)
            self.model_label.pack(side='right', padx=(0, 8), after=self.model_field)
        elif len(self.models) < 2 and self.model_field.winfo_manager():
            self.model_field.pack_forget()
            self.model_label.pack_forget()
        self._show_program_parts()
        self._set_state(self.app_state)

    def _first_start_download(self) -> None:
        """First start without a model (package from 0.5.2) or without any genome: "Download…" opens by itself."""
        if self._closed or self.app_state != 'empty':
            return
        model_missing = not (self.model_file and self.model_file.is_file())
        genome_missing = not any((self.folder_for('assembly') / e.file_path).is_file() for e in L.catalog('assembly'))
        if model_missing or genome_missing:
            self.log_sink('No model yet: choose one under "Download…".' if model_missing else
                           'No reference genome found: download one under "Download…".')
            self.download_entry()

    def _empty_precheck(self, text='–') -> None:
        for k in ('assembly', 'variants', 'ref', 'timestamp', 'output', 'progress'):
            self.val(k, text)
        self.val('warning', '')
        self._show_clinvar()
        self._show_mane()
        self.output_button.grid_remove()

    def _show_precheck(self) -> None:
        v = self.v
        self.val('assembly', f'{v["assembly"]}  ({v["genome_reason"]})')
        nb = v['allele'] - v['scorable']
        text = f'{v["lines"]} VCF lines, {v["allele"]} alleles: {v["scorable"]} assessable'
        if nb:
            reasons = '; '.join(f'{g}: {n}' for g, n in sorted(v['not_scorable'].items()))
            text += f', {nb} not assessable ({reasons})'
        self.val('variants', text)
        r = v['ref']
        self.val('ref', f'{r[K.REF_OK]} match, {r[K.REF_DIFFERENT]} mismatch, {r[K.REF_UNCHECKED]} not checkable',
                  'warn' if r[K.REF_DIFFERENT] else 'text')
        self._show_clinvar()
        self._show_mane()
        target_path = self.runner.file_path('.xlsx')
        if self.writable:
            self.val('output', str(target_path))
            self.output_button.grid_remove()
        else:
            self.val('output', f'{target_path}\nThe program cannot write to this folder.', 'err')
            self.output_button.grid(row=[k for k, _ in INFO_LINES].index('output'), column=2, sticky='ne',
                                    padx=(12, 0))
        self._wrap()
        self.val('warning', '\n'.join(v['warnings']), 'warn')
        self._show_progress()

    def _show_progress(self) -> None:
        ps, v = self.ps, self.v
        if ps is None:
            self.val('progress', '–')
        elif not ps['present']:
            self.val('progress', 'none')
        elif not ps['fits']:
            self.val('progress', 'present, but for other settings (reasoning, model, VCF or window changed, '
                                       'e.g. from a version before 0.5.4): Start renames it, nothing is deleted',
                      'warn')
        elif ps['open_'] == 0:
            self.val('progress', f'all {ps["done"]} variants are already assessed: Rewrite Excel only writes '
                                       'the Excel file again', 'good')
        else:
            self.val('progress', f'{ps["done"]} of {v["to_score"]} already assessed: Resume computes only '
                                       f'the remaining {ps["open_"]}', 'accent')
        open_ = ps['open_'] if ps else v['to_score']
        if open_ == 0:
            self.val('timestamp', 'no computing time needed')
        else:
            secs = self.file_path.timestamp('seconds_per_variant', self._time_key()) if self.device else None
            download_entry = (self.file_path.timestamp('load_s', f'{self.device}|{self._quant()}') or 0) if self.device else 0
            if self.device is None:
                self.val('timestamp', f'{open_} variants to assess; the duration appears after the device test')
            elif secs is None:
                self.val('timestamp', f'{open_} variants to assess; the duration appears after the first variant')
            else:
                text = f'{approx(open_ * secs + download_entry)} for {open_} variants  (last time {number(secs, 1)} s per ' \
                       f'variant' + (f', loading the model {number(download_entry, 0)} s' if download_entry else '') + ')'
                self.val('timestamp', text)
        self.start_button.configure(text=self._start_label())

    def _start_label(self) -> str:
        ps = self.ps
        if ps and ps['fits'] and ps['present']:
            if ps['open_'] == 0:
                return 'Rewrite Excel'
            if ps['done']:
                return 'Resume'
        return 'Start'

    def _startable(self) -> bool:
        return (self.runner is not None and self.v is not None and self.writable and self._exe_present()
                and self.model_file is not None and self.model_file.is_file())

    def _set_state(self, z) -> None:
        self.app_state = z
        busy = z in ('check', 'running', 'stops')

        def switched_on(w, yes):
            w.state(['!disabled'] if yes else ['disabled'])
        switched_on(self.choose_button, not busy)
        switched_on(self.reasoning_button, z not in ('running', 'stops'))
        switched_on(self.model_field, not busy)
        switched_on(self.advanced_button, not busy)
        switched_on(self.download_button, not busy)
        switched_on(self.gene_button, not busy and self.mane is not None)
        switched_on(self.gene_remove_button, not busy)
        switched_on(self.start_button, z in ('ready', 'done') and self._startable())
        switched_on(self.cancel_button, z == 'running')
        da = bool(self.excel) and Path(self.excel).is_file() and not busy
        switched_on(self.excel_button, da)
        switched_on(self.folder_button, da)
        self.start_button.configure(text=self._start_label())

    # ------------------------------------------------------------ Works-Thread
    def order(self, fn, ok, err) -> None:
        self._nr += 1
        self._callbacks[self._nr] = (ok, err)
        self.worker.q.put((self._nr, fn))

    def _fetch(self) -> None:
        if self._closed:
            return
        try:
            for _ in range(500):
                try:
                    m = self._post.get_nowait()
                except queue.Empty:
                    break
                self._process(m)
                if self._closed:
                    return
        finally:
            if not self._closed:
                self.after(50, self._fetch)

    def _process(self, m) -> None:
        kind = m[0]
        if kind in ('ok', 'err'):
            ok, err = self._callbacks.pop(m[1], (None, None))
            callback = ok if kind == 'ok' else err
            if callback:
                callback(m[2])
        elif kind == 'progress_cb':
            self._progress(m[1])
        elif kind == 'report':
            self.log_sink(m[1])
        elif kind == 'phase':
            if self.app_state == 'running':
                self.progress_text.configure(text=m[1])
                self.bar.configure(mode='indeterminate')
                self.bar.start(12)
        elif kind == 'loaded':
            secs, name, display_text, layers = m[1], m[2], m[3], m[4]
            self._run_device, self._run_display = name, display_text
            self.file_path.remember_time('load_s', f'{name}|{self._quant()}', secs)
            self.log_sink(f'Model loaded in {number(secs, 1)} s ({display_text}' +
                           (f', {layers} layers on the graphics card' if layers and name != 'CPU' else '') + ').')
            self.bar.stop()
            self.bar.configure(mode='determinate', value=self.ps['done'] if self.ps['fits'] else 0)
            if self.app_state == 'running':
                self.progress_text.configure(text='Model loaded, the first variant is running …')
        elif kind == 'device_test':
            self._device_test_done(m[1])
        elif kind == 'gpu_crash':
            self._gpu_crash(m[1], m[2])

    def _device_test_done(self, t) -> None:
        used = (t.get('gpu') or {}).get('devices')
        self.log_sink(f'Device test: {GE.test_label(t)} → '
                       f'{GE.display_name(self.gpus, used) if t.get("picked") == "gpu" else "CPU"}.')
        for part, title_text in (('gpu', 'graphics card'), ('cpu', 'CPU')):
            if (t.get(part) or {}).get('err'):
                self.log_sink(f'Device test {title_text}: {t[part]["err"]}')
        measured = [part for part in ('gpu', 'cpu') if (t.get(part) or {}).get('seconds') is not None]
        if not measured:
            return                      # nothing measured: do not remember, the next start measures anew
        t = dict(t, fingerprint=GE.fingerprint(self.build, self.gpus, self.model_file))
        d = dict(self.file_path.get('device_test') or {})
        d[self.model_file.name] = t
        self.file_path.set_value('device_test', d)
        for part in measured:           # first time estimate already from the device test
            name = t['gpu_name'] if part == 'gpu' else 'CPU'
            self.file_path.remember_time('seconds_per_variant', f'{name}|{self._quant()}|verdict', t[part]['seconds'])
            self.file_path.remember_time('load_s', f'{name}|{self._quant()}', t[part]['load_s'])
        self._show_program_parts()

    def _gpu_crash(self, name, err) -> None:
        self.log_sink(f'{self._run_display or self._gpu_display() or name} failed: {err}')
        self.log_sink('Continuing with the CPU. Finished variants stay saved; the column Device names the device of '
                       'each variant.')
        self._run_device = self._run_display = 'CPU'
        if self.run_mode == 'auto' and self.model_file:
            d = dict(self.file_path.get('device_test') or {})
            if d.get(self.model_file.name):
                d[self.model_file.name] = dict(d[self.model_file.name], picked='cpu', crash=time.strftime('%Y-%m-%d %H:%M'),
                                           crash_error=str(err)[:400])
                self.file_path.set_value('device_test', d)
        self._show_program_parts()

    def _clock(self) -> None:
        if self._closed:
            return
        if self.app_state in ('running', 'stops') and self._start:
            self.clock_text.configure(text='Runtime ' + clock_text(time.monotonic() - self._start))
        self.after(1000, self._clock)

    # ------------------------------------------------------------ Choose and check VCF
    def arguments(self, vcf, gene_list='', panels=(), sheet='') -> None:
        """Gene list and VCF of the command line. With --autostart an unusable list ends the program (_gene_list_refused)."""
        ok = True
        if gene_list and self.mane is None:
            ok = False
            self._gene_list_refused(GL.GeneListError(f'gene list without MANE data: {gene_list}'))
        elif gene_list:
            ok = self.set_gene_list(gene_list, panels, sheet)
        if vcf and (ok or not self.autostart):
            self.choose_vcf(vcf)

    def vcf_dialog(self) -> None:
        start = self.file_path.get('last_folder')
        fpath = filedialog.askopenfilename(
            parent=self, title='Choose VCF file',
            initialdir=start if start and os.path.isdir(start) else None,
            filetypes=[('VCF files', '*.vcf *.vcf.gz *.vcf.bgz'), ('All files', '*')])
        if fpath:
            self.choose_vcf(fpath)

    def choose_vcf(self, fpath, assembly='auto', anyway=False, new_file=True) -> None:
        if self.app_state in ('check', 'running', 'stops'):
            return
        fpath = str(fpath)
        if new_file:
            self.output_folder = ''
            self.excel = None
            self.table.delete(*self.table.get_children())
            self.progress_text.configure(text='')
            self.clock_text.configure(text='')
            self.bar.configure(mode='determinate', maximum=1, value=0)
            self.file_path.set_value('last_folder', str(Path(fpath).parent))
        self.vcf = fpath
        self.vcf_text.set(fpath)
        self.clinvar_read()                         # 0.5.6: always take the currently newest valid index
        self.mane_read()                            # 0.5.10
        # 0.5.2: genome folder always explicitly (the same one "Download…" loads into), not the default of the core
        # 0.5.4: window explicitly (read at runtime, the smoke test sets it for progress files up to 0.5.3)
        e = K.Settings(vcf=fpath, assembly=assembly, genome_folder=str(self.folder_for('assembly')), anyway=anyway,
                            window=K.WINDOW_DEFAULT, reasoning=self.reasoning.get(), device=self.device or 'CPU',
                            output_folder=self.output_folder, name_suffix=self._name_suffix(),
                            clinvar=str(self.clinvar) if self.clinvar else '',      # 0.5.6
                            clinvar_decides=self.clinvar_decides(),
                            mane=str(self.mane) if self.mane else '', gene_list=self.gene_list,     # 0.5.10
                            panels=self.gene_panels, panel_sheet=self.gene_sheet, gene_pad=self.gene_pad())   # 0.5.11
        runner = K.Run(e, report=lambda t: self._post.put(('report', t)))
        self.runner = self.v = self.ps = None
        self._empty_precheck('…')
        self._set_state('check')
        self.status('Pre-check running: genome version, variants, REF check …')
        self.bar.configure(mode='indeterminate')
        self.bar.start(12)
        self.order(lambda: self._check_job(runner), lambda w: self._checked(runner, w), self._check_error)

    def _check_job(self, runner) -> dict:          # worker thread
        v = runner.precheck_result()
        state_info = vcf_state(runner.e.vcf)
        ps = runner.progress(self.model_file) if self.model_file else None
        return {'v': v, 'ps': ps, 'state_info': state_info, 'writable': folder_writable(runner.base.parent)}

    def _checked(self, runner, w) -> None:
        self.bar.stop()
        self.bar.configure(mode='determinate', maximum=1, value=0)
        self.runner, self.v, self.ps = runner, w['v'], w['ps']
        self.vcf_state, self.writable = w['state_info'], w['writable']
        self._show_precheck()
        self._table_from_progress()
        v = self.v
        self.log_sink(f'Pre-check {Path(self.vcf).name}: {v["assembly"]} ({v["genome_reason"]}), {v["lines"]} lines, '
                       f'{v["allele"]} alleles, {v["scorable"]} assessable.')
        c = v['clinvar']
        if c['version'] and v['assembly'] != 'hg19':
            self.log_sink(f'ClinVar {c["version"]}: {c["status"].get("clear", 0)} alleles clear, DNA model skipped '
                           f'for {c["skipped"]}.')
        m = v['mane']
        if m['symbols']:
            self.log_sink(f'Gene list {m["label"]}: {m["symbols"]} symbols{self._found_text()}, exons '
                           f'±{runner.e.gene_pad} bp.')
        if m['mapped']:
            self.log_sink(f'Gene list mapped: {"; ".join(m["mapped"])}')
        for w_ in v['warnings']:
            self.log_sink('Warning: ' + w_)
        self._set_state('ready')
        if not self.writable:
            self.status('The Excel file cannot be saved next to the VCF: please choose a folder.', 'err')
        elif not self._startable() and self._exe_present() and not (self.model_file and self.model_file.is_file()):
            self.status('No model yet: click "Download…" to download Carbon-X or to use a model file you already '
                        'have.', 'err')
        elif not self._startable():
            self.status('Program parts are missing (see Device and Model): the program was copied incompletely.',
                        'err')
        elif v['to_score'] == 0 and v['clinvar']['skipped']:
            self.status('All assessable variants are decided by ClinVar: Start only writes the Excel file.', 'good')
        elif v['to_score'] == 0:
            self.status('No assessable variant: Start only writes the Excel file.', 'warn')
        elif v['clinvar']['skipped'] and self._start_label() == 'Start':
            self.status(f'Ready. Start assesses {v["to_score"]} variants with the selected model; '
                        f'{v["clinvar"]["skipped"]} are decided by ClinVar.')
        else:
            self.status({'Start': 'Ready. Start assesses every assessable variant with the selected model.',
                         'Resume': 'Ready. Resume assesses the remaining variants.',
                         'Rewrite Excel': 'Ready. All variants are already assessed; Rewrite Excel writes the file with '
                                          'the current ClinVar and MANE data and gene list.'}
                        [self._start_label()])
        if self.autostart:
            if self._startable():
                self.after(300, self.start_run)
            else:
                self._autostart_end(False, 'Pre-check: no start possible (program parts or folder)')

    def _check_error(self, x) -> None:
        self.bar.stop()
        self.bar.configure(mode='determinate', maximum=1, value=0)
        if self.autostart:
            self._set_state('err')
            return self._autostart_end(False, f'Pre-check: {type(x).__name__}: {x}')
        if isinstance(x, (K.GenomeUnclear, K.RefError)):
            self.after_idle(lambda: self._ask_genome(x))     # dialog only after _fetch
            return
        self._empty_precheck()
        self._set_state('err')
        if isinstance(x, K.CoreError):
            tip = ' Click "Download…" to get it.' if str(x).startswith('Genome file missing') else ''
            self.status(f'Pre-check: {x}{tip}', 'err')
            self.log_sink(f'Pre-check: {x}')
        else:
            self.program_error(x)

    def _ask_genome(self, x) -> None:
        if isinstance(x, K.GenomeUnclear):
            picked = self.ask_genome(x)
            if picked:
                self.log_sink(f'Genome version chosen: {picked}')
                self._set_state('err')     # allows the new pre-check
                return self.choose_vcf(self.vcf, assembly=picked, new_file=False)
        else:
            picked = self.ask_ref(x)
            if picked:
                self.log_sink(f'Genome version chosen: {picked[0]}' + (' (despite REF mismatches)' if picked[1] else ''))
                self._set_state('err')
                return self.choose_vcf(self.vcf, assembly=picked[0], anyway=picked[1], new_file=False)
        self._empty_precheck()
        self._set_state('err')
        self.status('No genome version chosen: without it the sequence windows cannot be built.', 'err')

    def genome_dialog(self, x) -> Dialog:
        vs = x.suggestion or {}

        def share(g):
            ok, n = vs.get(g, (0, 0))
            return ok / n if n else -1
        text = str(x).replace(' REF check:', '\n\nREF check:') + '\n\nThe choice applies to this VCF file only.'
        return Dialog(self, 'Choose genome version', text, (('hg38', 'hg38'), ('hg19', 'hg19'), ('Cancel', None)),
                      standard=0 if share('hg38') >= share('hg19') else 1)

    def ref_dialog(self, x) -> Dialog:
        ok, n = (x.suggestion or {}).get(x.other, (0, 0))
        text = (str(x).replace(K.FORCE, '').replace(' REF check:', '\n\nREF check:')
                + '\n\nWith the wrong genome version, the sequence windows do not match the variants.')
        return Dialog(self, 'Wrong genome version?', text,
                      ((f'Use {x.other}', (x.other, False)), (f'{x.assembly} anyway', (x.assembly, True)),
                       ('Cancel', None)), standard=0 if n and ok / n >= 0.8 else 2)

    def ask_genome(self, x):
        return self.genome_dialog(x).wait()

    def ask_ref(self, x):
        return self.ref_dialog(x).wait()

    def ask(self, title_text, text, buttons, standard=0):
        return Dialog(self, title_text, text, buttons, standard).wait()

    def choose_output(self) -> None:
        if not self.runner or self.app_state not in ('ready', 'done', 'err'):
            return
        folder = filedialog.askdirectory(parent=self, title='Choose a folder for the Excel file', mustexist=True)
        if folder:
            self.output_folder = folder
            self.choose_vcf(self.vcf, assembly=self.runner.e.assembly, anyway=self.runner.e.anyway, new_file=False)

    def _reasoning_changed(self) -> None:
        if self.runner and self.v and self.app_state in ('ready', 'done') and self.model_file:
            self.runner.e.reasoning = self.reasoning.get()
            self.ps = self.runner.progress(self.model_file)
            self._show_progress()
            self._table_from_progress()
            self._set_state(self.app_state)

    # ------------------------------------------------------------ Run
    def start_run(self) -> None:
        if self.app_state not in ('ready', 'done') or not self._startable():
            return
        try:
            changed = vcf_state(self.vcf) != self.vcf_state
        except OSError:
            changed = True
        if changed:
            self.log_sink('The VCF file has changed since the pre-check: new pre-check.')
            return self.choose_vcf(self.vcf, assembly=self.runner.e.assembly, anyway=self.runner.e.anyway,
                                    new_file=False)
        runner = self.runner
        runner.e.reasoning = self.reasoning.get()
        runner.cancel_event = threading.Event()
        runner.progress_cb = lambda d: self._post.put(('progress_cb', d))
        runner.new_key = set()           # Run sheet: also the variants of the card before falling back to the CPU
        self.ps = runner.progress(self.model_file)
        open_ = self.ps['open_']
        self.excel = None
        self._close_after_run = False
        self._excel_only = open_ == 0
        if not (self.ps['fits'] and self.ps['done']):
            self.table.delete(*self.table.get_children())
        self._start = time.monotonic()
        self.clock_text.configure(text='Runtime 0:00')
        self.bar.configure(mode='determinate', maximum=max(1, self.v['to_score']),
                              value=self.ps['done'] if self.ps['fits'] else 0)
        self.progress_text.configure(text='Starting …')
        self.status('Running. Cancel is possible at any time: finished variants stay saved.')
        if self.ps['fits'] and self.ps['done']:
            self.log_sink(f'All {self.ps["done"]} variants come from the saved progress: only the Excel file is '
                           'written again.' if open_ == 0 else
                           f'Resume: {self.ps["done"]} variants come from the saved progress, {open_} are open.')
        self._run_device = self._run_display = None
        device = ('no llama-server needed' if open_ == 0 else
                  self.device_display() or 'device after the device test')
        cv = ((f'ClinVar {self.clinvar_meta.get("version", "?")} '
               + ('(clear variants skip the DNA model)' if runner.e.clinvar_decides else '(lookup only)'))
              if runner.e.clinvar else 'without ClinVar')
        mn = ('without MANE' if not runner.e.mane else f'MANE {L.MANE_RELEASE}'
              + (f' with gene list {self.v["mane"]["label"]}' if runner.e.gene_list else ''))
        self.log_sink(f'Start: {Path(self.vcf).name}, reasoning {"on" if runner.e.reasoning else "off"}, '
                       f'{device}, {K.model_info(self.model_file)[0]}, {mn}, {cv}.')
        self._set_state('running')
        self.order(lambda: self._run_job(runner, open_), self._run_ok, self._run_error)

    def _run_job(self, runner, open_) -> dict:      # worker thread
        try:
            runner.build_fallback = self.build or S.build_text(self.llama_exe or self.gpu_exe)
            if open_ == 0:
                runner.client = SavedClient(self.model_file, runner.build_fallback)
                return runner.run_all()
            ways = self._paths_for_run(runner)
            for i, (kind, exe, name) in enumerate(ways):
                try:
                    return self._run_with(runner, kind, exe, name)
                except (S.ServerStartError, K.ServerError) as ex:
                    if runner.cancel_event.is_set() or i == len(ways) - 1:
                        raise
                    self._post.put(('gpu_crash', name, str(ex)[:400]))
        finally:
            self._server = None

    def _paths_for_run(self, runner) -> list:       # worker thread
        """[(art, exe, name)] in this order: the graphics card if it is faster, behind it the CPU as
        fallback. If a matching device test is missing, it runs here (once per machine, model and build)."""
        cpu = ('cpu', self.llama_exe if self._present(self.llama_exe) else self.gpu_exe, 'CPU')
        if self.run_mode == 'cpu' or not self._present(self.gpu_exe) or not self.gpus:
            return [cpu]
        gpu = ('gpu', self.gpu_exe, GE.device_name(self.gpus))
        if self.run_mode == 'gpu':
            return [gpu, cpu]
        t = self._test_current()
        if t is None:
            t = GE.device_test({'cpu': cpu[1], 'gpu': self.gpu_exe}, self.gpus, self.model_file, runner.folder,
                               self.log_folder, runner.cancel_event, phase=lambda x: self._post.put(('phase', x)),
                               set_server=lambda srv: setattr(self, '_server', srv))
            self._post.put(('device_test', t))
        return [gpu, cpu] if t.get('picked') == 'gpu' else [cpu]

    def _run_with(self, runner, kind, exe, name) -> dict:   # worker thread
        """name = key of the measured times (CPU or all cards from --list-devices). After the start, display and Excel
        show only what llama.cpp really uses according to the server log (e.g. Iris Xe listed,
        but unused)."""
        ctx = S.context_for(max(runner.window), K.max_tokens_for(runner.e.reasoning, runner.e.prompt))
        server = S.LlamaServer(exe, self.model_file, ctx=ctx, gpu=kind == 'gpu', log=runner.file_path('.llama-server.log'))
        self._server = server
        before = 'CPU' if kind == 'cpu' else self._gpu_display()
        self._post.put(('phase', 'Loading the model …' if kind == 'cpu' else f'Loading the model ({before}) …'))
        try:
            t0 = time.monotonic()
            server.start(cancel_event=runner.cancel_event)
            used = server.devices() if kind == 'gpu' else []
            display_text = 'CPU' if kind == 'cpu' else GE.display_name(self.gpus, used) if used else before
            self._post.put(('loaded', time.monotonic() - t0, name, display_text, server.layers()))
            runner.e.device = display_text
            runner.client = K.Client(server.url, timeout=1800 if runner.e.reasoning else 900)
            return runner.run_all()
        finally:
            self._server = None
            server.stop()

    def _line(self, variant, verdict, p, seconds) -> str:
        tag = VERDICT_TAG.get(verdict.removesuffix(' (ClinVar)').removeprefix('likely '), ('', ''))[0]   # 0.5.7 (B3)
        return self.table.insert('', 'end', values=(variant, verdict, '' if p is None else number(p, 3),
                                                      '' if seconds is None else number(seconds, 1)),
                                   tags=(tag,) if tag else ())

    def _table_from_progress(self) -> None:
        """Table = matching progress file in VCF order (the first MAX_TABLE), otherwise empty.
        0.5.7 (B3): plus the alleles decided by ClinVar (verdict = class + "(ClinVar)", P and seconds empty);
        a model verdict from an earlier run (switch off) for such an allele is then not listed separately."""
        self.table.delete(*self.table.get_children())
        ps = self.ps
        cv_list = (ps or {}).get('clinvar_list') or []
        if not ps or not ps['fits'] or not (ps['done'] or cv_list):
            return
        try:
            _, res = K.ProgressStore.read_data(ps['file_path'])
        except OSError:
            return
        cv_allele = {sk[:2] for sk, _, _ in cv_list}
        parts = [(sk, short, d.get('verdict', ''), d.get('p'), d.get('seconds'))
                 for (sk, short), d in ((K.key_parts(k), d) for k, d in res.items()) if sk[:2] not in cv_allele]
        parts += [(sk, short, f'{class_name} (ClinVar)', None, None) for sk, short, class_name in cv_list]
        parts.sort(key=lambda t: t[0])
        for _, short, verdict, p, secs in parts[:MAX_TABLE]:
            self._line(short, verdict, p, secs)
        total = len(res) - ps.get('clinvar_earlier', 0) + ps.get('clinvar_n', 0)
        if total > MAX_TABLE:
            self.table.insert('', 'end', values=(f'… and {total - MAX_TABLE} more (all in the Excel file)',
                                                   '', '', ''), tags=('nb',))

    def _progress(self, d) -> None:
        self.bar.stop()
        self.bar.configure(mode='determinate', maximum=max(1, d['total']), value=d['done'])
        iid = self._line(d['variant'], d['verdict'], d['p'], d['seconds'])
        children = self.table.get_children()
        if len(children) > MAX_TABLE:
            self.table.delete(*children[:len(children) - MAX_TABLE])
        self.table.see(iid)
        if self.app_state == 'running':
            remainder = f'{approx(d["rest_s"])} left' if d['done'] < d['total'] else 'Writing the Excel file …'
            self.progress_text.configure(text=f'{d["done"]} of {d["total"]} assessed  ·  {remainder}')

    def _run_ok(self, res) -> None:
        if self._close_after_run:
            return self._destroy()
        self.bar.stop()
        self.bar.configure(mode='determinate', maximum=1, value=1)
        duration = time.monotonic() - self._start
        reasoning = self.runner.e.reasoning
        if res['rescored']:
            self.file_path.remember_time('seconds_per_variant', self._time_key(reasoning),
                                  res['seconds_new'] / res['rescored'])
        self._run_device = self._run_display = None
        cnt = dict(res['verdicts'])
        rule = self.v['allele'] - self.v['scorable']           # not scorable by the rules (ALT ., <DEL> …)
        if rule:
            cnt[K.NOT_SCORABLE] = cnt.get(K.NOT_SCORABLE, 0) + rule
        sequence_steps = list(VERDICT_TAG)
        parts = ', '.join(f'{n} {u}' for u, n in sorted(cnt.items(), key=lambda t: sequence_steps.index(t[0])
                                                          if t[0] in sequence_steps else 99)) or 'no DNA model results'
        # 0.5.7 (B1): count ClinVar-clear alleles with a model verdict from an earlier run (switch was off)
        # neither as "no DNA model" nor as "from the saved progress" (the number thus matches the row at start)
        without = res.get('clinvar_without_model', (res.get('clinvar') or {}).get('skipped', 0))
        earlier = res.get('clinvar_earlier', 0)
        alt = max(0, sum(res['verdicts'].values()) - res['rescored'] - earlier)
        text = f'Done after {clock_text(duration)}: {parts}' + (f'  ·  {alt} from the saved progress' if alt else '')
        if without and earlier:
            text += (f'  ·  {without + earlier} decided by ClinVar ({without} without DNA model, {earlier} with a DNA '
                     'model verdict from an earlier run)')
        elif without:
            text += f'  ·  {without} decided by ClinVar (no DNA model)'
        elif earlier:
            text += f'  ·  {earlier} decided by ClinVar (DNA model verdicts from an earlier run)'
        self.progress_text.configure(text=text)
        self.clock_text.configure(text='Runtime ' + clock_text(duration))
        self.excel = res['excel']
        self.log_sink(f'{text} (reasoning {"on" if reasoning else "off"}).')
        if self.v['mane']['gene_list']:
            self.log_sink(f'Gene list {self.v["mane"]["label"]}: {self._scope_text()}.')
        excel_only = self._excel_only
        if excel_only and alt:
            self.log_sink(f'Excel file rewritten from the saved progress: {self.excel}')
            self.status(f'Excel file rewritten from the saved progress: {self.excel}', 'good')
        else:
            self.log_sink(f'Excel file written: {self.excel}')
            self.status(f'Done. Excel file: {self.excel}', 'good')
        self.ps = self.runner.progress(self.model_file)
        self._show_program_parts()
        self._show_mane()
        self._show_progress()
        self._table_from_progress()
        self._set_state('done')
        if self.autostart:
            self._autostart_end(True, text)
        elif excel_only:
            self.after_idle(self.report_excel_rewrite, self.excel, alt)

    def excel_rewrite_dialog(self, fpath, alt) -> Dialog:
        p = Path(fpath)
        if alt:
            title_text = 'Excel file rewritten'
            text = (f'{title_text}: {p.name}\n\nAll {alt} variants come from the saved progress, nothing was computed '
                    f'again.\nFolder: {p.parent}')
        else:
            title_text = 'Excel file written'
            text = f'{title_text}: {p.name}\n\nNo variant to assess, the file lists all VCF lines.\nFolder: {p.parent}'
        return Dialog(self, title_text, text, (('OK', True),))

    def report_excel_rewrite(self, fpath, alt) -> None:
        """Only without an open variant: the run is then done in < 1 s, the table was already full, otherwise hardly
        anything changes. A normal run does not report like that."""
        if not self._closed and self.app_state == 'done':
            self.excel_rewrite_dialog(fpath, alt).wait()

    def _run_error(self, x) -> None:
        if self._close_after_run:
            return self._destroy()
        self.bar.stop()                      # sets the value to 0, see below
        if self.runner.cancel_event.is_set() or isinstance(x, K.Cancelled):
            text = 'Cancelled. Finished variants are saved; Resume computes only the rest.'
            self.progress_text.configure(text='Cancelled')
            self.status(text, 'warn')
            self.log_sink(text)
        elif isinstance(x, (K.CoreError, S.ServerStartError)):
            self.progress_text.configure(text='Error')
            self.status(f'Error: {x}', 'err')
            self.log_sink(f'Error: {x}')
            log = self.runner.file_path('.llama-server.log')
            if log.exists():
                self.log_sink(f'llama-server log: {log}')
        else:
            self.progress_text.configure(text='Error')
            self.program_error(x)
        try:
            self.ps = self.runner.progress(self.model_file)
        except Exception:
            self.ps = None
        self.bar.configure(mode='determinate', maximum=max(1, self.v['to_score']),
                              value=self.ps['done'] if self.ps and self.ps['fits'] else 0)
        self._run_device = self._run_display = None
        self._show_program_parts()
        self._show_progress()
        self._table_from_progress()
        self._set_state('ready')
        if self.autostart:
            self._autostart_end(False, f'{type(x).__name__}: {x}')

    def _autostart_end(self, ok, text) -> None:
        """--autostart (package test): result to logs/autostart.json, then close the window."""
        try:
            (self.log_folder / 'autostart.json').write_text(json.dumps(
                {'ok': ok, 'text': str(text), 'excel': self.excel, 'device': self.device,
                 'timestamp': time.strftime('%Y-%m-%d %H:%M:%S')}, ensure_ascii=False, indent=1), encoding='utf-8')
        except OSError:
            pass
        self.after(500, self._destroy)

    def cancel(self) -> None:
        if self.app_state != 'running':
            return
        self.runner.cancel_event.set()
        self._set_state('stops')
        self.progress_text.configure(text='Cancelling …')
        server = self._server
        if server is not None:          # end immediately: the running request would otherwise be on its way for up to minutes
            threading.Thread(target=server.stop, kwargs={'wait_s': 0}, name='server-stop', daemon=True).start()

    # ------------------------------------------------------------ Open and close files
    def open_path(self, fpath) -> None:
        if not fpath:
            return
        try:
            if sys.platform == 'win32':
                os.startfile(fpath)
            elif sys.platform == 'darwin':
                subprocess.Popen(['open', fpath])
            else:
                subprocess.Popen(['xdg-open', fpath], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                 stderr=subprocess.DEVNULL)
        except OSError as x:
            self.status(f'Cannot open: {x}', 'err')

    def report_callback_exception(self, record, val, tb) -> None:
        if sys.stderr:
            traceback.print_exception(record, val, tb)
        self.program_error(val)

    def close_window(self) -> None:
        dlg = self._download_dlg
        if dlg is not None and dlg.busy():
            if not self.ask('Close the program?', 'A download or copy is running. A downloaded part is kept: '
                              '"Resume" in "Download…" continues later.',
                              (('Keep running', False), ('Cancel and close', True)), standard=0):
                return
            dlg.cancel_event.set()
        if self.app_state == 'running':
            if not self.ask(*CLOSE, standard=0):
                return
            self.cancel()
        if self.app_state in ('running', 'stops'):
            self._close_after_run = True
            self.after(20000, self._destroy)            # in case the worker thread hangs
            return
        self._destroy()

    def _destroy(self) -> None:
        if self._closed:
            return
        self._closed = True
        server = self._server
        if server is not None:
            server.stop(wait_s=0)
        try:
            for no in self.tk.call('after', 'info'):      # do not let clock and _fetch fire after closing
                # not after_cancel(): it fails on timers of Tk itself (progress bar during the pre-check), and up to
                # 0.5.10 the window then stayed open for good
                self.tk.call('after', 'cancel', no)
        except tk.TclError:
            pass
        try:
            self.destroy()
        except tk.TclError:
            pass


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=f'{K.PROGRAM} {K.VERSION}: interface (research, no diagnostics)')
    p.add_argument('vcf', nargs='?', default='', help='check the VCF file right away (e.g. dropped onto SeqVerdict.exe)')
    p.add_argument('--llama-server', default='', help='CPU build of llama-server (default: llama/cpu/ in the '
                                                     'program folder)')
    p.add_argument('--llama-vulkan', default='', help='Vulkan build (default: llama/vulkan/ in the program folder)')
    p.add_argument('--model-file', default='', help='GGUF file (default: the .gguf files in models/, choice in '
                                                'the interface)')
    p.add_argument('--genome-folder', default='', help='folder with hg19.2bit and hg38.2bit (default: genome/)')
    p.add_argument('--settings', default='', help=f'settings file (default: {SETTINGS_FILE} in the '
                                                      'program folder)')
    p.add_argument('--device', choices=('auto', 'cpu', 'gpu'), default='auto',
                   help='force a device (for tests, takes precedence over "Advanced settings…"; default: the device test '
                        'or the choice there)')
    p.add_argument('--gene-list', default='', metavar='FILE',
                   help='gene list for the column Gene_List (for tests; needs the MANE data): text file, or Excel file '
                        'with --panel')
    p.add_argument('--panel', action='append', default=[], metavar='NAME', help='panel of an Excel gene list (repeatable)')
    p.add_argument('--panel-sheet', default='', metavar='NAME',
                   help='sheet of an Excel gene list (only needed with several sheets)')
    p.add_argument('--autostart', action='store_true',
                   help='start after the pre-check, close at the end; result in logs/autostart.json')
    a = p.parse_args(argv)
    if (a.panel or a.panel_sheet) and not a.gene_list:
        p.error('--panel and --panel-sheet need --gene-list')
    if sys.platform == 'win32':
        try:                                   # sharp font at scaling above 100 %
            import ctypes
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:
            pass
        try:                                   # own group in the taskbar (logo instead of Python/Tk)
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(APP_ID)
        except Exception:
            pass
    folder = K.program_folder()
    ways = GE.find_paths(folder)
    settings = Path(a.settings) if a.settings else folder / SETTINGS_FILE
    app = App(llama_exe=a.llama_server or ways['cpu'], gpu_exe=a.llama_vulkan or ways['gpu'],
              models=[Path(a.model_file)] if a.model_file else GE.find_models(folder), genome_folder=a.genome_folder,
              settings=settings, force=a.device, log_folder=log_folder_for(settings.parent),
              autostart=a.autostart, program_folder=folder, offer_download=True)
    app.after_idle(lambda: app.arguments(a.vcf, a.gene_list, a.panel, a.panel_sheet))
    app.mainloop()


if __name__ == '__main__':
    main()
