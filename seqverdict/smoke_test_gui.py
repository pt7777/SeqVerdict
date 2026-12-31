#!/usr/bin/env python3
"""GUI smoke test for seqverdict_gui.py: in the container under Xvfb, without a model.

Synthetic genomes and VCFs like test_core.py. llama-server is the fake server as a real subprocess
(fake_server.py; load time and pause per answer via FAKE_LOAD_TIME/FAKE_PAUSE). The GUI runs for real (Tk,
worker thread, server start and stop). The test answers questions, presses buttons with invoke().
Screenshots (if Pillow is present): out/smoke_test/smoke-*.png
S3 part (part_s3): graphics card via the fake server (FAKE_DEVICES, without "--device none" = graphics card),
device test on first start, crash of the graphics card in the middle of the run (CPU keeps computing), two models with choice.
0.4.0: texts in English; "Advanced settings…" (CPU only, Repeat device test); device name only for the used card
(the fake server lists an Iris Xe and the test card, uses only the test card, like a real laptop); checkbox size.
0.5.0: name SeqVerdict, logo (iconphoto; photo smoke-0-logo.png = window + the loaded icon images, because Xvfb
without a window manager draws no title bar), columns Verdict/P_pathogenic/Reasoning, file name always with the
model file (sample.carbon-x-q8_0.xlsx), old progress files with quant suffix still fit.
0.5.2 (part_download): package without models and genomes, "Download…" opens by itself, download from the test webserver
(test_download.TestServer) with cancel/"Resume", load genome, "Use a file…", then a run with the loaded files.
0.5.6 (part_clinvar, V1-G): ClinVar in the download window (download from the test webserver, md5 file like NCBI,
index build, "already up to date", "Use a file…" with a patient VCF (rejected, nothing copied) and a ClinVar file,
cancel in the index build → "Build", delete an older version, "Delete"), ClinVar row in the pre-check, switch under
"Advanced settings…", run with skipped alleles (Excel Decided_by = ClinVar). All parts run with their own program
directory (program_folder), so the real ClinVar under sources/ never comes along.
0.5.7 (part_clinvar, B1/B3): ClinVar decisions are in the result list ("<class> (ClinVar)", P and seconds empty);
switch off → Resume → on → "Rewrite Excel": the done line and the "Run" sheet name the verdicts from the earlier
run, nothing "no DNA model".
0.5.10 (part_mane): MANE in the download window (two files from the test webserver in one row, "Resume" with one of
them missing, "Use a file…", "Delete" with the cache), row "Genes (MANE)" with "Gene list…" and "Remove": unusable
file refused, list without a known gene, hg19, Excel columns after "Rewrite Excel" without a new model request.
0.5.11 (part_mane): "Gene list…" with an Excel file: sheet and panels in a window, also unusable ones; the file and the
sheet are remembered, the panels are not; "Other file…", file missing, gene list from the command line. "Advanced
settings…" → gene list: how many bases from an exon still count as in scope.

Start: xvfb-run -a python smoke_test_gui.py
"""
from __future__ import annotations

import dataclasses
import hashlib
import os
import re
import shutil
import sys
import tempfile
import time
import tkinter as tk
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE_DIR = HERE.parent
sys.path.insert(0, str(HERE))
import seqverdict_gui as G       # noqa: E402
import seqverdict_core as K      # noqa: E402
import seqverdict_server as S    # noqa: E402
from test_core import GEN19, GEN38, HEADER38, write_2bit, write_vcf, lines_38   # noqa: E402

try:
    from PIL import ImageGrab
except ImportError:
    ImageGrab = None

OUT = Path(os.environ.get('SMOKE_TEST_PHOTOS', BASE_DIR / 'out' / 'smoke_test'))
# Real data from S1 (if present): test VCF, progress file of the real Q8_0 run, real genomes
REAL_VCF = BASE_DIR / 'out' / 'testdata' / 'test10_hg38.vcf'
REAL_JSONL = BASE_DIR / 'out' / 'real-runs' / 'test10_hg38.carbon-x.jsonl'   # S1: without quant suffix
# 0.4.1: progress file of a Windows GPU run (0.3.1, graphics card, reasoning on); "Rewrite Excel" was clicked there.
GPU_RUN_VCF = BASE_DIR / 'out' / 'testdata' / 'test10_hg19.vcf'
GPU_RUN_JSONL = BASE_DIR / 'out' / 'real-runs' / 'windows-gpu' / 'test10_hg19.carbon-x-q8_0.jsonl'
GPU_RUN_DEVICE = 'Intel(R) Iris(R) Xe Graphics + NVIDIA RTX A500 Laptop GPU (Vulkan)'
FAKE = [sys.executable, str(HERE / 'fake_server.py')]
ORIGINAL = S.LlamaServer
photos = []
starts = []          # every started (fake) llama-server


class CountingServer(ORIGINAL):
    def start(self, *a, **kw):
        starts.append(self)
        return super().start(*a, **kw)


def step(text):
    print(f'-- {text}', flush=True)


def wait_s(app, condition, text, limit=30):
    end_pos = time.time() + limit
    while time.time() < end_pos:
        app.update()
        if condition():
            return
        time.sleep(0.01)
    raise AssertionError(f'Timeout: {text} (state {app.app_state}; status: {app.status_text.cget("text")})')


def photo(window, name):
    if ImageGrab is None:
        return
    for _ in range(3):
        window.update()
        time.sleep(0.1)
    x, y = window.winfo_rootx(), window.winfo_rooty()
    OUT.mkdir(parents=True, exist_ok=True)
    fpath = OUT / f'smoke-{name}.png'
    ImageGrab.grab(bbox=(x, y, x + window.winfo_width(), y + window.winfo_height())).save(fpath)
    photos.append(fpath)


def logo_photo(app):
    """0.5.0: Xvfb has no window manager, so no title bar with icon. The photo shows the window and next to it
    the images the program set via iconphoto (exported from the PhotoImage objects), on a dark and
    light background at original size."""
    if ImageGrab is None:
        return
    from PIL import Image
    photo(app, '0-logo')
    window = Image.open(photos[-1]).convert('RGB')
    tmp = Path(tempfile.mkdtemp(prefix='carbon-logo-'))
    images = []
    for b in app.logo:
        file_path = tmp / f'{b.width()}.png'
        b.write(str(file_path), format='png')
        images.append(Image.open(file_path).convert('RGBA'))
    shutil.rmtree(tmp, ignore_errors=True)
    width_px = 20 + sum(b.width + 20 for b in images)
    image = Image.new('RGB', (window.width + 2 * width_px, max(window.height, 300)), (255, 255, 255))
    image.paste(window, (0, 0))
    for column_no, cause in enumerate(((32, 32, 32), (238, 238, 238))):
        x0 = window.width + column_no * width_px
        image.paste(cause, (x0, 0, x0 + width_px, image.height))
        x = x0 + 20
        for b in images:
            image.paste(b, (x, 20 + (256 - b.height) // 2), b)
            x += b.width + 20
    image.save(photos[-1])


def val(app, key_str):
    return app.values_list[key_str][1].cget('text')


def lines(app):
    return [app.table.item(i, 'values') for i in app.table.get_children()]


def run_sheet(fpath):
    from openpyxl import load_workbook
    wb = load_workbook(fpath, read_only=True)
    r = {z[0]: z[1] for z in wb['Run'].iter_rows(values_only=True)}
    wb.close()
    return r


def excel_rows(fpath):
    from openpyxl import load_workbook
    wb = load_workbook(fpath, read_only=True)
    r = list(wb['Variants'].iter_rows(values_only=True))
    wb.close()
    return [dict(zip(r[0], z)) for z in r[1:]]


def main():
    tmp = Path(tempfile.mkdtemp(prefix='seqverdict-smoke-'))
    app = None
    S.LlamaServer = CountingServer                      # seqverdict_gui calls S.LlamaServer at runtime
    try:
        genome = tmp / 'genome'
        genome.mkdir()
        write_2bit(genome / 'hg38.2bit', GEN38)
        write_2bit(genome / 'hg19.2bit', GEN19)
        (tmp / 'models').mkdir()
        model_file = tmp / 'models' / 'carbon-x-q8_0.gguf'
        model_file.write_bytes(b'fake')
        payload = tmp / 'samples Ä ö'                      # spaces and umlauts in the path
        payload.mkdir()
        sample = write_vcf(payload / 'sample.vcf', HEADER38, lines_38())
        without = write_vcf(payload / 'without_genome.vcf.gz', HEADER38.replace('##reference=GRCh38\n', ''), lines_38(),
                            gz=True)
        wrong = write_vcf(payload / 'wrong.vcf', HEADER38.replace('GRCh38', 'GRCh37'), lines_38())
        second = write_vcf(payload / 'second.vcf', HEADER38, lines_38())
        os.environ['FAKE_LOAD_TIME'] = '1'
        os.environ['FAKE_PAUSE'] = '0.2'

        app = G.App(llama_exe=FAKE, model_file=model_file, genome_folder=genome, settings=tmp / 'seqverdict.json',
                    log_folder=tmp / 'logs', program_folder=tmp)          # 0.5.6: sources/ under tmp (empty)
        tk_error = []
        app.report_callback_exception = lambda record, w, tb: tk_error.append(w)
        opened = []
        app.open_path = opened.append
        plan, questions = [], []

        def answer(kind):
            def f(*a, **kw):
                questions.append((kind, a))
                assert plan, f'unexpected question {kind}: {a}'
                expected, w = plan.pop(0)
                assert expected == kind, (expected, kind, a)
                return w
            return f
        app.ask_genome, app.ask_ref, app.ask = answer('assembly'), answer('ref'), answer('ask')
        reported = []                                    # 0.4.1: info window after a pure rewrite
        app.report_excel_rewrite = lambda fpath, alt: reported.append((fpath, alt))

        step('Program start: llama-server and model detected, no VCF yet')
        wait_s(app, lambda: app.build, 'build from llama-server --version')
        assert 'llama.cpp b1 (abc1234)' in val(app, 'device'), val(app, 'device')
        assert val(app, 'model_file').startswith('carbon-x-q8_0.gguf  (Q8_0'), val(app, 'model_file')
        assert app.start_button.instate(['disabled']) and app.excel_button.instate(['disabled'])
        assert K.VERSION == '0.5.10' and app.advanced_button.cget('text') == 'Advanced settings…'
        assert val(app, 'clinvar').startswith('not installed (optional)'), val(app, 'clinvar')
        step('0.5.0: name SeqVerdict, generic subtitle, logo as window icon')
        assert app.title() == 'SeqVerdict', app.title()
        assert [b.width() for b in app.logo] == [256, 48, 32, 24, 16], app.logo
        assert f'SeqVerdict {K.VERSION}: research tool for DNA variants (germline or somatic), no diagnostics.' in \
            app.log_field.get('1.0', 'end')
        logo_photo(app)
        size = int(str(G.ttk.Style(app).lookup('TCheckbutton', 'indicatorsize')))
        assert size == round(G.CHECKBOX_PX * app.scale) >= 13, (size, app.scale)
        assert int(str(G.ttk.Style(app).lookup('TRadiobutton', 'indicatorsize'))) == size
        photo(app, '1-start')

        step('choose VCF (button, file dialog replaced): pre-check in the worker thread')
        dialog_args = []
        G.filedialog.askopenfilename = lambda **kw: dialog_args.append(kw) or sample
        app.choose_button.invoke()
        assert app.app_state == 'check' and app.choose_button.instate(['disabled'])
        assert dialog_args[0]['initialdir'] is None and app.file_path.get('last_folder') == str(payload)
        wait_s(app, lambda: app.app_state == 'ready', 'pre-check')
        assert val(app, 'assembly') == 'hg38  (##reference/##assembly names hg38)', val(app, 'assembly')
        assert val(app, 'variants').startswith('12 VCF lines, 13 alleles: 10 assessable, 3 not assessable ('), \
            val(app, 'variants')
        assert val(app, 'ref') == '11 match, 1 mismatch, 1 not checkable', val(app, 'ref')
        assert val(app, 'progress') == 'none'
        assert 'the duration appears after the first variant' in val(app, 'timestamp'), val(app, 'timestamp')
        assert val(app, 'output') == str(payload / 'sample.carbon-x-q8_0.xlsx'), val(app, 'output')
        assert 'REF does not match hg38 for 1 of 12 variants' in val(app, 'warning'), val(app, 'warning')
        assert app.start_button.cget('text') == 'Start' and app.start_button.instate(['!disabled'])
        photo(app, '2-precheck')

        step('Start: fake llama-server as subprocess, 10 variants, Excel file next to the VCF')
        app.start_button.invoke()
        assert app.app_state == 'running' and app.cancel_button.instate(['!disabled'])
        assert app.reasoning_button.instate(['disabled']) and app.choose_button.instate(['disabled'])
        wait_s(app, lambda: 'Loading the model' in app.progress_text.cget('text'), 'loading phase visible', 10)
        wait_s(app, lambda: app.app_state == 'done', 'run done', 60)
        excel = payload / 'sample.carbon-x-q8_0.xlsx'
        assert app.excel == str(excel) and excel.is_file(), app.excel
        assert len(starts) == 1 and starts[0].proc.poll() is not None, 'llama-server terminated after the run'
        z = lines(app)
        assert len(z) == 10 and all(r[1] in ('benign', 'pathogenic') for r in z), z
        assert app.bar.cget('value') == 1
        done_text = app.progress_text.cget('text')
        assert done_text.startswith('Done after') and '3 not assessable' in done_text, done_text
        assert (payload / 'sample.carbon-x-q8_0.llama-server.log').is_file()
        assert app.file_path.timestamp('seconds_per_variant', 'CPU|Q8_0|verdict') >= 0.2
        assert app.file_path.timestamp('load_s', 'CPU|Q8_0') >= 0.9
        ex = excel_rows(excel)
        assert len(ex) == 13 and sum(r['Verdict'] == K.NOT_SCORABLE for r in ex) == 3
        assert (ex[0]['Genome'], ex[0]['Window_bp'], ex[0]['Device'], ex[0]['Quantization'],
                ex[0]['llama_cpp_Build']) == ('hg38', K.WINDOW_DEFAULT, 'CPU', 'Q8_0', 'b0-fake'), ex[0]
        r = run_sheet(excel)
        assert (r['Program'], r['Device'], r['llama.cpp build']) == (f'SeqVerdict {K.VERSION}', 'CPU',
                                                                      'b0-fake'), r
        app.update()
        assert not reported, 'normal run: no info window'
        assert val(app, 'progress').startswith('all 10 variants are already assessed'), val(app, 'progress')
        assert app.start_button.cget('text') == 'Rewrite Excel'
        photo(app, '3-done')
        app.excel_button.invoke()
        app.folder_button.invoke()
        assert opened == [str(excel), str(payload)], opened

        step('Once more: everything in the progress file, no llama-server, only the Excel file anew')
        before = excel.stat().st_mtime_ns
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'Excel rewritten', 30)
        assert len(starts) == 1, 'no second server start'
        assert excel.stat().st_mtime_ns != before
        assert '10 from the saved progress' in app.progress_text.cget('text'), app.progress_text.cget('text')
        assert len(lines(app)) == 10, 'table from the progress file'
        wait_s(app, lambda: reported, 'info window Excel rewritten', 5)
        assert reported == [(str(excel), 10)], reported
        assert app.status_text.cget('text') == f'Excel file rewritten from the saved progress: {excel}', \
            app.status_text.cget('text')
        assert app.start_button.cget('text') == 'Rewrite Excel'
        r = run_sheet(excel)
        assert (r['Device'], r['llama.cpp build']) == ('CPU (from the saved progress)',
                                                        'b0-fake (from the saved progress)'), r
        dlg = app.excel_rewrite_dialog(excel, 10)
        assert dlg.title() == 'Excel file rewritten' and dlg.buttons['OK'].cget('style') == 'Accent.TButton'
        text = dlg.content_value.winfo_children()[0].cget('text')
        assert text.startswith('Excel file rewritten: sample.carbon-x-q8_0.xlsx\n') and 'All 10 variants' in text, text
        dlg.display()
        photo(dlg, '3b-dialog-excel-new')
        dlg.buttons['OK'].invoke()
        assert dlg.result is True

        step('Reasoning on: progress file no longer fits, duration unknown; cancel after 3 variants')
        app.reasoning_button.invoke()
        assert app.reasoning.get() is True
        assert 'for other settings' in val(app, 'progress'), val(app, 'progress')
        assert 'the duration appears' in val(app, 'timestamp') and app.start_button.cget('text') == 'Start'
        assert not lines(app), 'Table empty: the progress file does not match the reasoning'
        app.start_button.invoke()
        wait_s(app, lambda: len(lines(app)) >= 3, '3 results', 30)
        app.cancel_button.invoke()
        assert app.app_state == 'stops'
        wait_s(app, lambda: app.app_state == 'ready', 'Abort', 15)
        assert starts[-1].proc.poll() is not None, 'llama-server stopped'
        assert app.status_text.cget('text').startswith('Cancelled'), app.status_text.cget('text')
        assert len(list(payload.glob('sample.carbon-x-q8_0.old-*.jsonl'))) == 1, 'old progress file renamed'
        n = app.ps['done']
        assert app.ps['fits'] and 3 <= n < 10, app.ps
        assert app.start_button.cget('text') == 'Resume'
        assert (app.bar.cget('value'), app.bar.cget('maximum')) == (n, 10), app.bar.cget('value')
        assert len(lines(app)) == n, 'Table = progress file'
        assert val(app, 'progress').startswith(f'{n} of 10 already assessed'), val(app, 'progress')
        photo(app, '4-cancelled')

        step(f'Continue: only the remaining {10 - n} variants')
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'resumed', 60)
        assert len(lines(app)) == 10, lines(app)
        assert f'{n} from the saved progress' in app.progress_text.cget('text'), app.progress_text.cget('text')
        app.update()
        assert len(reported) == 1, 'Continue: no info window'
        assert app.status_text.cget('text').startswith('Done. Excel file:'), app.status_text.cget('text')
        ex = excel_rows(excel)
        assert sum(bool(r['Reasoning']) for r in ex) == 10, [r['Reasoning'] for r in ex]

        step('VCF without genome info (.vcf.gz): one question with REF suggestion, hg38 chosen')
        plan.append(('assembly', 'hg38'))
        app.choose_vcf(without)
        wait_s(app, lambda: app.app_state == 'ready', 'pre-check after the question')
        x_genome = questions[-1][1][0]
        assert not plan and isinstance(x_genome, K.GenomeUnclear), questions[-1]
        assert x_genome.suggestion['hg38'][0] >= 0.9 * x_genome.suggestion['hg38'][1], x_genome.suggestion
        assert val(app, 'assembly') == 'hg38  (chosen)' and not app.table.get_children()

        step('VCF with wrong genome info (GRCh37, data hg38): question, hg38 taken')
        plan.append(('ref', ('hg38', False)))
        app.choose_vcf(wrong)
        wait_s(app, lambda: app.app_state == 'ready', 'pre-check after the REF question')
        x_ref = questions[-1][1][0]
        assert isinstance(x_ref, K.RefError) and (x_ref.assembly, x_ref.other) == ('hg19', 'hg38'), questions[-1]
        assert val(app, 'assembly') == 'hg38  (chosen)'

        step('question rejected: no start possible, clear message')
        plan.append(('ref', None))
        app.choose_vcf(wrong)
        wait_s(app, lambda: app.app_state == 'err', 'Rejection')
        assert app.start_button.instate(['disabled']) and app.choose_button.instate(['!disabled'])
        assert app.status_text.cget('text').startswith('No genome version chosen')

        step('view dialogs (default button = the matching suggestion)')
        for name, dlg, standard in (('5-dialog-genome', app.genome_dialog(x_genome), 'hg38'),
                                    ('6-dialog-ref', app.ref_dialog(x_ref), 'Use hg38'),
                                    ('7-dialog-close', G.Dialog(app, *G.CLOSE), 'Keep running')):
            assert dlg.buttons[standard].cget('style') == 'Accent.TButton', name
            dlg.display()
            photo(dlg, name)
            dlg.destroy()

        step('folder of the VCF not writable: message, no start; another folder chosen, then it works')
        read_only_flag, target_path = tmp / 'read-only', tmp / 'Output'
        read_only_flag.mkdir()
        target_path.mkdir()
        shutil.copy2(sample, read_only_flag / 'sample.vcf')
        read_only_flag.chmod(0o555)
        try:
            app.choose_vcf(read_only_flag / 'sample.vcf')
            wait_s(app, lambda: app.app_state == 'ready', 'pre-check in the read-only folder')
            assert not app.writable and app.start_button.instate(['disabled'])
            assert 'cannot write to this folder' in val(app, 'output') and app.output_button.winfo_ismapped()
            assert app.status_text.cget('text').startswith('The Excel file cannot be saved next to the VCF')
            G.filedialog.askdirectory = lambda **kw: str(target_path)
            app.output_button.invoke()
            wait_s(app, lambda: app.app_state == 'ready', 'pre-check with another folder')
            assert app.writable and val(app, 'output') == str(target_path / 'sample.carbon-x-q8_0.xlsx'), val(app, 'output')
            assert app.start_button.instate(['!disabled']) and not app.output_button.winfo_ismapped()
        finally:
            read_only_flag.chmod(0o755)

        step('llama-server does not start: error with log lines, program stays operable')
        app.llama_exe = [sys.executable, '-c', 'import sys; print("test error while loading"); sys.exit(3)']
        app.choose_vcf(second)
        wait_s(app, lambda: app.app_state == 'ready', 'pre-check second.vcf')
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'ready', 'StartError', 30)
        st = app.status_text.cget('text')
        assert 'llama-server exited (code 3)' in st and 'test error while loading' in st, st
        assert app.start_button.instate(['!disabled'])
        photo(app, '8-start-error')
        app.llama_exe = FAKE

        step('Cancel while the model loads: immediately, llama-server terminated, no progress file')
        os.environ['FAKE_LOAD_TIME'] = '30'
        app.start_button.invoke()
        wait_s(app, lambda: 'Loading the model' in app.progress_text.cget('text') and app._server is not None,
              'LoadPhase', 10)
        t0 = time.time()
        app.cancel_button.invoke()
        wait_s(app, lambda: app.app_state == 'ready', 'cancel during loading', 15)
        assert time.time() - t0 < 8, time.time() - t0
        assert starts[-1].proc.poll() is not None
        assert app.status_text.cget('text').startswith('Cancelled')
        assert not app.ps['present'] and app.start_button.cget('text') == 'Start', app.ps

        if REAL_VCF.is_file() and REAL_JSONL.is_file() and (BASE_DIR / 'genome' / 'hg38.2bit').is_file():
            step('Real data without model: real hg38.2bit, test10_hg38.vcf, progress file of the S1 run (Q8_0)')
            real = tmp / 'real'
            real.mkdir()
            shutil.copy2(REAL_VCF, real)
            shutil.copy2(REAL_JSONL, real / 'test10_hg38.carbon-x-q8_0.jsonl')   # 0.5.0: name with model
            app.genome_folder = str(BASE_DIR / 'genome')
            app.reasoning.set(False)
            # 0.5.4: the S1 progress file has ±500, the standard window is now ±2000 → does not fit (start recalculates)
            app.choose_vcf(real / REAL_VCF.name)
            wait_s(app, lambda: app.app_state == 'ready', 'pre-check real data (window new)', 60)
            assert app.ps['present'] and not app.ps['fits'] and app.start_button.cget('text') == 'Start', app.ps
            assert 'window changed' in val(app, 'progress'), val(app, 'progress')
            from unittest import mock
            window_old = mock.patch.object(K, 'WINDOW_DEFAULT', 500)     # progress files up to 0.5.3
            window_old.start()
            app.choose_vcf(real / REAL_VCF.name)
            wait_s(app, lambda: app.app_state == 'ready', 'pre-check real data', 60)
            assert val(app, 'assembly').startswith('hg38'), val(app, 'assembly')
            assert val(app, 'variants').startswith('10 VCF lines, 11 alleles: 9 assessable, 2 not assessable'), \
                val(app, 'variants')
            assert val(app, 'ref').startswith('11 match, 0 mismatch'), val(app, 'ref')
            assert app.start_button.cget('text') == 'Rewrite Excel' and len(lines(app)) == 9
            n_start = len(starts)
            app.start_button.invoke()
            wait_s(app, lambda: app.app_state == 'done', 'Excel from the real progress file', 30)
            assert len(starts) == n_start, 'no server start'
            ex = excel_rows(real / 'test10_hg38.carbon-x-q8_0.xlsx')
            u = [r['Verdict'] for r in ex]
            assert (len(ex), u.count('pathogenic'), u.count('benign'), u.count(K.NOT_SCORABLE)) == (11, 8, 1, 2), u
            assert {r['llama_cpp_Build'] for r in ex if r['Verdict'] != K.NOT_SCORABLE} == \
                {'b12774-171527522'}
            wait_s(app, lambda: len(reported) == 2, 'notice window real data', 5)
            assert reported[-1] == (str(real / 'test10_hg38.carbon-x-q8_0.xlsx'), 9), reported
            r = run_sheet(real / 'test10_hg38.carbon-x-q8_0.xlsx')
            assert (r['Device'], r['llama.cpp build']) == ('CPU (from the saved progress)',
                                                            'b12774-171527522 (from the saved progress)'), r
            photo(app, '9-real-data')
            if GPU_RUN_VCF.is_file() and GPU_RUN_JSONL.is_file() and (BASE_DIR / 'genome' / 'hg19.2bit').is_file():
                step('0.4.1: Windows GPU progress file (0.3.1, graphics card, reasoning on) → Rewrite Excel: note, '
                        'sheet Run names the graphics card and the build like the lines')
                shutil.copy2(GPU_RUN_VCF, real)
                shutil.copy2(GPU_RUN_JSONL, real)        # name from the Windows run (with quant suffix) fits unchanged from 0.5.0
                app.reasoning.set(True)
                app.choose_vcf(real / GPU_RUN_VCF.name)
                wait_s(app, lambda: app.app_state == 'ready', 'pre-check Windows GPU data', 60)
                assert val(app, 'assembly').startswith('hg19'), val(app, 'assembly')
                assert app.start_button.cget('text') == 'Rewrite Excel' and len(lines(app)) == 9, lines(app)
                app.start_button.invoke()
                wait_s(app, lambda: app.app_state == 'done', 'Excel from the Windows GPU progress file', 30)
                assert len(starts) == n_start, 'no server start'
                target_path = real / 'test10_hg19.carbon-x-q8_0.xlsx'
                wait_s(app, lambda: len(reported) == 3, 'info window Windows GPU data', 5)
                assert reported[-1] == (str(target_path), 9), reported
                ex = excel_rows(target_path)
                u = [r['Verdict'] for r in ex]
                assert (len(ex), u.count('pathogenic'), u.count('benign'), u.count(K.NOT_SCORABLE)) == \
                    (11, 8, 1, 2), u
                scored = [r for r in ex if r['Verdict'] != K.NOT_SCORABLE]
                assert {r['Device'] for r in scored} == {GPU_RUN_DEVICE}, {r['Device'] for r in scored}
                assert all(r['Reasoning'] for r in scored)
                r = run_sheet(target_path)
                assert (r['Device'], r['llama.cpp build'], r['Reasoning']) == (
                    f'{GPU_RUN_DEVICE} (from the saved progress)', 'b12774-171527522 (from the saved progress)',
                    'on'), r
                assert 'Start: test10_hg19.vcf, reasoning on, no llama-server needed' in \
                    app.log_field.get('1.0', 'end'), 'start line when rewriting'
                photo(app, '9b-rewritten')
                app.reasoning.set(False)
            else:
                step('Windows GPU progress file missing: step 9b skipped')
            window_old.stop()
            app.genome_folder = str(genome)
        else:
            step('Real data from S1 missing: step skipped')

        step('Closing during a run: question, cancel, llama-server terminated, window closed')
        os.environ['FAKE_LOAD_TIME'] = '0'
        app.start_button.invoke()
        wait_s(app, lambda: len(lines(app)) >= 1, 'first variant', 30)
        server = starts[-1]
        plan.append(('ask', True))
        app.close_window()
        end_pos = time.time() + 20
        while not app._closed and time.time() < end_pos:
            try:
                app.update()
            except tk.TclError:
                break
            time.sleep(0.01)
        assert app._closed, 'window not closed'
        assert questions[-1][1][0] == G.CLOSE[0]
        assert server.proc.poll() is not None, 'llama-server still running'
        app = None
        assert not plan and not tk_error, (plan, tk_error)
        part_s3(tmp, genome)
        part_download(tmp)
        part_clinvar(tmp, genome)
        part_mane(tmp)
        print(f'GUI smoke test OK. Screenshots: {len(photos)}')
        for p in photos:
            print('  ' + str(p))
    finally:
        S.LlamaServer = ORIGINAL
        for s in starts:
            if s.proc and s.proc.poll() is None:
                s.proc.kill()
        if app is not None:
            try:
                app.destroy()
            except tk.TclError:
                pass
        for k in ('FAKE_LOAD_TIME', 'FAKE_PAUSE', 'FAKE_DEVICES', 'FAKE_GPU_PAUSE', 'FAKE_GPU_ERROR',
                  'FAKE_USED'):
            os.environ.pop(k, None)
        shutil.rmtree(tmp, ignore_errors=True)


def part_download(tmp):
    """0.5.2: package without models and without genomes. "Download…" opens itself on the first start; download from
    test webserver (redirect like Hugging Face) with cancel and "Resume"; load genome hg38; "Use a file…" with
    a browser file ("… (1).gguf", linked); then a run with the loaded files."""
    from unittest import mock
    import seqverdict_download as L
    from test_download import TestServer
    prog = tmp / 'dl-prog'
    prog.mkdir()
    raw_b = tmp / 'dl-raw'
    raw_b.mkdir()
    write_2bit(raw_b / 'hg38.2bit', GEN38)
    write_2bit(raw_b / 'hg19.2bit', GEN19)
    rnd = __import__('random').Random(5)
    files_list = {'carbon-x-q8_0.gguf': b'GGUF' + bytes(rnd.getrandbits(8) for _ in range(4_000_000)),
               'carbon-x-q4_k_m.gguf': b'GGUF' + bytes(rnd.getrandbits(8) for _ in range(1_500_000)),
               'carbon-x-q5_k_m.gguf': b'GGUF' + bytes(rnd.getrandbits(8) for _ in range(1_000_000)),
               'hg38.2bit': (raw_b / 'hg38.2bit').read_bytes(), 'hg19.2bit': (raw_b / 'hg19.2bit').read_bytes(),
               **{e.file_path: b'\x1f\x8b' + bytes(1000) for e in L.catalog('mane')}}          # see part_mane
    srv = TestServer({f'/cdn/{n}': d for n, d in files_list.items()})
    srv.redirect = {f'/resolve/{n}': f'/cdn/{n}' for n in files_list}
    catalog = tuple(L.Entry(e.key_str, e.kind, e.file_path, len(files_list[e.file_path]), e.algo,
                              hashlib.new(e.algo, files_list[e.file_path]).hexdigest(), f'{srv.url}/resolve/{e.file_path}',
                              e.title_text, e.note, e.recommended) for e in L.CATALOG)
    p = mock.patch.object(L, 'CATALOG', catalog)
    p.start()
    app = G.App(llama_exe=FAKE, models=[], program_folder=prog, settings=prog / 'seqverdict.json',
                log_folder=prog / 'logs', offer_download=True)
    tk_error = []
    app.report_callback_exception = lambda record, w, tb: tk_error.append(w)
    questions = []
    answers = []
    app.ask = lambda title_text, text, buttons, standard=0: (questions.append(title_text), answers.pop(0))[1]
    try:
        step('0.5.2: first start without model and genomes → "Download…" opens by itself')
        opened = []
        app.download_entry = lambda: opened.append(1)
        wait_s(app, lambda: opened, '"Download…" on first start', 5)
        del app.download_entry
        assert val(app, 'model_file').startswith('missing: no model in the program folder'), val(app, 'model_file')
        assert '"Download…"' in val(app, 'model_file')
        log = (prog / 'logs' / 'program.log').read_text(encoding='utf-8')
        assert 'No model yet: choose one under "Download…".' in log, log
        assert app.download_button.instate(['!disabled'])
        photo(app, 'download-0-no-model')
        dlg = app._download_dlg = app.download_dialog()
        dlg.display()
        app.update()
        state_info = {k: z[1].cget('text') for k, z in dlg.lines.items()}
        assert state_info == {'q5_k_m': 'not installed', 'q8_0': 'not installed', 'q4_k_m': 'not installed',
                         'hg38': 'not installed', 'hg19': 'not installed', 'mane': 'not installed'}, state_info
        assert [e.key_str for e in L.catalog('model_file') if e.recommended] == ['q5_k_m']      # 0.5.4
        assert dlg.stop_button.instate(['disabled']) and dlg.file_button.instate(['!disabled'])
        photo(dlg, 'download-1-list')

        step('0.5.2: download Q8_0 (redirect), closing asks (keep downloading), then cancel → Resume')
        srv.pause = 0.03
        dlg.lines['q8_0'][2].invoke()
        wait_s(app, lambda: 'MB/s' in dlg.text.cget('text'), 'progress with speed', 20)
        assert dlg.lines['q4_k_m'][2].instate(['disabled']) and dlg.stop_button.instate(['!disabled'])
        photo(dlg, 'download-2-progress')
        answers.append(False)
        dlg.buttons['Close'].invoke()
        assert questions[-1] == 'Cancel the download?' and dlg.winfo_exists() and dlg.busy()
        dlg.stop_button.invoke()
        wait_s(app, lambda: not dlg.busy() and 'cancelled' in dlg.text.cget('text'), 'Abort', 20)
        z = dlg.lines['q8_0']
        assert z[1].cget('text').endswith('% downloaded') and z[2].cget('text') == 'Resume', z[1].cget('text')
        assert (prog / 'models' / 'carbon-x-q8_0.gguf.part').is_file()
        photo(dlg, 'download-3-cancelled')
        srv.pause = 0
        z[2].invoke()
        wait_s(app, lambda: 'downloaded and checked' in dlg.text.cget('text'), 'download done', 30)
        assert srv.requests[-1][1] and srv.requests[-1][1].startswith('bytes='), srv.requests[-1]
        assert (prog / 'models' / 'carbon-x-q8_0.gguf').read_bytes() == files_list['carbon-x-q8_0.gguf']
        assert app.model_file == prog / 'models' / 'carbon-x-q8_0.gguf' and z[1].cget('text') == 'installed'
        assert val(app, 'model_file').startswith('carbon-x-q8_0.gguf  (Q8_0'), val(app, 'model_file')

        step('0.5.2: load genome hg38; "Use a file…" with carbon-x-q4_k_m (1).gguf from the browser (linked)')
        dlg.lines['hg38'][2].invoke()
        wait_s(app, lambda: dlg.lines['hg38'][1].cget('text') == 'installed', 'genome loaded', 20)
        assert 'MD5' in dlg.text.cget('text'), dlg.text.cget('text')
        dl = tmp / 'Downloads'
        dl.mkdir()
        (dl / 'carbon-x-q4_k_m (1).gguf').write_bytes(files_list['carbon-x-q4_k_m.gguf'])
        dlg.choose_file(str(dl / 'carbon-x-q4_k_m (1).gguf'))
        wait_s(app, lambda: 'linked' in dlg.text.cget('text'), '"Use a file…"', 20)
        assert os.path.samefile(dl / 'carbon-x-q4_k_m (1).gguf', prog / 'models' / 'carbon-x-q4_k_m.gguf')
        assert [m.name for m in app.models] == ['carbon-x-q4_k_m.gguf', 'carbon-x-q8_0.gguf']
        assert app.model_file.name == 'carbon-x-q4_k_m.gguf' and app.model_field.winfo_manager()
        assert '2 models in the program folder' in val(app, 'model_file')
        photo(dlg, 'download-4-done')
        dlg.buttons['Close'].invoke()
        app._download_dlg = None
        assert not dlg.winfo_exists()
        log = (prog / 'logs' / 'program.log').read_text(encoding='utf-8')
        for line in ('Download started: carbon-x-q8_0.gguf from http://127.0.0.1:',
                      'Carbon-X Q8_0: download cancelled. The downloaded part is kept',
                      'carbon-x-q8_0.gguf: downloaded from http://127.0.0.1:', 'hg38.2bit: downloaded from',
                      'carbon-x-q4_k_m.gguf: taken from', 'Model chosen: carbon-x-q4_k_m.gguf'):
            assert line in log, (line, log[-1500:])

        step('0.5.2: VCF on hg19 without hg19.2bit → note about "Download…"; hg38-VCF runs with the loaded '
                'Files')
        payload = tmp / 'download-data'
        payload.mkdir()
        alt19 = write_vcf(payload / 'alt19.vcf', HEADER38.replace('GRCh38', 'GRCh37'), lines_38())
        app.choose_vcf(alt19)
        wait_s(app, lambda: app.app_state == 'err', 'pre-check without hg19')
        assert 'Genome file missing' in app.status_text.cget('text') and \
            'Click "Download…" to get it.' in app.status_text.cget('text'), app.status_text.cget('text')
        sample = write_vcf(payload / 'sample.vcf', HEADER38, lines_38())
        app.choose_vcf(sample)
        wait_s(app, lambda: app.app_state == 'ready', 'pre-check hg38')
        assert val(app, 'output').endswith('sample.carbon-x-q4_k_m.xlsx'), val(app, 'output')
        os.environ['FAKE_LOAD_TIME'] = '0'
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'run with loaded model', 60)
        models = {r['Model'] for r in excel_rows(payload / 'sample.carbon-x-q4_k_m.xlsx')
                   if r['Verdict'] != K.NOT_SCORABLE}
        assert models == {'carbon-x-q4_k_m.gguf'}, models
        photo(app, 'download-5-run')

        step('0.5.3: "Delete": linked Q4_K_M (own copy stays), closing during a download '
                '(log), delete download remainder, delete last model')
        dlg = app._download_dlg = app.download_dialog()
        dlg.display()
        app.update()
        delete_button = {k: z[3] for k, z in dlg.lines.items()}
        assert [k for k, b in delete_button.items() if b.instate(['!disabled'])] == ['q8_0', 'q4_k_m', 'hg38'], \
            {k: b.instate(['disabled']) for k, b in delete_button.items()}
        answers.append(False)
        delete_button['q4_k_m'].invoke()
        assert questions[-1] == 'Delete Carbon-X Q4_K_M?' and (prog / 'models' / 'carbon-x-q4_k_m.gguf').is_file()
        answers.append(True)
        delete_button['q4_k_m'].invoke()
        assert not (prog / 'models' / 'carbon-x-q4_k_m.gguf').exists()
        assert (dl / 'carbon-x-q4_k_m (1).gguf').read_bytes() == files_list['carbon-x-q4_k_m.gguf']
        assert 'link deleted' in dlg.text.cget('text') and 'freed' not in dlg.text.cget('text'), dlg.text.cget('text')
        assert dlg.lines['q4_k_m'][1].cget('text') == 'not installed' and delete_button['q4_k_m'].instate(['disabled'])
        assert app.model_file.name == 'carbon-x-q8_0.gguf' and not app.model_field.winfo_manager()
        assert app.file_path.get('model_last') == 'carbon-x-q8_0.gguf'
        srv.pause = 0.2                                              # 1,5 MB ≈ 5 s: time to close
        dlg.lines['q4_k_m'][2].invoke()
        part = prog / 'models' / 'carbon-x-q4_k_m.gguf.part'
        wait_s(app, lambda: part.is_file() and part.stat().st_size > 0, 'Download Q4_K_M running', 20)
        assert delete_button['q8_0'].instate(['disabled'])                 # delete nothing as long as something is running
        answers.append(True)
        dlg.buttons['Close'].invoke()
        assert not dlg.winfo_exists()
        app._download_dlg = None
        wait_s(app, lambda: not app.download_thread_active(), 'Download Q4_K_M keeps going', 20)
        srv.pause = 0
        dlg = app._download_dlg = app.download_dialog()
        dlg.display()
        app.update()
        assert dlg.lines['q4_k_m'][1].cget('text').endswith('% downloaded'), dlg.lines['q4_k_m'][1].cget('text')
        answers.append(True)
        dlg.lines['q4_k_m'][3].invoke()
        assert questions[-1] == 'Delete the downloaded part of Carbon-X Q4_K_M?', questions[-1]
        assert dlg.lines['q4_k_m'][1].cget('text') == 'not installed' and 'freed' in dlg.text.cget('text')
        assert not part.exists()
        photo(dlg, 'download-6-deleted')
        answers.append(True)
        dlg.lines['q8_0'][3].invoke()
        assert not list((prog / 'models').glob('*.gguf*')) and app.model_file is None, app.model_file
        assert val(app, 'model_file').startswith('missing: no model in the program folder'), val(app, 'model_file')
        dlg.buttons['Close'].invoke()
        app._download_dlg = None
        app.after_download(dlg)
        wait_s(app, lambda: app.app_state not in ('check',), 'pre-check without model', 20)
        assert app.start_button.instate(['disabled']), app.app_state
        photo(app, 'download-7-no-model')
        log = (prog / 'logs' / 'program.log').read_text(encoding='utf-8')
        for line in ('carbon-x-q4_k_m.gguf: link deleted from ', 'Model chosen: carbon-x-q8_0.gguf',
                      ': download cancelled (window closed). The downloaded part is kept',
                      'carbon-x-q4_k_m.gguf: downloaded part deleted from ', 'carbon-x-q8_0.gguf: file deleted from '):
            assert line in log, (line, log[-1500:])

        step('0.5.2: hints USB stick and FAT32')
        with mock.patch.object(L, 'removable_drive', return_value=True):
            assert 'removable drive' in app.drive_notes()[0]
        with mock.patch.object(L, 'is_fat', return_value=True):
            assert 'FAT32' in app.drive_notes()[0]
        assert app.drive_notes() == []
        assert not answers and not tk_error, (answers, tk_error)
    finally:
        p.stop()
        srv.stop()
        app._destroy()          # 0.5.6: also delete after-tasks (otherwise bgerror in the next part)


def part_clinvar(tmp, genome):
    """0.5.6 (V1-G): ClinVar in the download window, ClinVar line in the pre-check, switch, run with skipped
    alleles. Test VCF and mini-ClinVar from test_clinvar_stage.build_fixtures (11 alleles, 4 unambiguous)."""
    import functools
    import gzip
    import http.server
    import threading
    from unittest import mock
    import clinvar_stage as C
    from test_clinvar_stage import build_fixtures, write_gz
    payload = tmp / 'clinvar-data'
    payload.mkdir()
    vcf, clinvar_vcf, _, _ = build_fixtures(payload, genome)
    raw_b = Path(clinvar_vcf).read_bytes()                      # fileDate 2026-12-01
    www = tmp / 'clinvar-www'
    www.mkdir()
    (www / 'clinvar_20261201.vcf.gz').write_bytes(raw_b)
    # md5 file like at NCBI: internal path before the file name (N5)
    (www / 'clinvar.vcf.gz.md5').write_text(f'{hashlib.md5(raw_b).hexdigest()}  /netmnt/vast01/clinvar/vcf_GRCh38/'
                                            'clinvar_20261201.vcf.gz\n', encoding='utf-8')

    class H(http.server.SimpleHTTPRequestHandler):
        def __init__(h, *a, **kw):
            super().__init__(*a, directory=str(www), **kw)

        def log_message(h, *a):
            pass
    srv = http.server.ThreadingHTTPServer(('127.0.0.1', 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    p = mock.patch.object(C, 'newest_file', functools.partial(C.newest_file,
                                                                basis_url=f'http://127.0.0.1:{srv.server_address[1]}'))
    p.start()
    prog = tmp / 'clinvar-prog'
    (prog / 'models').mkdir(parents=True)
    model_file = prog / 'models' / 'carbon-x-q8_0.gguf'
    model_file.write_bytes(b'fake')
    sources = prog / 'sources' / 'clinvar'
    app = G.App(llama_exe=FAKE, model_file=model_file, genome_folder=genome, program_folder=prog,
                settings=prog / 'seqverdict.json', log_folder=prog / 'logs')
    tk_error = []
    app.report_callback_exception = lambda record, w, tb: tk_error.append(w)
    questions, answers = [], []
    app.ask = lambda title_text, text, buttons, standard=0: (questions.append((title_text, text)), answers.pop(0))[1]
    app.report_excel_rewrite = lambda fpath, alt: None

    def check_done(text):
        wait_s(app, lambda: app.app_state not in ('check',), text, 20)
        assert app.app_state == 'ready', (app.app_state, app.status_text.cget('text'))

    def log():
        return (prog / 'logs' / 'program.log').read_text(encoding='utf-8')
    try:
        step('0.5.6: without ClinVar: line "not installed (optional)", all alleles to the model')
        assert val(app, 'clinvar').startswith('not installed (optional)'), val(app, 'clinvar')
        app.choose_vcf(vcf)
        check_done('pre-check without ClinVar')
        assert app.runner.e.clinvar == '' and app.v['to_score'] == 9, app.v['to_score']
        assert val(app, 'clinvar').startswith('not installed (optional)'), val(app, 'clinvar')

        step('0.5.6: download window: ClinVar "not installed", download from the test webserver + index build')
        dlg = app._download_dlg = app.download_dialog()
        dlg.display()
        app.update()
        state_info, button, delete_button = dlg.clinvar_line
        assert (state_info.cget('text'), str(button.cget('text')), dlg.clinvar_size.cget('text')) == \
            ('not installed', 'Download', 'about 200 MB'), state_info.cget('text')
        assert delete_button.instate(['disabled']) and button.instate(['!disabled'])
        assert any('ClinVar and MANE from NCBI' in str(w.cget('text')) for w in dlg.content_value.winfo_children()
                   if isinstance(w, G.ttk.Label))
        button.invoke()
        wait_s(app, lambda: not dlg.busy() and state_info.cget('text').startswith('installed'), 'ClinVar loaded',
              30)
        text = dlg.text.cget('text')
        assert text == ('ClinVar 2026-12-01: downloaded (md5 checked), search index built (6 variants, indels '
                        'left-aligned with hg38).'), text
        assert state_info.cget('text') == 'installed (2026-12-01)' and str(button.cget('text')) == 'Update'
        assert delete_button.instate(['!disabled']) and not questions, questions
        assert (sources / '2026-12-01' / 'clinvar.sqlite').is_file()
        assert (sources / '2026-12-01' / 'clinvar_20261201.vcf.gz').read_bytes() == raw_b     # gz stays
        assert app.clinvar == sources / '2026-12-01' / 'clinvar.sqlite'
        done_line = re.search(r'ClinVar download finished \(\d+\.\d MB in \d+ s\)', log())   # 0.5.7 (B4)
        assert done_line and log().index(done_line.group(0)) < log().index('search index built'), log()[-1500:]
        photo(dlg, 'clinvar-1-installed')

        step('0.5.6: "Update" without a new week: nothing loaded, nothing asked')
        mtime = (sources / '2026-12-01' / 'clinvar.sqlite').stat().st_mtime_ns
        button.invoke()
        wait_s(app, lambda: not dlg.busy() and 'already installed' in dlg.text.cget('text'), 'Update', 20)
        assert dlg.text.cget('text') == 'ClinVar 2026-12-01 is the newest version and already installed.'
        assert (sources / '2026-12-01' / 'clinvar.sqlite').stat().st_mtime_ns == mtime and not questions

        step('0.5.6: window closed → pre-check again: 4 unambiguous, 4 skipped, 5 to the model (without: 9; the long '
                'allele fits the default window of the GUI')
        dlg.buttons['Close'].invoke()
        app._download_dlg = None
        app.after_download(dlg)
        check_done('pre-check with ClinVar')
        c = app.v['clinvar']
        assert (c['version'], c['skipped'], app.v['to_score']) == ('2026-12-01', 4, 5), (c, app.v)
        assert app.runner.e.clinvar == str(app.clinvar) and app.runner.e.clinvar_decides is True
        line = val(app, 'clinvar')
        assert line.startswith('2026-12-01: 4 clear (1 benign, 1 likely benign, 1 likely pathogenic, 1 pathogenic), '
                                'DNA model skipped for 4;'
                                ' not clear: '), line
        for part in ('1 VUS', '1 fewer than 2 stars', '2 not in ClinVar', 'not looked up'):
            assert part in line, (part, line)
        assert app.status_text.cget('text') == ('Ready. Start assesses 5 variants with the selected model; 4 are '
                                                'decided by ClinVar.'), app.status_text.cget('text')
        assert 'ClinVar 2026-12-01: 4 alleles clear, DNA model skipped for 4.' in log()
        photo(app, 'clinvar-2-precheck')

        step('0.5.6: run: unambiguous alleles without model request, Excel Decided_by ClinVar')
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'run with ClinVar', 60)
        assert '4 decided by ClinVar (no DNA model)' in app.progress_text.cget('text'), \
            app.progress_text.cget('text')
        assert 'ClinVar 2026-12-01 (clear variants skip the DNA model).' in log(), log()[-800:]
        z = excel_rows(app.excel)
        via = sorted((r['POS'], r['Class']) for r in z if r['Decided_by'] == 'ClinVar')
        assert sorted(k for _, k in via) == ['benign', 'likely benign', 'likely pathogenic', 'pathogenic'], via
        assert all(r['Verdict'] in (None, '') for r in z if r['Decided_by'] == 'ClinVar'), z
        assert run_sheet(app.excel)['DNA model skipped (ClinVar clear)'] == 4
        tab = lines(app)                                    # 0.5.7 (B3): ClinVar decisions in the list
        cv_lines = sorted(z[1] for z in tab if z[1].endswith(' (ClinVar)'))
        assert cv_lines == ['benign (ClinVar)', 'likely benign (ClinVar)', 'likely pathogenic (ClinVar)',
                             'pathogenic (ClinVar)'], tab
        assert len(tab) == 9 and all(z[2:] == ('', '') for z in tab if z[1].endswith(' (ClinVar)')), tab
        photo(app, 'clinvar-2b-result-list')

        step('0.5.6: Advanced settings… → switch off: pre-check again, unambiguous alleles go to the model')
        dlg = app.advanced_dialog()
        assert dlg.clinvar_choice.get() is True and 'ClinVar' in [w.cget('text') for w in dlg.content_value.winfo_children()
                                                                 if isinstance(w, G.ttk.Label)]
        dlg.clinvar_button.invoke()
        dlg.buttons['OK'].invoke()
        app.advanced_apply(dlg.result)
        check_done('pre-check, switch off')
        assert app.file_path.get('clinvar_decides') is False and app.runner.e.clinvar_decides is False
        assert (app.v['clinvar']['skipped'], app.v['to_score']) == (0, 9), app.v['clinvar']
        assert 'the DNA model assesses them too (Advanced settings)' in val(app, 'clinvar'), val(app, 'clinvar')
        assert (app.ps['done'], app.ps['open_']) == (5, 4) and app.start_button.cget('text') == 'Resume', app.ps
        assert 'ClinVar: the DNA model also assesses ClinVar-clear variants' in log()
        step('0.5.7 (B1): Resume with switch off: the model computes the 4 unambiguous alleles')
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'Resume, switch off', 60)
        assert '5 from the saved progress' in app.progress_text.cget('text') and \
            'decided by ClinVar' not in app.progress_text.cget('text'), app.progress_text.cget('text')
        assert run_sheet(app.excel)['DNA model for ClinVar-clear variants'] == 'run as well'
        dlg = app.advanced_dialog()
        assert dlg.clinvar_choice.get() is False
        dlg.clinvar_button.invoke()
        dlg.buttons['OK'].invoke()
        app.advanced_apply(dlg.result)
        check_done('pre-check, switch on again')
        assert app.file_path.get('clinvar_decides') is True and app.ps['open_'] == 0
        assert app.start_button.cget('text') == 'Rewrite Excel', app.start_button.cget('text')
        step('0.5.7 (B1): switch on again → Rewrite Excel: the 4 have model verdicts, nothing "no DNA model"')
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'Rewrite Excel, switch on', 60)
        text = app.progress_text.cget('text')
        assert '5 from the saved progress' in text and \
            '4 decided by ClinVar (DNA model verdicts from an earlier run)' in text and 'no DNA model' not in text, text
        assert 'All 5 variants come from the saved progress' in log(), log()[-800:]
        rb = run_sheet(app.excel)
        assert rb['DNA model skipped (ClinVar clear)'] == 0, rb
        assert rb['DNA model for ClinVar-clear variants'] == 'skipped in this run; 4 verdicts from an earlier run', rb
        z = excel_rows(app.excel)
        assert all(r['Verdict'] in ('benign', 'pathogenic') for r in z if r['Decided_by'] == 'ClinVar'), z
        tab = lines(app)
        assert len(tab) == 9 and sum(1 for t in tab if t[1].endswith(' (ClinVar)')) == 4, tab
        photo(app, 'clinvar-2c-switch-off-on')

        step('0.5.6: "Use a file…": patient VCF is rejected (nothing copied)')
        dlg = app._download_dlg = app.download_dialog()
        dlg.display()
        state_info, button, delete_button = dlg.clinvar_line
        patient = write_vcf(tmp / 'patient.vcf.gz', HEADER38, lines_38(), gz=True)
        dlg.choose_file(str(patient))
        wait_s(app, lambda: not dlg.busy() and 'not a ClinVar VCF' in dlg.text.cget('text'), 'rejected', 20)
        assert dlg.text.cget('style') == 'Error.TLabel' and sorted(p.name for p in sources.iterdir()) == \
            ['2026-12-01'], dlg.text.cget('text')

        step('0.5.6: disk full while applying: clear message instead of "Program error"')
        full = OSError(28, 'No space left on device')
        with mock.patch.object(C, 'adopt_file', side_effect=full):
            dlg.choose_file(clinvar_vcf)
            wait_s(app, lambda: not dlg.busy() and 'No space left' in dlg.text.cget('text'), 'disk full', 20)
        assert dlg.text.cget('text').startswith('ClinVar: No space left on device (OSError). Check that '), \
            dlg.text.cget('text')
        assert dlg.text.cget('text').endswith(' is writable and has about 500 MB free.'), dlg.text.cget('text')
        assert dlg.text.cget('style') == 'Error.TLabel' and not tk_error

        step('0.5.6: "Use a file…" with a newer week, cancel during index build → "Build" → delete older version')
        fresh = Path(write_gz(tmp / 'clinvar_20261208 (1).vcf.gz',
                               gzip.decompress(raw_b).decode('utf-8').replace('fileDate=2026-12-01',
                                                                            'fileDate=2026-12-08')))
        original = C.build_index

        def cancelling(*a, progress_cb=None, cancel_event=None, **kw):    # cancel only during the build (copy is finished)
            progress_cb('building', 0, 1)
            cancel_event.set()
            return original(*a, progress_cb=progress_cb, cancel_event=cancel_event, **kw)
        with mock.patch.object(C, 'build_index', cancelling):
            dlg.choose_file(str(fresh))
            wait_s(app, lambda: not dlg.busy() and 'cancelled' in dlg.text.cget('text'), 'cancel during the build', 20)
        assert dlg.text.cget('text') == ('ClinVar: index build cancelled. The downloaded file is kept: "Build" builds '
                                         'the index later.'), dlg.text.cget('text')
        assert sorted(p.name for p in (sources / '2026-12-08').iterdir()) == ['clinvar_20261208.vcf.gz']
        assert (state_info.cget('text'), str(button.cget('text'))) == ('installed (2026-12-01)', 'Build'), state_info.cget('text')
        photo(dlg, 'clinvar-3-build')
        answers.append(True)
        button.invoke()
        wait_s(app, lambda: not dlg.busy() and 'deleted' in dlg.text.cget('text'), 'build + delete old', 20)
        assert questions[-1][0] == 'Delete older ClinVar data?' and '2026-12-01' in questions[-1][1], questions[-1]
        assert sorted(p.name for p in sources.iterdir()) == ['2026-12-08']
        assert state_info.cget('text') == 'installed (2026-12-08)' and app.clinvar == sources / '2026-12-08' / 'clinvar.sqlite'

        step('0.5.6: "Use a file…" with an older week: installed, but the newer one stays in use')
        n_questions = len(questions)
        dlg.choose_file(clinvar_vcf)
        wait_s(app, lambda: not dlg.busy() and 'keeps using' in dlg.text.cget('text'), 'older week', 20)
        assert dlg.text.cget('text').endswith('SeqVerdict keeps using the newer version 2026-12-08.')
        assert len(questions) == n_questions and app.clinvar == sources / '2026-12-08' / 'clinvar.sqlite'

        step('0.5.6: "Delete" removes all ClinVar versions; then pre-check without ClinVar')
        answers.append(True)
        delete_button.invoke()
        assert questions[-1][0] == 'Delete the ClinVar data?' and '2026-12-08, 2026-12-01' in questions[-1][1], questions[-1]
        assert not any(sources.iterdir()) and state_info.cget('text') == 'not installed' and app.clinvar is None
        assert dlg.text.cget('text').startswith('ClinVar data deleted: 2026-12-08, 2026-12-01 (')
        dlg.buttons['Close'].invoke()
        app._download_dlg = None
        app.after_download(dlg)
        check_done('pre-check after Delete')
        assert app.runner.e.clinvar == '' and val(app, 'clinvar').startswith('not installed (optional)')
        assert (app.v['clinvar']['skipped'], app.v['to_score']) == (0, 9)
        for line in ('ClinVar download started from https://ftp.ncbi.nlm.nih.gov/', 'ClinVar file chosen: ',
                      'ClinVar 2026-12-01: downloaded (md5 checked), search index built',
                      'older ClinVar data deleted: 2026-12-01', 'ClinVar data deleted: 2026-12-08, 2026-12-01'):
            assert line in log(), (line, log()[-1500:])
        assert not answers and not tk_error, (answers, tk_error)
    finally:
        p.stop()
        srv.shutdown()
        srv.server_close()
        app._destroy()


def part_mane(tmp):
    """0.5.10: MANE and gene list. Mini genome and mini MANE from test_mane.ManeFixture (7 genes TESTP … TESTE on chr1),
    served by the test webserver under the real file names."""
    from unittest import mock
    import mane_stage as M
    import seqverdict_download as L
    from test_core import b, other
    from test_download import TestServer
    from test_mane import ManeFixture
    base = tmp / 'mane-data'
    fx = ManeFixture(base)
    genome = base / 'genome'
    genome.mkdir()
    write_2bit(genome / 'hg38.2bit', {'chr1': ''.join(fx.seq)})
    write_2bit(genome / 'hg19.2bit', GEN19)
    files_list = {n: (fx.mane_dir / n).read_bytes() for n in (M.GFF_NAME, M.SUMMARY_NAME)}
    srv = TestServer({f'/{n}': d for n, d in files_list.items()})
    catalog = tuple(dataclasses.replace(e, bytes=len(files_list[e.file_path]), url=f'{srv.url}/{e.file_path}',
                                        checksum=hashlib.sha256(files_list[e.file_path]).hexdigest())
                    if e.kind == 'mane' else e for e in L.CATALOG)
    p = mock.patch.object(L, 'CATALOG', catalog)
    p.start()

    def vcf_lines(seq, positions):
        return [f'chr1\t{pos}\t.\t{b(seq, pos)}\t{other(b(seq, pos))}\t50\tPASS\tDP=10\tGT\t0/1' for pos in positions]
    vcf = write_vcf(base / 'genes.vcf', HEADER38, vcf_lines(fx.seq, (700, 2500, 9400)))    # TESTP, TESTM, no exon
    vcf19 = write_vcf(base / 'genes19.vcf', HEADER38.replace('GRCh38', 'GRCh37'), vcf_lines(GEN19['chr1'], (700, 1000)))
    panel = base / 'panel \xc4.txt'
    panel.write_text('# panel\nTESTP\ntestm\nNOTAGENE\n', encoding='utf-16')           # "Unicode Text" of Excel
    prog = tmp / 'mane-prog'
    (prog / 'models').mkdir(parents=True)
    model_file = prog / 'models' / 'carbon-x-q8_0.gguf'
    model_file.write_bytes(b'fake')
    mane = prog / 'mane'
    app = G.App(llama_exe=FAKE, model_file=model_file, genome_folder=genome, program_folder=prog,
                settings=prog / 'seqverdict.json', log_folder=prog / 'logs')
    tk_error = []
    app.report_callback_exception = lambda record, w, tb: tk_error.append(w)
    questions, answers = [], []
    app.ask = lambda title_text, text, buttons, standard=0: (questions.append((title_text, text)), answers.pop(0))[1]
    app.report_excel_rewrite = lambda fpath, alt: None
    os.environ['FAKE_LOAD_TIME'] = '0'

    def wait_check(text, state='ready'):
        wait_s(app, lambda: app.app_state != 'check', text, 20)
        assert app.app_state == state, (text, app.app_state, app.status_text.cget('text'))

    def run(text):
        """Start or "Rewrite Excel"; returns the rows of the sheet "Variants" and the sheet "Run"."""
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', text, 60)
        return excel_rows(app.excel), run_sheet(app.excel)

    def log():
        return (prog / 'logs' / 'program.log').read_text(encoding='utf-8')

    def open_dialog():
        dlg = app._download_dlg = app.download_dialog()
        dlg.display()
        app.update()
        return dlg, *dlg.lines['mane'][1:]

    def close(dlg):
        dlg.buttons['Close'].invoke()
        app._download_dlg = None
        app.after_download(dlg)

    def choose(fpath):
        with mock.patch.object(G.filedialog, 'askopenfilename', lambda **kw: str(fpath)):
            app.gene_button.invoke()

    def panel_window(steps, file_dialog=None):
        """0.5.11: "Gene list…" with an Excel file: steps(dlg) run while the panel window is open (it waits for
        its end like in real use). file_dialog = answers of the file dialog in order; without one left, it must not open."""
        answers_file, seen, failed = list(file_dialog or []), [], []
        original = app.panel_dialog

        def panel_dialog(*a):
            dlg = original(*a)
            seen.append(dlg)

            def run_steps():
                try:
                    steps(dlg)
                except BaseException as x:           # otherwise the window would wait forever
                    failed.append(x)
                if not dlg._closed:
                    dlg.done(None)
            app.after(20, run_steps)
            return dlg
        app.panel_dialog = panel_dialog
        try:
            with mock.patch.object(G.filedialog, 'askopenfilename', lambda **kw: str(answers_file.pop(0))):
                app.gene_button.invoke()
        finally:
            del app.panel_dialog
        if failed:
            raise failed[0]
        assert len(seen) == 1 and not answers_file, (len(seen), answers_file)
        return seen[0]

    def pick(dlg, *rows):
        """Select rows; returns the text below the table and whether "Use panels" is possible."""
        dlg.table.selection_set(*[str(r) for r in rows])
        dlg.update()
        return dlg.info.cget('text'), dlg.buttons['Use panels'].instate(['!disabled'])

    def sheet_read(dlg):
        wait_s(app, lambda: dlg.sheet is not None, 'sheet read', 20)
        return [tuple(str(x) for x in dlg.table.item(k, 'values')) for k in dlg.table.get_children()]
    try:
        step('0.5.10: without MANE: row "not installed (optional)", no gene list possible, columns empty')
        assert val(app, 'mane').startswith('not installed (optional): "Download…" → MANE. '), val(app, 'mane')
        assert app.gene_button.instate(['disabled']) and not app.gene_remove_button.winfo_manager()
        app.choose_vcf(vcf)
        wait_check('pre-check without MANE')
        assert (app.runner.e.mane, app.runner.e.gene_list) == ('', '')
        z, r = run('run without MANE')
        assert {x['MANE_Status'] for x in z} == {'not looked up: no MANE data'} and len(z) == 3, z
        assert (r['MANE'], r['Gene list']) == ('not used (no MANE data)', 'not used'), r
        assert ', without MANE, without ClinVar.' in log(), log()[-600:]

        step('0.5.10: download window: both MANE files with one click, each checked')
        n_start = len(starts)
        dlg, state_info, button, delete_button = open_dialog()
        assert (state_info.cget('text'), str(button.cget('text'))) == ('not installed', 'Download')
        assert button.instate(['!disabled']) and delete_button.instate(['disabled'])
        button.invoke()
        wait_s(app, lambda: not dlg.busy() and state_info.cget('text') == 'installed', 'MANE loaded', 20)
        assert dlg.text.cget('text') == 'MANE 1.5 (NCBI), GRCh38: downloaded and checked (SHA-256).', dlg.text.cget('text')
        assert {n: (mane / n).read_bytes() for n in files_list} == files_list and app.mane == mane
        assert button.instate(['disabled']) and delete_button.instate(['!disabled'])
        for name in files_list:
            assert f'Download started: {name} from {srv.url}/{name}' in log() and f'{name}: downloaded from' in log()
        photo(dlg, 'mane-1-installed')

        step('0.5.10: one file missing: "Resume" fetches only that one')
        (mane / M.SUMMARY_NAME).unlink()
        dlg.show_state()
        assert state_info.cget('text').endswith('% downloaded') and str(button.cget('text')) == 'Resume'
        srv.requests.clear()
        button.invoke()
        wait_s(app, lambda: not dlg.busy() and state_info.cget('text') == 'installed', 'second file loaded', 20)
        assert [x for x, _ in srv.requests] == [f'/{M.SUMMARY_NAME}'], srv.requests

        step('0.5.10: window closed → pre-check again; "Rewrite Excel" fills the MANE columns without the model')
        close(dlg)
        wait_check('pre-check with MANE')
        assert app.runner.e.mane == str(mane) and app.v['mane']['folder'] == 'mane', app.v['mane']
        assert val(app, 'mane') == ('1.5, no gene list (optional: a text file with one gene symbol per line, or an Excel '
                                    'file with gene panels)'), val(app, 'mane')
        assert app.start_button.cget('text') == 'Rewrite Excel' and app.excel_button.instate(['disabled'])
        z, r = run('Excel with MANE')
        assert len(starts) == n_start, 'no llama-server needed'
        assert [(x['MANE_Status'], x['Gene_List']) for x in z] == [('annotated', None)] * 3, z
        assert (z[0]['MANE_Gene'], z[1]['MANE_Gene']) == ('TESTP', 'TESTM') and z[0]['MANE_HGVS_c'], z
        assert r['MANE'].startswith('mane, MANE v1.5 GRCh38, sha256 ') and r['Gene list'] == 'not used', r

        step('0.5.10: gene list (UTF-16 as from Excel): pre-check, column Gene_List, counts in row and log')
        choose(panel)
        wait_check('pre-check with gene list')
        assert val(app, 'mane') == (f'1.5 with gene list {panel.name}: 3 symbols, 2 genes in MANE, 1 not found, '
                                    'exons ±50 bp'), val(app, 'mane')
        assert 'Gene list, not in MANE: NOTAGENE' in val(app, 'warning'), val(app, 'warning')
        assert app.gene_remove_button.winfo_manager() and app.excel_button.instate(['disabled'])
        assert 'the current ClinVar and MANE data and gene list' in app.status_text.cget('text')
        z, r = run('Excel with gene list')
        assert [x['Gene_List'] for x in z] == ['in scope', 'in scope', 'outside'], z
        assert r['Gene list'].startswith(f'{panel.name}, sha256 '), r
        assert r['Gene list'].endswith(', 3 symbols, 2 genes in MANE, 1 not found'), r
        assert (r['Gene list: in scope'], r['Gene list: outside'], r['Gene list not found']) == (2, 1, 'NOTAGENE'), r
        assert len(starts) == n_start, 'no llama-server needed'
        assert val(app, 'mane').endswith('1 not found, exons ±50 bp; 2 in scope, 1 outside'), val(app, 'mane')
        for line in (f'Gene list chosen: {panel} (3 symbols).',
                     f'Gene list {panel.name}: 3 symbols, 2 genes in MANE, 1 not found, exons ±50 bp.',
                     'Gene list mapped: testm -> TESTM (case)',
                     f', MANE 1.5 with gene list {panel.name}, without ClinVar.',
                     f'Gene list {panel.name}: 2 in scope, 1 outside.'):
            assert line in log(), (line, log()[-1500:])
        photo(app, 'mane-2-gene-list')

        step('0.5.10: unusable files are refused, the list stays: old Excel format, only comments, far too large')
        for name, payload, cause in (('panel.xls', b'\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1' * 9, 'save it as .xlsx'),
                                     ('empty.txt', b'# no gene\n', 'contains no gene symbol'),
                                     ('large.txt', b'TESTP\n' * 200_000, 'is too large')):
            (base / name).write_bytes(payload)
            answers.append(True)
            choose(base / name)
            assert questions[-1][0] == 'Gene list not used' and cause in questions[-1][1], questions[-1]
            assert 'A gene list is a text file with one gene symbol per line' in questions[-1][1] and \
                'An Excel file (.xlsx) with one column per panel' in questions[-1][1], questions[-1]
            assert app.gene_list == str(panel) and app.app_state == 'done', (app.gene_list, app.app_state)
        choose('')                                       # file dialog cancelled
        assert app.gene_list == str(panel) and app.app_state == 'done'

        step('0.5.10: list without a known gene: pre-check says so, no start; "Remove" → works again')
        foreign = base / 'foreign.txt'
        foreign.write_text('NOTAGENE\nNOTAGENE2\n', encoding='utf-8')
        choose(foreign)
        wait_check('pre-check with unknown genes', 'err')
        assert app.status_text.cget('text') == ('Pre-check: no symbol of the gene list was found in MANE: NOTAGENE; '
                                                'NOTAGENE2'), app.status_text.cget('text')
        assert app.start_button.instate(['disabled']) and app.gene_remove_button.instate(['!disabled'])
        app.gene_remove_button.invoke()
        wait_check('pre-check without gene list')
        assert app.gene_list == '' and not app.gene_remove_button.winfo_manager() and app.runner.e.gene_list == ''
        assert app.start_button.instate(['!disabled'])

        step('0.5.10: hg19: MANE not used, said in the row and as a warning; the list stays chosen')
        choose(panel)
        wait_check('pre-check with gene list again')
        app.choose_vcf(vcf19)
        wait_check('pre-check hg19')
        assert val(app, 'mane') == '1.5: not used, this VCF is hg19 (MANE data are GRCh38)', val(app, 'mane')
        assert 'the gene list region was not checked' in val(app, 'warning'), val(app, 'warning')
        app.choose_vcf(vcf)
        wait_check('pre-check hg38')
        assert app.runner.e.gene_list == str(panel) and app.gene_remove_button.winfo_manager()
        assert G.SettingsFile(prog / 'seqverdict.json').get('gene_list_folder') == str(base)
        assert 'panel' not in (prog / 'seqverdict.json').read_text(encoding='utf-8'), 'the list itself is not remembered'

        step('0.5.11: Excel file with two sheets: choose the sheet, then panels; unusable ones are named')
        from openpyxl import Workbook
        lab = base / 'Lab list \xc4.xlsx'
        wb = Workbook()
        wb.active.title = 'Overview'
        for row in (('Gene', 'Lab A'), ('TESTP', 'x')):
            wb.active.append(row)
        ws = wb.create_sheet('Panels')
        for row in (('Gene panels, version 3',), ('Lab A', 'Lab B', None, 'Twice', 'Twice', 'Empty'),
                    ('TESTP', 'TESTM', 'TESTX', 'TESTY', 'TESTZ'), ('testm', 'TESTS'), (None, 'NOTAGENE')):
            ws.append(row)
        wb.save(lab)
        unnamed = 'Gene list, sheet "Panels": columns without a panel name are not used: C'

        def first_time(dlg):
            wait_s(app, lambda: dlg.book is not None, 'Excel file read', 20)
            assert dlg.info.cget('text') == 'Choose the sheet with the gene panels.', dlg.info.cget('text')
            assert (dlg.sheet_field.get(), dlg.sheet_field.cget('values')) == ('', ('Overview', 'Panels'))
            assert dlg.file_label.cget('text') == str(lab) and not dlg.table.get_children()
            dlg.sheet_field.current(1)
            dlg.sheet_field.event_generate('<<ComboboxSelected>>')
            assert sheet_read(dlg) == [('Lab A', '2'), ('Lab B', '3'), ('Twice', '1'), ('Twice', '1'), ('Empty', '0')]
            assert dlg.info.cget('text') == dlg.HINT and dlg.buttons['Use panels'].instate(['disabled'])
            assert pick(dlg, 0) == (f'Panel "Lab A" chosen: 2 symbols.\n{unnamed}', True)
            assert dlg.info.cget('style') == 'Warn.TLabel'
            assert pick(dlg, 2) == ('Panel "Twice" is there twice in sheet "Panels" (columns D, E)', False)
            assert pick(dlg, 4) == (f'Gene list contains no gene symbol: {lab.name}, sheet "Panels", panel "Empty"', False)
            dlg.done(True)                               # Return key or double click: nothing happens
            assert not dlg._closed and pick(dlg) == (dlg.HINT, False)
            assert pick(dlg, 0, 1) == ('2 panels chosen: 5 symbols (a gene in several panels counts once).\n' + unnamed, True)
            photo(dlg, 'mane-3-panels')
            dlg.buttons['Use panels'].invoke()
        dlg = panel_window(first_time, [lab])
        assert dlg.result['panels'] == ('Lab A', 'Lab B') and dlg.result['gene_list'].count == 5, dlg.result
        wait_check('pre-check with panels')
        label = f'{lab.name}, sheet "Panels", panels "Lab A", "Lab B"'
        e = app.runner.e
        assert (e.gene_list, e.panels, e.panel_sheet) == (str(lab), ('Lab A', 'Lab B'), 'Panels'), e
        assert val(app, 'mane') == (f'1.5 with gene list {label}: 5 symbols, 3 genes in MANE, 1 not found, '
                                    'exons ±50 bp'), val(app, 'mane')
        assert unnamed in val(app, 'warning') and 'not in MANE: NOTAGENE' in val(app, 'warning'), val(app, 'warning')
        z, r = run('Excel with panels')
        assert [x['Gene_List'] for x in z] == ['in scope', 'in scope', 'outside'], z
        assert r['Gene list'].startswith(f'{lab.name}, sha256 ') and ', sheet "Panels", panels "Lab A", "Lab B", 5 ' in \
            r['Gene list'], r
        assert (r['Gene list mapped'], r['Gene list not found']) == ('testm -> TESTM (case)', 'NOTAGENE'), r
        assert len(starts) == n_start, 'no llama-server needed'
        for line in (f'Gene list chosen: {lab}, sheet "Panels", panels "Lab A", "Lab B" (5 symbols).',
                     f'Gene list {label}: 5 symbols, 3 genes in MANE, 1 not found, exons ±50 bp.',
                     f', MANE 1.5 with gene list {label}, without ClinVar.',
                     f'Gene list {label}: 2 in scope, 1 outside.'):
            assert line in log(), (line, log()[-2000:])
        photo(app, 'mane-4-panels-chosen')

        step('0.5.11: next time: file and sheet are there right away, no panel; Cancel changes nothing')
        assert app.file_path.get('gene_list_book') == {'path': str(lab), 'sheet': 'Panels'}
        assert 'Lab A' not in (prog / 'seqverdict.json').read_text(encoding='utf-8'), 'panels are not remembered'

        def second_time(dlg):
            assert len(sheet_read(dlg)) == 5 and dlg.sheet_field.get() == 'Panels' and not dlg.table.selection()
            (base / 'cut.xlsx').write_bytes(lab.read_bytes()[:900])
            dlg.other_button.invoke()                    # an old Excel file: the message names it, the lab list stays
            assert 'save it as .xlsx' in dlg.info.cget('text') and dlg.sheet is not None, dlg.info.cget('text')
            dlg.other_button.invoke()                    # a damaged one
            wait_s(app, lambda: 'cannot be read' in dlg.info.cget('text'), 'damaged file', 20)
            assert dlg.info.cget('style') == 'Error.TLabel' and not dlg.table.get_children()
            dlg.other_button.invoke()                    # the lab list again: another file, so no sheet is preselected
            wait_s(app, lambda: dlg.book is not None, 'Excel file read again', 20)
            assert dlg.sheet_field.get() == ''
            dlg.buttons['Cancel'].invoke()
        dlg = panel_window(second_time, [base / 'panel.xls', base / 'cut.xlsx', lab])
        assert dlg.result is None and app.app_state == 'done' and app.gene_panels == ('Lab A', 'Lab B')

        step('0.5.11: one panel with Return; "Other file…" with a text list; the Excel file stays remembered')

        def one_panel(dlg):
            sheet_read(dlg)
            pick(dlg, 1)
            dlg.focus_force()
            dlg.event_generate('<Return>')
        panel_window(one_panel)
        wait_check('pre-check with one panel')
        assert app.gene_label == f'{lab.name}, sheet "Panels", panel "Lab B"' and app.v['mane']['found'] == 2
        panel_window(lambda dlg: dlg.other_button.invoke(), [panel])
        wait_check('pre-check with the text list')
        assert (app.gene_list, app.gene_panels, app.gene_sheet, app.gene_label) == (str(panel), (), '', panel.name)
        assert app.runner.e.panels == () and app.file_path.get('gene_list_book')['path'] == str(lab)
        dlg = app.panel_dialog(lab, 'Panels')            # closed before the file is read: the result is ignored
        dlg.done(None)
        nr = app._nr
        app.order(lambda: None, lambda x: None, None)
        wait_s(app, lambda: nr + 1 not in app._callbacks, 'worker finished', 20)
        lab.rename(base / 'moved.xlsx')
        choose('')                                       # file dialog again, cancelled
        assert f'Excel file with the gene panels not found: {lab}' in log() and app.gene_list == str(panel)
        (base / 'moved.xlsx').rename(lab)

        step('0.5.11: gene list from the command line; an unusable one ends --autostart without a question')
        app.arguments('', str(lab), ['Lab A'], 'Panels')
        wait_check('pre-check with the panel of the command line')
        assert app.runner.e.panels == ('Lab A',) and val(app, 'mane').endswith(
            'panel "Lab A": 2 symbols, 2 genes in MANE, exons ±50 bp')
        ended, app.autostart, app._autostart_end = [], True, lambda ok, text: ended.append((ok, text))
        app.arguments(str(vcf), str(lab), ['Lab C'], 'Panels')
        assert ended == [(False, 'Gene list: sheet "Panels" has no panel "Lab C" (panels: "Lab A", "Lab B", "Twice", '
                                 '"Twice", "Empty")')] and app.app_state == 'ready', (ended, app.app_state)
        app.autostart = False
        del app._autostart_end

        step('0.5.11: "Advanced settings…" → gene list: 0 to 1000 bases from an exon; pre-check again, Excel new')
        near = write_vcf(base / 'near.vcf', HEADER38, vcf_lines(fx.seq, (700, 970)))      # 970: 70 bases behind an exon
        app.choose_vcf(near)
        wait_check('pre-check near.vcf')
        z, r = run('run near.vcf')
        assert [x['Gene_List'] for x in z] == ['in scope', 'outside'] and 'widened by 50 bp' in r['Gene list scope'], (z, r)
        assert [G.pad_number(x) for x in ('', 'x', 100.0, -1, 1001, '9' * 5000, True, None)] == [None] * 8
        assert [G.pad_number(x) for x in (0, ' 100 ', 1000)] == [0, 100, 1000]
        excel, dlg = app.excel, app.advanced_dialog()
        dlg.display()
        assert dlg.pad_field.get() == '50' and '0 to' not in dlg.pad_label.cget('text')
        photo(dlg, 'mane-5-advanced')
        for wrong in ('', '-1', '1001', '5 0', 'abc'):
            dlg.pad_field.set(wrong)
            dlg.buttons['OK'].invoke()
            assert dlg.winfo_exists() and dlg.pad_label.cget('text') == 'Please enter a whole number from 0 to 1000.'
        dlg.pad_field.set('90')
        dlg.pad_field.event_generate('<<Increment>>')               # the arrows of the field
        assert dlg.pad_field.get() == '100', dlg.pad_field.get()
        dlg.buttons['OK'].invoke()
        assert dlg.result == {'device': 'auto', 'test_new': False, 'clinvar_decides': True, 'gene_pad': 100}, dlg.result
        app.advanced_apply(dlg.result)
        wait_check('pre-check with 100 bases')
        assert app.runner.e.gene_pad == 100 and val(app, 'mane').endswith('2 genes in MANE, exons ±100 bp'), val(app, 'mane')
        assert app.excel is None and app.start_button.cget('text') == 'Rewrite Excel', 'Excel file of the old number'
        z, r = run('Excel with 100 bases')
        assert app.excel == excel and [x['Gene_List'] for x in z] == ['in scope', 'in scope'], z
        assert 'widened by 100 bp on each side' in r['Gene list scope'], r['Gene list scope']
        assert 'Gene list: variants up to 100 bases from an exon are in scope (Advanced settings).' in log()
        dlg = app.advanced_dialog()
        dlg.buttons['OK'].invoke()
        app.advanced_apply(dlg.result)
        assert app.app_state == 'done' and app.excel == excel, 'OK without a change: nothing happens'
        assert G.SettingsFile(prog / 'seqverdict.json').get('gene_pad') == 100, 'the number is remembered'
        app.file_path.d['gene_pad'] = 'x'                # changed by hand: the default counts
        assert app.gene_pad() == 50
        app.file_path.d['gene_pad'] = 100
        app.advanced_apply({'gene_pad': 50})
        wait_check('pre-check with 50 bases again')
        assert val(app, 'mane').endswith(', exons ±50 bp')
        place = app.geometry()
        app.geometry('+20+420')                             # main window far down: the buttons stay above the taskbar
        app.update()
        dlg = app.advanced_dialog()
        dlg.display()
        dlg.update()
        assert 0 <= dlg.winfo_rooty() <= app.winfo_screenheight() - round(80 * app.scale) - dlg.winfo_height(), dlg.geometry()
        dlg.done(None)
        app.geometry('+' + place.split('+', 1)[1])

        step('0.5.10: "Delete": files, cache and folder gone, the gene list too; then "Use a file…"')
        dlg, state_info, button, delete_button = open_dialog()
        assert list((mane / 'cache').iterdir()), 'cache of the runs'
        answers.append(False)
        delete_button.invoke()
        assert questions[-1][0] == 'Delete MANE 1.5 (NCBI), GRCh38?' and app.mane == mane, questions[-1]
        assert f'{M.GFF_NAME} and {M.SUMMARY_NAME} (' in questions[-1][1] and ') are removed' in questions[-1][1]
        assert '"Use a file…" brings them back.' in questions[-1][1], questions[-1]
        answers.append(True)
        delete_button.invoke()
        assert not any(mane.iterdir()) and app.mane is None and app.gene_list == '' and app.gene_panels == (), \
            list(mane.iterdir())
        assert state_info.cget('text') == 'not installed' and 'files deleted from' in dlg.text.cget('text')
        assert 'Gene list removed: it needs the MANE data.' in log() and app.gene_button.instate(['disabled'])
        dl = base / 'Downloads'
        dl.mkdir()
        (dl / M.SUMMARY_NAME.replace('.txt', ' (1).txt')).write_bytes(files_list[M.SUMMARY_NAME])
        dlg.choose_file(str(dl / M.SUMMARY_NAME.replace('.txt', ' (1).txt')))
        wait_s(app, lambda: 'Still missing' in dlg.text.cget('text'), 'first file taken', 20)
        assert f'Still missing: {M.GFF_NAME}. ' in dlg.text.cget('text') and app.mane is None, dlg.text.cget('text')
        assert dlg.text.cget('style') == 'Warn.TLabel' and str(button.cget('text')) == 'Resume'
        photo(dlg, 'mane-6-one-file')
        (dl / M.GFF_NAME).write_bytes(files_list[M.GFF_NAME])
        dlg.choose_file(str(dl / M.GFF_NAME))
        wait_s(app, lambda: state_info.cget('text') == 'installed', 'second file taken', 20)
        assert app.mane == mane and dlg.text.cget('style') == 'Good.TLabel', dlg.text.cget('text')
        close(dlg)
        wait_check('pre-check after "Use a file…"')
        assert app.runner.e.mane == str(mane) and app.gene_button.instate(['!disabled'])

        step('0.5.11: closing the window during the pre-check (up to 0.5.10 it stayed open for good)')
        app.choose_vcf(vcf)
        assert app.app_state == 'check'
        app.close_window()
        try:
            assert not app.winfo_exists(), 'window still there'
        except tk.TclError:                          # destroyed
            pass
        assert not answers and not tk_error, (answers, tk_error)
    finally:
        p.stop()
        srv.stop()
        app._destroy()


def part_s3(tmp, genome):
    """S3: graphics card, device test, crash with CPU fallback, two models (Excel name with quantization).
    0.4.0: --list-devices names Iris Xe and the test card, llama.cpp uses only the test card;
    "Advanced settings…": CPU only, Repeat device test."""
    os.environ.update(FAKE_DEVICES='Vulkan0: Intel(R) Iris(R) Xe Graphics (32596 MiB, 30000 MiB free);'
                                     'Vulkan1: Test card 4000 (4096 MiB, 3800 MiB free)', FAKE_USED='Vulkan1',
                      FAKE_GPU_PAUSE='0.05', FAKE_PAUSE='0.3', FAKE_LOAD_TIME='0.5')
    item_list = 'Intel(R) Iris(R) Xe Graphics + Test card 4000 (Vulkan)'        # key of the times
    card = 'Test card 4000 (Vulkan)'                                       # display and Device column
    os.environ.pop('FAKE_GPU_ERROR', None)
    folder = tmp / 's3'
    (folder / 'models').mkdir(parents=True)
    for n in ('carbon-x-q8_0.gguf', 'carbon-x-q4_k_m.gguf'):
        (folder / 'models' / n).write_bytes(b'fake')
    payload = folder / 'payload'
    payload.mkdir()
    sample = write_vcf(payload / 'sample.vcf', HEADER38, lines_38())
    logs_dir = folder / 'logs'
    app = G.App(llama_exe=FAKE, gpu_exe=FAKE, models=sorted((folder / 'models').glob('*.gguf')),
                genome_folder=genome, settings=folder / 'seqverdict.json', log_folder=logs_dir,
                program_folder=folder)
    tk_error = []
    app.report_callback_exception = lambda record, w, tb: tk_error.append(w)
    try:
        step('S3: graphics card detected (fake), two models with selection, device test pending')
        wait_s(app, lambda: app.build and app.gpus is not None, 'build and device list')
        g = val(app, 'device')
        assert f'{item_list} (31.8 GB, 4.0 GB): device test at the first start' in g, g
        assert app.model_file.name == 'carbon-x-q4_k_m.gguf' and app.model_field.winfo_ismapped()
        assert '2 models in the program folder' in val(app, 'model_file'), val(app, 'model_file')
        assert app.test_note()[1] is False, app.test_note()          # nothing to reset yet
        app.choose_vcf(sample)
        wait_s(app, lambda: app.app_state == 'ready', 'pre-check')
        assert val(app, 'output').endswith('sample.carbon-x-q4_k_m.xlsx'), val(app, 'output')
        assert 'after the device test' in val(app, 'timestamp'), val(app, 'timestamp')
        photo(app, 's3-1-gpu')

        step('S3: start with device test (graphics card faster than CPU), then run on the graphics card')
        n0 = len(starts)
        app.start_button.invoke()
        wait_s(app, lambda: 'Device test' in app.progress_text.cget('text'), 'device test visible', 10)
        wait_s(app, lambda: app.app_state == 'done', 'run done', 60)
        fresh = starts[n0:]
        assert [s.gpu for s in fresh] == [True, False, True], [s.command(0) for s in fresh]   # Test GPU, Test CPU, run
        t = app.file_path.get('device_test')['carbon-x-q4_k_m.gguf']
        assert t['picked'] == 'gpu' and t['gpu']['layers'] == '41/41', t
        assert t['gpu']['devices'] == [['Vulkan1', 'Test card 4000']] and t['gpu_name'] == item_list, t
        g = val(app, 'device')
        assert g.startswith(f'{card}: faster than the CPU') and '41/41 layers' in g and 'Iris' not in g, g
        assert app.test_note()[1] is True and 'Last test' in app.test_note()[0], app.test_note()
        excel = payload / 'sample.carbon-x-q4_k_m.xlsx'
        ex = excel_rows(excel)
        scored = [r for r in ex if r['Verdict'] != K.NOT_SCORABLE]
        assert len(scored) == 10 and {r['Device'] for r in scored} == {card}, {r['Device'] for r in scored}
        assert {r['Quantization'] for r in scored} == {'Q4_K_M'}
        assert app.file_path.timestamp('seconds_per_variant', f'{item_list}|Q4_K_M|verdict') is not None
        assert app.file_path.timestamp('seconds_per_variant', 'CPU|Q4_K_M|verdict') is not None   # from the device test
        assert (logs_dir / 'device-test-gpu.log').is_file() and (logs_dir / 'program.log').is_file()
        log = (logs_dir / 'program.log').read_text(encoding='utf-8')
        assert f'Device test: GPU' in log and f'→ {card}.' in log, log[-800:]
        assert f'({card}, 41/41 layers on the graphics card).' in log, log[-800:]
        photo(app, 's3-2-device-test')

        step('0.4.0: Advanced settings… → CPU only (saved); reasoning on: run only on the CPU, without '
                'device test')
        dlg = app.advanced_dialog()
        assert dlg.picked.get() == 'auto' and dlg.test_button.instate(['!disabled'])
        assert dlg.buttons['OK'].cget('style') == 'Accent.TButton'
        dlg.display()
        photo(dlg, 's3-4-advanced-settings')
        dlg.radio['cpu'].invoke()
        dlg.buttons['OK'].invoke()
        assert dlg.result == {'device': 'cpu', 'test_new': False, 'clinvar_decides': True, 'gene_pad': 50}, dlg.result
        app.advanced_apply(dlg.result)
        assert app.file_path.get('device_choice') == 'cpu' and app.run_mode == 'cpu'
        assert G.SettingsFile(folder / 'seqverdict.json').get('device_choice') == 'cpu'    # stays saved
        assert val(app, 'device').startswith('CPU only (Advanced settings)'), val(app, 'device')
        app.reasoning_button.invoke()
        assert app.reasoning.get() is True
        n0 = len(starts)
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'run CPU only', 60)
        assert [s.gpu for s in starts[n0:]] == [False], [s.command(0) for s in starts[n0:]]
        scored = [r for r in excel_rows(excel) if r['Verdict'] != K.NOT_SCORABLE]
        assert {r['Device'] for r in scored} == {'CPU'} and all(r['Reasoning'] for r in scored)
        photo(app, 's3-5-cpu-only')
        dlg = app.advanced_dialog()
        assert dlg.picked.get() == 'cpu'
        dlg.radio['auto'].invoke()
        dlg.buttons['Cancel'].invoke()                     # Cancel: nothing changes
        app.advanced_apply(dlg.result)
        assert dlg.result is None and app.run_mode == 'cpu'
        dlg = app.advanced_dialog()
        dlg.radio['auto'].invoke()
        dlg.buttons['OK'].invoke()
        app.advanced_apply(dlg.result)
        assert app.run_mode == 'auto' and val(app, 'device').startswith(f'{card}: faster than the CPU'), \
            val(app, 'device')
        app.reasoning_button.invoke()
        assert app.reasoning.get() is False

        step('S3: model Q8_0 chosen: own Excel name; graphics card crashes at the 3rd request, CPU computes '
                'further')
        os.environ['FAKE_GPU_ERROR'] = '3'
        app.model_field.set('carbon-x-q8_0.gguf')
        app.model_field.event_generate('<<ComboboxSelected>>')
        wait_s(app, lambda: app.app_state == 'ready' and app.model_file.name == 'carbon-x-q8_0.gguf', 'pre-check Q8_0')
        assert val(app, 'output').endswith('sample.carbon-x-q8_0.xlsx'), val(app, 'output')
        assert 'device test at the first start' in val(app, 'device'), val(app, 'device')   # per model
        assert app.excel is None and not excel_rows(excel) == []                              # Q4 file remains
        app.runner.pause = 0.05
        n0 = len(starts)
        app.start_button.invoke()
        wait_s(app, lambda: app.app_state == 'done', 'run after the crash done', 90)
        fresh = starts[n0:]
        assert [s.gpu for s in fresh] == [True, False, True, False], [s.command(0) for s in fresh]
        ex = excel_rows(payload / 'sample.carbon-x-q8_0.xlsx')
        devices = [r['Device'] for r in ex if r['Verdict'] != K.NOT_SCORABLE]
        assert devices == [card] * 2 + ['CPU'] * 8, devices
        r = run_sheet(payload / 'sample.carbon-x-q8_0.xlsx')             # 0.4.1: both devices, both from this run
        assert r['Device'] == f'{card}: 2 variants (this run); CPU: 8 variants (this run)', r['Device']
        t = app.file_path.get('device_test')['carbon-x-q8_0.gguf']
        assert t['picked'] == 'cpu' and t['crash'] and 'does not respond' in t['crash_error'], t
        g = val(app, 'device')
        assert g.startswith(f'CPU, because {card} failed on ') and '(details in the log)' in g, g
        assert f'{card} failed: ' in (logs_dir / 'program.log').read_text(encoding='utf-8')
        photo(app, 's3-3-crash')

        step('S3: Advanced settings… → Repeat device test (works with OK): the next start measures again; Q4_K_M '
                'keeps its test')
        dlg = app.advanced_dialog()
        assert dlg.test_button.instate(['!disabled'])
        dlg.test_button.invoke()
        assert dlg.test_button.instate(['disabled']) and 'reset with OK' in dlg.test_label.cget('text')
        assert set(app.file_path.get('device_test')) == {'carbon-x-q4_k_m.gguf', 'carbon-x-q8_0.gguf'}   # not yet
        dlg.buttons['OK'].invoke()
        app.advanced_apply(dlg.result)
        assert 'device test at the first start' in val(app, 'device'), val(app, 'device')
        assert set(app.file_path.get('device_test')) == {'carbon-x-q4_k_m.gguf'}
        assert app.test_note()[1] is False
        assert 'Device test reset' in (logs_dir / 'program.log').read_text(encoding='utf-8')
        assert not tk_error, tk_error
    finally:
        app._destroy()          # also cancels after() (otherwise "invalid command name …_fetch" in the next part)


if __name__ == '__main__':
    main()
