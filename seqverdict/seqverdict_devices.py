#!/usr/bin/env python3
"""SeqVerdict: devices.

The program folder holds two llama.cpp folders from the official packages of the same build:
  llama/cpu/     CPU build (computes without a graphics driver; a broken Vulkan driver does not disturb it)
  llama/vulkan/  Vulkan build (NVIDIA, AMD, Intel with normal drivers)
1. Detection: `llama/vulkan/llama-server --list-devices` names the graphics cards that llama.cpp would use
   (Vulkan default: all discrete cards, otherwise the first integrated one).
2. Device test (once per machine, model and build; only if a graphics card is present): the same test variant
   (KRAS G12D, default window: from 0.5.4 ±2000 bp, before ±500; verdict only) first on the graphics card, then
   on the CPU, and it ends as soon as it is slower. The faster path goes in seqverdict.json ("device_test").
   Onboard graphics and old cards drop out on their own this way.
3. If the graphics card crashes (start or run), the GUI keeps computing with the CPU and remembers that.
4. Name in display and Device column (0.4.0): only the devices llama.cpp really uses ("using device" in the
   server log, display_name()). The --list-devices list stays the key for fingerprint and measured times.
"""
from __future__ import annotations

import ctypes
import datetime as dt
import json
import os
import random
import time
from pathlib import Path

import seqverdict_core as K
import seqverdict_server as S

# Test variant for the device test: KRAS G12D, plus-strand C>T (both coordinates checked in S1 via Ensembl)
PROBE = (("hg38", "chr12", 25245350), ("hg19", "chr12", 25398284))


def exe_name() -> str:
    return "llama-server.exe" if os.name == "nt" else "llama-server"


def find_paths(folder: Path) -> dict:
    """{"cpu": path|None, "gpu": path|None}. CPU: llama/cpu/, otherwise the first llama-server under llama/ outside
    of llama/vulkan/ (in the container llama/b12774-ubuntu-x64/…). Graphics card: llama/vulkan/."""
    llama, name = Path(folder) / "llama", exe_name()
    cpu = llama / "cpu" / name
    if not cpu.is_file():
        hits = sorted(p for p in llama.glob(f"**/{name}")
                         if p.is_file() and p.relative_to(llama).parts[0].lower() != "vulkan")
        cpu = hits[0] if hits else None
    gpu = llama / "vulkan" / name
    return {"cpu": cpu, "gpu": gpu if gpu.is_file() else None}


def find_models(folder: Path) -> list:
    return sorted(p for p in (Path(folder) / "models").glob("*.gguf") if p.is_file())


def device_name(gpus) -> str:
    """All graphics cards from --list-devices, e.g. 'NVIDIA GeForce GTX 1650 (Vulkan)'. Key for the measured
    times in seqverdict.json; shown only while it is unknown which ones llama.cpp uses."""
    return " + ".join(g.text for g in gpus) + " (Vulkan)" if gpus else "CPU"


def display_name(gpus, used=None) -> str:
    """Name for display and Device column: only the devices in use, used = [(name, text)] from
    seqverdict_server.devices_from_log(), e.g. 'NVIDIA RTX A500 Laptop GPU (Vulkan)'. Without info (no server
    started yet, log without -lv 4): all devices from --list-devices."""
    if not used:
        return device_name(gpus)
    texts = {g.name: g.text for g in gpus or ()}
    return " + ".join(texts.get(n, t) for n, t in used) + " (Vulkan)"


def memory():
    """Total working memory in bytes (Windows: GlobalMemoryStatusEx; Linux: MemTotal, at most the
    cgroup limit of a container), otherwise None."""
    if os.name == "nt":
        class Status(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_uint32), ("dwMemoryLoad", ctypes.c_uint32)] + \
                       [(n, ctypes.c_uint64) for n in ("ullTotalPhys", "ullAvailPhys", "ullTotalPageFile",
                                                       "ullAvailPageFile", "ullTotalVirtual", "ullAvailVirtual",
                                                       "ullAvailExtendedVirtual")]
        st = Status()
        st.dwLength = ctypes.sizeof(st)
        try:
            if ctypes.WinDLL("kernel32").GlobalMemoryStatusEx(ctypes.byref(st)):
                return int(st.ullTotalPhys)
        except (OSError, AttributeError):
            pass
        return None
    total = None
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemTotal:"):
                total = int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    try:
        limit = Path("/sys/fs/cgroup/memory.max").read_text().strip()
        if limit.isdigit() and (total is None or int(limit) < total):
            total = int(limit)
    except OSError:
        pass
    return total


def memory_warning(model_file, ram, gpus) -> str:
    """Warning when the model does not fit in RAM next to Windows (margin 2.5 GB) and no
    graphics card takes it whole: then the system swaps and every variant takes minutes."""
    try:
        size = Path(model_file).stat().st_size
    except (OSError, TypeError):
        return ""
    if not ram or size + 2.5e9 <= ram:
        return ""
    if any(not g.integrated and g.mib * 2**20 >= size * 1.1 for g in gpus or ()):
        return ""
    return (f"RAM {number(ram / 2**30, 0)} GB is tight for this model ({number(size / 1e9, 1)} GB): very slow. "
            "Choose a smaller model (e.g. Q4_K_M).")


def number(x, digits=2) -> str:
    """Number for the (English) interface: decimal point."""
    return f"{x:.{digits}f}"


def fingerprint(build, gpus, model_file, window=K.WINDOW_DEFAULT) -> str:
    """If build, graphics card (name, memory), model or window of the device test changes, the old device test
    no longer counts (0.5.4: new window, old measurements with ±500 are repeated once)."""
    try:
        size = Path(model_file).stat().st_size
    except (OSError, TypeError):
        size = 0
    return json.dumps({"build": build or "", "gpus": [[g.text, g.mib] for g in gpus or ()],
                       "model_file": K.model_info(model_file)[0], "size": size, "window": window}, sort_keys=True, ensure_ascii=False)


def sample_prompt(genome_folder, window=K.WINDOW_DEFAULT) -> str:
    """Prompt of the test variant as in a run (plus strand, ±window from the genome). Without genome: a fixed
    random sequence of the same length (only for the timing)."""
    for assembly, chrom, pos in PROBE:
        fpath = Path(genome_folder) / f"{assembly}.2bit"
        if not fpath.is_file():
            continue
        try:
            with K.TwoBit(fpath) as zb:
                a = K.split_parts(0, [chrom, str(pos), ".", "C", "T"])[0]
                K.prepare(a, zb, assembly)
                if a.scorable and a.gname:
                    left, right, _ = K.flanks(zb, a, window)
                    return K.PROMPTS["standard"].format(ref=left + a.ref + right, alt=left + a.alt + right)
        except (OSError, K.CoreError, ValueError):
            continue
    r = random.Random(12)
    left, right = ("".join(r.choice("ACGT") for _ in range(window)) for _ in range(2))
    return K.PROMPTS["standard"].format(ref=left + "C" + right, alt=left + "T" + right)


class Measurement:
    """One path: start llama-server (load time), one query (seconds), shut down. The running server is reported via
    set_server so the cancel button can stop it right away."""

    def __init__(self, exe, gpu, model_file, prompt, log, cancel_event, set_server=lambda s: None):
        self.exe, self.gpu, self.model_file, self.prompt, self.log = exe, gpu, model_file, prompt, log
        self.cancel_event, self.set_server = cancel_event, set_server

    def __call__(self, limit=None) -> dict:
        ctx = S.context_for(K.WINDOW_DEFAULT, K.max_tokens_for())
        srv = S.LlamaServer(self.exe, self.model_file, ctx=ctx, gpu=self.gpu, log=self.log)
        self.set_server(srv)
        t0 = time.monotonic()
        try:
            try:
                srv.start(cancel_event=self.cancel_event)
            except S.ServerStartError as ex:
                if self.cancel_event.is_set():
                    raise K.Cancelled() from None
                return {"err": str(ex)[:500]}
            download_entry = round(time.monotonic() - t0, 1)
            client = K.Client(srv.url, timeout=limit or 900)
            t1 = time.monotonic()
            try:
                client.chat(K.ask_server(self.prompt))
            except (K.ServerError, K.RequestError) as ex:
                if self.cancel_event.is_set():
                    raise K.Cancelled() from None
                duration = time.monotonic() - t1
                if limit and duration >= limit * 0.9 and srv.running():
                    return {"load_s": download_entry, "seconds": None, "slower_than_s": round(limit, 1)}
                return {"load_s": download_entry, "err": f"{ex} {srv.log_tail(4)}"[:500]}
            return {"load_s": download_entry, "seconds": round(time.monotonic() - t1, 2), "layers": srv.layers(),
                    "devices": [list(g) for g in srv.devices()]}   # lists as after reading the JSON
        finally:
            self.set_server(None)
            srv.stop(wait_s=0)


def decide(gpu: dict, cpu: dict) -> str:
    gs, cs = gpu.get("seconds"), cpu.get("seconds")
    if gs is None:
        return "cpu"                       # graphics card does not start or crashes
    if cs is None:
        return "gpu"                       # CPU slower than the graphics card (measurement cancelled) or error
    return "gpu" if gs <= cs else "cpu"


def device_test(ways, gpus, model_file, genome_folder, log_folder, cancel_event, phase=lambda t: None,
                set_server=lambda s: None) -> dict:
    """Graphics card against CPU with the same test variant. Result for seqverdict.json (without fingerprint)."""
    prompt = sample_prompt(genome_folder)
    log_folder = Path(log_folder)
    res = {"date_str": dt.datetime.now().isoformat(timespec="seconds"), "gpu_name": device_name(gpus)}
    phase(f"Device test 1/2 (first start only): {device_name(gpus)} …")
    g = Measurement(ways["gpu"], True, model_file, prompt, log_folder / "device-test-gpu.log", cancel_event,
                set_server)()
    phase("Device test 2/2: CPU …")
    limit = g["seconds"] * 1.05 + 1 if g.get("seconds") else None
    c = Measurement(ways["cpu"] or ways["gpu"], False, model_file, prompt, log_folder / "device-test-cpu.log", cancel_event,
                set_server)(limit)
    res.update(gpu=g, cpu=c, picked=decide(g, c))
    return res


def test_label(t: dict) -> str:
    """Short text for log and display: 'GPU 2.1 s, CPU 9.8 s per variant'."""
    def part(d):
        if d.get("seconds") is not None:
            return f"{number(d['seconds'], 1)} s"
        if d.get("slower_than_s") is not None:
            return f"over {number(d['slower_than_s'], 1)} s (stopped)"
        return "error"
    return f"GPU {part(t.get('gpu') or {})}, CPU {part(t.get('cpu') or {})} per variant"
