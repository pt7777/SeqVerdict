#!/usr/bin/env python3
"""SeqVerdict: start llama-server invisibly (127.0.0.1, free port) and stop it
again (S1/S2), device list and server parameters for CPU and GPU (S3), used devices from the log (0.4.0).

Server parameters (S3):
  -c        from the window and max_tokens (context_for), at least 2048; KV f16 = 160 KiB per token
  -np 1     one slot, queries one after another
  --cache-ram 0   no prompt cache in RAM (default 8 GiB: useless here, dangerous on 16-GB PCs)
  -lv 4     log level 4: only here llama.cpp (b12774) writes "load_tensors: offloaded X/Y layers to GPU"
            (layer count for GUI, report and llama-bench -ngl). Cost: the server log per query is ~2.2 instead
            of ~1 KB
  -t/-tb    0.5.4: -t = physical cores (answer), -tb = all logical processors (prompt, ~93% of the time);
            measured: 16 instead of 8 threads up to +5 % faster prefill on a CPU with SMT; without SMT all cores fastest.
            Only without threads= (the GUI); with threads= (command line --threads) as before only -t.
  CPU:      --device none -ngl 0   (nothing on the graphics card; else partial offload in the Vulkan build)
  Graphics: without -ngl and without --device: llama.cpp takes the Vulkan default choice (all discrete cards,
            otherwise the first integrated one) and spreads with --fit (on by default, 1 GiB margin) as many
            layers onto the card as fit in the free graphics memory
Windows: llama-server runs in a job object with KILL_ON_JOB_CLOSE. If the program is killed hard
(Task Manager), Windows closes the last handle on the job and ends llama-server too.
"""
from __future__ import annotations

import ctypes
import os
import re
import socket
import struct
import subprocess
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

CREATE_NO_WINDOW = 0x08000000
CONTEXT_MIN = 2048
_DEVICE = re.compile(r"^\s+(\S+): (.*) \((\d+) MiB, (\d+) MiB free\)\s*$")
_VULKAN = re.compile(r"ggml_vulkan: (\d+) = (.*?) \(.*?\| uma: (\d)")
_OFFLOAD = re.compile(r"offloaded (\d+)/(\d+) layers to GPU")
# b12774: 'llama_prepare_model_devices: using device Vulkan1 (NVIDIA RTX A500 Laptop GPU) (0000:03:00.0) - 3368 MiB free'
# (older builds: 'llama_model_load_from_file_impl: using device …', without PCI address). Names can contain brackets
# ("Intel(R) Iris(R) Xe Graphics"): the name only ends before the PCI address or before ' - N MiB free'.
_USED = re.compile(r"using device (\S+) \((.*?)\)(?: \([0-9A-Fa-f]{4}:[0-9A-Fa-f]{2}:[0-9A-Fa-f]{2}\.[0-9A-Fa-f]\))?"
                      r" - \d+ MiB free")


class ServerStartError(Exception):
    pass


def _flags() -> int:
    return CREATE_NO_WINDOW if os.name == "nt" else 0


def _list(exe) -> list:
    return [str(x) for x in exe] if isinstance(exe, (list, tuple)) else [str(exe)]


def free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def build_text(exe) -> str:
    """'b12774 (171527522)' from `llama-server --version`, otherwise ''."""
    try:
        r = subprocess.run(_list(exe) + ["--version"], capture_output=True, text=True, timeout=60,
                           stdin=subprocess.DEVNULL, creationflags=_flags(), errors="replace")
    except (OSError, subprocess.SubprocessError):
        return ""
    m = re.search(r"build (\d+), commit ([0-9a-f]+)", r.stdout + r.stderr)
    return f"b{m.group(1)} ({m.group(2)})" if m else ""


# ------------------------------------------------------------------------------------------ Devices
@dataclass
class Device:
    name: str            # "Vulkan0"
    text: str            # "NVIDIA GeForce GTX 1650"
    mib: int             # graphics memory in total
    free_mib: int
    integrated: bool = False


def read_devices(text: str) -> list:
    """Output of `llama-server --list-devices` (format b12774: '  Vulkan0: NAME (4096 MiB, 3500 MiB free)',
    without device '  (none)'). The ggml_vulkan lines before it say whether a card is integrated (uma: 1)."""
    uma = {int(m.group(1)): m.group(3) == "1" for m in map(_VULKAN.search, text.splitlines()) if m}
    out_dir = []
    for line in text.splitlines():
        m = _DEVICE.match(line)
        if m:
            name = m.group(1)
            no = re.search(r"(\d+)$", name)
            out_dir.append(Device(name, m.group(2).strip(), int(m.group(3)), int(m.group(4)),
                              bool(no and name.lower().startswith("vulkan") and uma.get(int(no.group(1))))))
    return out_dir


def device_list(exe, timeout=120) -> tuple:
    """(devices, error text). CPU is not listed by llama.cpp. If vulkan-1.dll is missing (no graphics driver),
    llama.cpp leaves the Vulkan backend out: then the list is empty, without an error."""
    try:
        r = subprocess.run(_list(exe) + ["--list-devices"], capture_output=True, text=True, timeout=timeout,
                           stdin=subprocess.DEVNULL, creationflags=_flags(), errors="replace")
    except subprocess.TimeoutExpired:
        return [], f"--list-devices does not answer after {timeout} s"
    except OSError as ex:
        return [], f"llama-server (Vulkan) does not start: {ex}"
    text = (r.stdout or "") + "\n" + (r.stderr or "")
    if r.returncode != 0:
        last = " | ".join(z for z in text.strip().splitlines()[-3:] if z.strip())
        return [], f"--list-devices ended with code {r.returncode}: {last}"[:400]
    return read_devices(text), ""


def _cores_windows() -> int:
    """Physical cores via GetLogicalProcessorInformationEx(RelationProcessorCore): one entry per core."""
    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    f = k32.GetLogicalProcessorInformationEx
    f.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.POINTER(ctypes.c_uint32)]
    f.restype = ctypes.c_int
    n = ctypes.c_uint32(0)
    f(0, None, ctypes.byref(n))             # returns only the needed buffer size
    if not n.value:
        return 0
    buffer = ctypes.create_string_buffer(n.value)
    if not f(0, buffer, ctypes.byref(n)):
        return 0
    return cores_from_buffer(buffer.raw[:n.value])


def cores_from_buffer(raw_b: bytes) -> int:
    """Entries RelationProcessorCore (Relationship = 0) in SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX data: per entry
    Relationship (DWORD), Size (DWORD), then Size − 8 bytes of content. Own function, testable under Linux."""
    i = number = 0
    while i + 8 <= len(raw_b):
        kind, size = struct.unpack_from("<II", raw_b, i)
        if size < 8:
            break
        number += kind == 0
        i += size
    return number


def _cores_linux(cpus) -> int:
    """Physical cores among the usable CPUs: distinct (package, core) from /sys; 0 if unreadable."""
    cores = set()
    for c in cpus:
        t = Path(f"/sys/devices/system/cpu/cpu{c}/topology")
        try:
            cores.add(((t / "physical_package_id").read_text().strip(), (t / "core_id").read_text().strip()))
        except OSError:
            return 0
    return len(cores)


def cores() -> tuple:
    """(physical cores, logical processors) for -t/-tb (0.5.4); 0 = unknown (then llama.cpp decides itself)."""
    try:
        cpus = sorted(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        cpus = list(range(os.cpu_count() or 0))
    logical = len(cpus)
    try:
        physical = _cores_windows() if os.name == "nt" else _cores_linux(cpus)
    except (OSError, AttributeError, ValueError, struct.error):
        physical = 0
    physical = max(physical, 0)
    return (min(physical, logical) if logical else physical), logical


def threads_parameter(threads=0) -> list:
    """['-t', N, '-tb', M] for llama-server: threads > 0 = only -t threads (as until 0.5.3); else physical cores and
    all logical processors, -tb only if it is more than -t (otherwise equal to llama.cpp's default)."""
    if threads:
        return ["-t", str(threads)]
    physical, logical = cores()
    parts = ["-t", str(physical)] if physical else []
    if physical and logical > physical:
        parts += ["-tb", str(logical)]
    return parts


def context_for(window: int, max_tokens: int) -> int:
    """-c for a window of ±window bases: worst case two sequences of 4·window+1 bases each (allele up to
    2·window+1 long), about 1 token per 6 bases; factor 1.5 for N, short runs and the question text, plus template
    and answer. Rounded to 512, min CONTEXT_MIN (±500 → 2048, ±1000 → 2560, ±4000 → 8192, 8704 with reason)."""
    bases = 2 * (4 * max(1, window) + 1)
    n = bases / 6 * 1.5 + 160 + max_tokens
    return max(CONTEXT_MIN, -(-int(n) // 512) * 512)


def _last_start(log) -> str:
    """Server log since the last start (LlamaServer.start() writes "=== time command" before each start), otherwise ''."""
    try:
        text = Path(log).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""
    i = text.rfind("\n=== ")
    return text[i + 1:] if i >= 0 else text


def layers_from_log(log) -> str:
    """'41/41' from 'load_tensors: offloaded 41/41 layers to GPU' in the server log (last start), otherwise ''."""
    m = None
    for m in _OFFLOAD.finditer(_last_start(log)):
        pass
    return f"{m.group(1)}/{m.group(2)}" if m else ""


def devices_from_log(log) -> list:
    """[(name, text)] of the devices llama.cpp really used at the last start, e.g.
    [("Vulkan1", "NVIDIA RTX A500 Laptop GPU")]. Listed but unused devices (e.g. an Iris Xe beside the RTX
    A500) are absent here. Needs -lv 4. Empty on the CPU path (--device none), without log, before loading."""
    out_dir = []
    for m in _USED.finditer(_last_start(log)):
        if m.group(1) not in [n for n, _ in out_dir]:
            out_dir.append((m.group(1), m.group(2).strip()))
    return out_dir


# ------------------------------------------------------------------------- Windows: job object
class _IoCounter(ctypes.Structure):
    _fields_ = [(n, ctypes.c_uint64) for n in ("ReadOperationCount", "WriteOperationCount", "OtherOperationCount",
                                               "ReadTransferCount", "WriteTransferCount", "OtherTransferCount")]


class _Limits(ctypes.Structure):          # JOBOBJECT_BASIC_LIMIT_INFORMATION
    _fields_ = [("PerProcessUserTimeLimit", ctypes.c_int64), ("PerJobUserTimeLimit", ctypes.c_int64),
                ("LimitFlags", ctypes.c_uint32), ("MinimumWorkingSetSize", ctypes.c_size_t),
                ("MaximumWorkingSetSize", ctypes.c_size_t), ("ActiveProcessLimit", ctypes.c_uint32),
                ("Affinity", ctypes.c_size_t), ("PriorityClass", ctypes.c_uint32), ("SchedulingClass", ctypes.c_uint32)]


class _LimitsExtended(ctypes.Structure):  # JOBOBJECT_EXTENDED_LIMIT_INFORMATION (x64: 144 Bytes)
    _fields_ = [("BasicLimitInformation", _Limits), ("IoInfo", _IoCounter), ("ProcessMemoryLimit", ctypes.c_size_t),
                ("JobMemoryLimit", ctypes.c_size_t), ("PeakProcessMemoryUsed", ctypes.c_size_t),
                ("PeakJobMemoryUsed", ctypes.c_size_t)]


JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE = 0x2000
JOB_OBJECT_EXTENDED_LIMIT_INFORMATION = 9


def job_object(proc):
    """Windows: put the process in a new job object with KILL_ON_JOB_CLOSE. Returns the handle (keep it open,
    close it on exit) or None (not Windows, or Windows refuses: then without this protection)."""
    if os.name != "nt":
        return None
    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    k32.CreateJobObjectW.restype = ctypes.c_void_p
    k32.CreateJobObjectW.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p]
    k32.SetInformationJobObject.restype = ctypes.c_int
    k32.SetInformationJobObject.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_uint32]
    k32.AssignProcessToJobObject.restype = ctypes.c_int
    k32.AssignProcessToJobObject.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    k32.CloseHandle.argtypes = [ctypes.c_void_p]
    job = k32.CreateJobObjectW(None, None)
    if not job:
        return None
    info = _LimitsExtended()
    info.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
    if (k32.SetInformationJobObject(job, JOB_OBJECT_EXTENDED_LIMIT_INFORMATION, ctypes.byref(info),
                                    ctypes.sizeof(info))
            and k32.AssignProcessToJobObject(job, int(proc._handle))):
        return job
    k32.CloseHandle(job)
    return None


def _job_close(job) -> None:
    if job and os.name == "nt":
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        k32.CloseHandle.argtypes = [ctypes.c_void_p]
        k32.CloseHandle(job)


# ------------------------------------------------------------------------------------ llama-server
class LlamaServer:
    def __init__(self, exe, model_file, ctx=CONTEXT_MIN, threads=0, gpu=False, cache_ram=0, extra=(), log=None):
        self.exe = _list(exe)
        self.model_file, self.ctx, self.threads, self.gpu, self.cache_ram = str(model_file), ctx, threads, gpu, cache_ram
        self.extra, self.log = list(extra), Path(log) if log else None
        self.proc, self.url, self._logf, self.job = None, "", None, None
        self._op = urllib.request.build_opener(urllib.request.ProxyHandler({}))

    def command(self, port):
        cmd = self.exe + ["-m", self.model_file, "--host", "127.0.0.1", "--port", str(port), "-c", str(self.ctx),
                          "-np", "1", "--cache-ram", str(self.cache_ram), "-lv", "4"]
        if not self.gpu:
            cmd += ["--device", "none", "-ngl", "0"]
        return cmd + threads_parameter(self.threads) + self.extra

    def start(self, wait_s=900, cancel_event=None):
        """Starts llama-server and waits until /health reports 200. cancel_event: threading.Event (GUI button)."""
        if not Path(self.model_file).is_file():
            raise ServerStartError(f"model file missing: {self.model_file}")
        port = free_port()
        if self.log:
            self.log.parent.mkdir(parents=True, exist_ok=True)
            self._logf = open(self.log, "ab")
            self._logf.write(f"\n=== {time.strftime('%Y-%m-%d %H:%M:%S')} {' '.join(self.command(port))}\n"
                             .encode("utf-8", "replace"))
            self._logf.flush()
        self.proc = subprocess.Popen(self.command(port), stdin=subprocess.DEVNULL,
                                     stdout=self._logf or subprocess.DEVNULL, stderr=subprocess.STDOUT,
                                     creationflags=_flags())
        self.job = job_object(self.proc)
        self.url = f"http://127.0.0.1:{port}"
        end_pos = time.monotonic() + wait_s
        while time.monotonic() < end_pos:
            if cancel_event is not None and cancel_event.is_set():
                self.stop(wait_s=0)
                raise ServerStartError("start cancelled")
            rc = self.proc.poll()
            if rc is not None:
                self._clean_up()
                raise ServerStartError(f"llama-server exited (code {rc}). {self.log_tail()}")
            try:
                with self._op.open(self.url + "/health", timeout=5) as r:
                    if r.status == 200:
                        return self.url
            except urllib.error.HTTPError as ex:
                ex.close()              # 503 = model still loading
            except (urllib.error.URLError, OSError):
                pass                    # port not open yet
            time.sleep(0.5)
        self.stop()
        raise ServerStartError(f"llama-server not ready after {wait_s} s. {self.log_tail()}")

    def running(self) -> bool:
        return self.proc is not None and self.proc.poll() is None

    def log_tail(self, n=8) -> str:
        if not self.log or not self.log.exists():
            return ""
        lines = self.log.read_text(encoding="utf-8", errors="replace").splitlines()
        return "Last log lines: " + " | ".join(lines[-n:])

    def layers(self) -> str:
        return layers_from_log(self.log) if self.log else ""

    def devices(self) -> list:
        """Devices used by this start, see devices_from_log()."""
        return devices_from_log(self.log) if self.log else []

    def _clean_up(self):
        f, self._logf = self._logf, None    # stop() can come from two threads (cancel button, worker thread)
        if f:
            f.close()
        job, self.job = self.job, None
        _job_close(job)

    def stop(self, wait_s=15):
        """Stop; wait_s=0 ends at once (cancel button: the running query is then lost, the progress file is
        not). Without wait_s=0 llama-server under Linux first finishes the running query."""
        if self.proc and self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(wait_s)
            except subprocess.TimeoutExpired:
                self.proc.kill()
                self.proc.wait(15)
        self._clean_up()

    def __enter__(self):
        self.start()
        return self

    def __exit__(self, *a):
        self.stop()
