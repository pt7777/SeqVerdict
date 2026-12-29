#!/usr/bin/env python3
"""SeqVerdict 0.5.2: catalog and download for models and genomes (no interface; 0.5.4: Q5_K_M recommended;
0.5.10: the two MANE files).

Used by seqverdict_gui.py (buttons "Download…", "Use a file…") and build_package.py (same checksums, one place).
- Catalog: Carbon-X Q5_K_M (recommended from 0.5.4), Q8_0 and Q4_K_M from Hugging Face, hg38/hg19 from UCSC. The genomes
  ship in the package; the download is ready in case they leave the package because of their size.
  MANE release 1.5 (gene annotation, mane_stage.py) from NCBI: two files that belong together, see download_set(),
  set_state() and adopt_set().
- download_entry(): urllib with the system proxy (Windows internet settings or environment variables; no PAC files)
  and the system certificates via truststore (0.5.9: Windows checks the chain itself and fetches a missing root
  certificate, as a browser does; UCSC uses a root that a fresh Windows does not have stored yet). Without truststore
  the stored certificates only (ssl.create_default_context).
  Resuming via <file>.part with Range (Hugging Face and UCSC answer with 206, checked); the checksum
  runs while loading, an existing part is read once beforehand. Connection errors: up to 5 new attempts
  (like curl --retry 5 in build_package.py). Wrong checksum: <file>.bad. Cancel any time, the part stays.
- adopt(): an already existing file (browser download, stick, network drive) into models\\, genome\\ or mane\\:
  same drive = hard link (immediate, no space), otherwise copied. A catalog file is recognised by its size
  (also "carbon-x-q8_0 (1).gguf" from the browser), checked and stored under the catalog name; a foreign
  .gguf goes with a warning, a foreign .2bit does not (the program needs hg19.2bit/hg38.2bit from UCSC).
- In advance: free space, FAT32 (no files over 4 GB), note for removable drives (USB stick).
Texts for the user and identifiers in English (as in the rest of the project).
"""
from __future__ import annotations

import hashlib
import http.client
import os
import re
import shutil
import ssl
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

URL_MODEL = "https://huggingface.co/HuggingFaceBio/Carbon-X-GGUF/resolve/main/{file_path}"
URL_GENOME = "https://hgdownload.soe.ucsc.edu/goldenPath/{g}/bigZips/{g}.2bit"
MODELS = {  # short name: file, bytes, sha256 (LFS-oid at Hugging Face)
    "q4_k_m": ("carbon-x-q4_k_m.gguf", 9636318080, "f71cfa705527387d13f99ddf4111362ae80101fb9510ace64e7b99b86567ec1f"),
    "q5_k_m": ("carbon-x-q5_k_m.gguf", 11051895680, "e0eec249d24e783c03f5ede188b19b544e26a2e4101918514d62c7bc1957ceff"),
    "q6_k": ("carbon-x-q6_k.gguf", 12555946880, "48469892d0e5d3163ea33f88bae097bf4a0a7494c65a7d74341b5a7b978cddf0"),
    "q8_0": ("carbon-x-q8_0.gguf", 15755742080, "48241178b67ab5423a74f65552dd04628ac16f2fa5d1a60dc94019d86fa6f453"),
}
GENOMES = {   # file, bytes, md5 (bigZips/md5sum.txt at UCSC)
    "hg38": ("hg38.2bit", 835393456, "dcc3ea27079aa6dc3f9deccd7275e0f8"),
    "hg19": ("hg19.2bit", 816241703, "bcdbfbe9da62f19bee88b74dabef8cd3"),
}
MANE_RELEASE = "1.5"
URL_MANE = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_" + MANE_RELEASE + "/{file_path}"
MANE = {      # file (as mane_stage.py expects it), bytes, sha256; md5 checked against md5checksums.txt at NCBI
    "mane_gff": ("MANE.GRCh38.v1.5.ensembl_genomic.gff.gz", 10349746,
                 "69089bbc84d1d3c3ce31c2ed3f85b6c3169fb8836d092a082623c59a43fd22ef"),
    "mane_summary": ("MANE.GRCh38.v1.5.summary.txt.gz", 1115288,
                     "d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c"),
}
FOLDERS = {"model_file": "models", "assembly": "genome", "mane": "mane", "source": "sources"}   # in the program folder


@dataclass(frozen=True)
class Entry:
    key_str: str          # q5_k_m, q8_0, q4_k_m, hg38, hg19, mane_gff, mane_summary
    kind: str                 # model_file | assembly | mane
    file_path: str
    bytes: int
    algo: str                # sha256 | md5
    checksum: str
    url: str
    title_text: str
    note: str
    recommended: bool = False

    @property
    def folder(self) -> str:
        """Subfolder in the program folder."""
        return FOLDERS[self.kind]


def _model(k, title_text, note, recommended=False) -> Entry:
    file_path, n, checksum = MODELS[k]
    return Entry(k, "model_file", file_path, n, "sha256", checksum, URL_MODEL.format(file_path=file_path), title_text, note, recommended)


def _genome(g, title_text, note) -> Entry:
    file_path, n, checksum = GENOMES[g]
    return Entry(g, "assembly", file_path, n, "md5", checksum, URL_GENOME.format(g=g), title_text, note)


def _mane(k) -> Entry:
    file_path, n, checksum = MANE[k]
    return Entry(k, "mane", file_path, n, "sha256", checksum, URL_MANE.format(file_path=file_path),
                 f"MANE {MANE_RELEASE} (NCBI), GRCh38",
                 "Adds gene, transcript, consequence and HGVS notation to the Excel file; needed for a gene list.")


# What the interface offers. 0.5.4: Q5_K_M recommended, Q8_0 and Q4_K_M stay. Basis:
# own measurement series: ±500 Q5_K_M 68% vs Q8_0 69% (McNemar p 0.53), CPU 10.3 vs 15.4 s; Q4_K_M 67%
# (p 0.027), on the CPU not faster than Q5_K_M (prefill 37 vs 41 t/s). Q6_K only in the build script, untested.
CATALOG = (
    _model("q5_k_m", "Carbon-X Q5_K_M", "About as accurate as Q8_0 in tests on 1000 ClinVar variants and about a third "
                                         "faster without a graphics card.", recommended=True),
    _model("q8_0", "Carbon-X Q8_0", "Largest file and slowest without a graphics card; for computers with a large "
                                     "graphics card."),
    _model("q4_k_m", "Carbon-X Q4_K_M", "Smallest file; slightly less accurate than Q8_0 in the same tests."),
    _genome("hg38", "Genome hg38 (GRCh38)", "For VCF files on GRCh38 / hg38."),
    _genome("hg19", "Genome hg19 (GRCh37)", "For VCF files on GRCh37 / hg19."),
    _mane("mane_gff"),                       # 0.5.10: both files are needed, one row in the interface
    _mane("mane_summary"),
)

PART = ".part"
WRONG = ".bad"
BLOCK = 1 << 20
FAT_LIMIT = 4 * 1024 ** 3 - 1         # largest file on FAT32
RESERVE = 200 * 10 ** 6                # this much should stay free after download or copy
MAGIC = {"model_file": (b"GGUF",), "assembly": (b"\x43\x27\x41\x1a", b"\x1a\x41\x27\x43"),   # .2bit: 0x1A412743 LE/BE
         "mane": (b"\x1f\x8b",)}
FORMAT = {"model_file": "GGUF model", "assembly": ".2bit genome", "mane": "gzip"}
CLIENT = "SeqVerdict"                  # User-Agent (the GUI appends the version)
NETWORK_ERROR_CODES = (408, 425, 429, 500, 502, 503, 504)


class DownloadError(Exception):
    """Message for the user, in plain English."""


class Cancelled(Exception):
    pass


def size_text(n) -> str:
    return f"{n / 1e9:.1f} GB" if n >= 1e8 else f"{n / 1e6:.1f} MB"


def catalog(kind=None) -> list:
    return [e for e in CATALOG if kind is None or e.kind == kind]


# --------------------------------------------------------------------------------------------- State
def app_state(folder, e: Entry) -> tuple:
    """('present', bytes) | ('part', bytes) | ('other', bytes) | ('missing', 0) for the file e in the folder.
    'present' means: right size (the checksum is checked when loading/taking over, not at every start)."""
    target_path = Path(folder) / e.file_path
    if target_path.is_file():
        n = target_path.stat().st_size
        return ("present", n) if n == e.bytes else ("other", n)
    part = target_path.with_name(target_path.name + PART)
    if part.is_file():
        return "part", part.stat().st_size
    return "missing", 0


def set_state(folder, entries) -> tuple:
    """app_state() of files that belong together (MANE: two files), as one state; bytes = sum of what is there.
    One of two files missing counts as 'part'."""
    states = [app_state(folder, e) for e in entries]
    names = {z for z, _ in states}
    state = names.pop() if len(names) == 1 else "other" if "other" in names else "part"
    return state, sum(n for _, n in states)


def linked(fpath) -> bool:
    """True if the file is a hard link to another copy ("Use a file…", same drive)."""
    try:
        return Path(fpath).stat().st_nlink > 1
    except OSError:
        return False


def remove(folder, e: Entry) -> int:
    """‘Delete’ (0.5.3): removes the file e, its download remainder (.part) and a discarded file (.bad) from
    the folder. Returns the bytes that became free; a hard link does not count (the other copy stays).
    OSError (e.g. file in use under Windows) goes to the caller, then the other files are untouched."""
    target_path = Path(folder) / e.file_path
    free_space = 0
    for p in (target_path, target_path.with_name(target_path.name + PART), target_path.with_name(target_path.name + WRONG)):
        if p.is_file():
            st = p.stat()
            p.unlink()
            if st.st_nlink <= 1:
                free_space += st.st_size
    return free_space


# --------------------------------------------------------------------------------------------- Drive
def _windows_root(fpath) -> str:
    import ctypes
    buffer = ctypes.create_unicode_buffer(1024)
    if not ctypes.windll.kernel32.GetVolumePathNameW(str(Path(fpath).resolve()), buffer, len(buffer)):
        return ""
    return buffer.value


def filesystem(fpath) -> str:
    """Name of the file system ('NTFS', 'FAT32', 'exFAT', 'ext4' …) or '' if unknown."""
    fpath = Path(fpath)
    while not fpath.exists() and fpath != fpath.parent:
        fpath = fpath.parent
    try:
        if os.name == "nt":
            import ctypes
            root_dir = _windows_root(fpath)
            name = ctypes.create_unicode_buffer(64)
            if root_dir and ctypes.windll.kernel32.GetVolumeInformationW(root_dir, None, 0, None, None, None, name, 64):
                return name.value
            return ""
        best, kind = "", ""
        real = str(fpath.resolve())
        with open("/proc/mounts", encoding="utf-8") as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 3:
                    point = parts[1].replace("\\040", " ")
                    if (real == point or real.startswith(point.rstrip("/") + "/")) and len(point) >= len(best):
                        best, kind = point, parts[2]
        return kind
    except (OSError, AttributeError, ValueError):
        return ""


def is_fat(fpath) -> bool:
    return filesystem(fpath).upper() in ("FAT", "FAT32", "VFAT", "MSDOS")


def removable_drive(fpath) -> bool:
    """Windows: drive reports as removable media (USB stick, SD card; USB hard drives do not count)."""
    if os.name != "nt":
        return False
    try:
        import ctypes
        root_dir = _windows_root(fpath)
        return bool(root_dir) and ctypes.windll.kernel32.GetDriveTypeW(root_dir) == 2      # DRIVE_REMOVABLE
    except (OSError, AttributeError):
        return False


def precheck(folder, bytes_new: int, name: str, total: int | None = None) -> None:
    """Folder can be created, FAT32 (file over 4 GB) and space. bytes_new = what still must go to disk, total = size
    of the finished file (default bytes_new)."""
    folder = Path(folder)
    try:
        folder.mkdir(parents=True, exist_ok=True)
    except OSError as x:
        raise DownloadError(f"Cannot create the folder {folder}: {x}") from None
    if (total or bytes_new) > FAT_LIMIT and is_fat(folder):
        raise DownloadError(f"The drive of {folder} uses FAT32, which cannot hold files over 4 GB ({name}). Copy the "
                         "whole SeqVerdict folder to a drive with NTFS or exFAT (e.g. the local disk) and start it "
                         "there.")
    try:
        free_space = shutil.disk_usage(folder).free
    except OSError:
        return
    if free_space < bytes_new + RESERVE:
        raise DownloadError(f"Not enough free space for {name}: {size_text(free_space)} free on this drive, "
                         f"{size_text(bytes_new + RESERVE)} needed.")


# --------------------------------------------------------------------------------------------- Checksum
def _read_checksum(fpath, algo, progress_cb, cancel_event, total=None, phase="check"):
    """Hash object over the file (for an existing part or a file that is taken over)."""
    h = hashlib.new(algo)
    n = 0
    total = total or Path(fpath).stat().st_size
    with open(fpath, "rb") as f:
        while block := f.read(8 * BLOCK):
            if cancel_event is not None and cancel_event.is_set():
                raise Cancelled()
            h.update(block)
            n += len(block)
            progress_cb(phase, n, total)
    return h, n


def _throttled(progress_cb, tick=0.2):
    """Report progress at most every tick seconds (and always at the end)."""
    last = [0.0]

    def f(phase, n, total):
        now = time.monotonic()
        if n >= total or now - last[0] >= tick:
            last[0] = now
            progress_cb(phase, n, total)
    return f


def _none_text(*_a):
    pass


# --------------------------------------------------------------------------------------------- Download
def _ssl_context() -> ssl.SSLContext:
    """Certificate check of the operating system (truststore: Windows CryptoAPI incl. fetching missing root
    certificates, macOS Security framework, Linux the system store). Fallback: the stored certificates only."""
    try:
        import truststore
        return truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
    except ImportError:
        return ssl.create_default_context()


def _opener():
    """urllib with system proxy (ProxyHandler reads the internet settings under Windows, otherwise *_proxy) and the
    certificate check of the system (_ssl_context)."""
    return urllib.request.build_opener(urllib.request.ProxyHandler(),
                                       urllib.request.HTTPSHandler(context=_ssl_context()))


def _wait(seconds, cancel_event) -> None:
    end_pos = time.monotonic() + seconds
    while time.monotonic() < end_pos:
        if cancel_event is not None and cancel_event.is_set():
            raise Cancelled()
        time.sleep(0.1)


def _network_text(x) -> str:
    cause = getattr(x, "reason", x)
    if isinstance(cause, ssl.SSLCertVerificationError) or isinstance(x, ssl.SSLCertVerificationError):
        return ("the certificate check failed (company network with its own certificate?). Download the file in "
                "the web browser instead and use \"Use a file…\".")
    return f"{type(cause).__name__}: {cause}"


def download_entry(e: Entry, folder, progress_cb=None, cancel_event=None, opener=None, attempts=5, pause=10.0,
          timeout=60.0) -> Path:
    """Downloads e to folder/e.file_path (via folder/e.file_path.part, resumable) and checks the sum. Returns the path.
    progress_cb(phase, bytes, total) with phase 'check' (existing part) or 'download_entry'; cancel_event = Event."""
    folder = Path(folder)
    target_path = folder / e.file_path
    part = target_path.with_name(target_path.name + PART)
    report = _throttled(progress_cb or _none_text)
    opener = opener or _opener()
    if target_path.is_file():
        if target_path.stat().st_size == e.bytes:
            return target_path
        raise DownloadError(f"{target_path} exists, but with another size ({size_text(target_path.stat().st_size)} instead of "
                         f"{size_text(e.bytes)}). Rename or delete it, then download again.")
    n = part.stat().st_size if part.is_file() else 0
    if n > e.bytes:
        part.unlink()
        n = 0
    precheck(folder, e.bytes - n, e.file_path, e.bytes)
    if n:
        h, n = _read_checksum(part, e.algo, report, cancel_event, total=n)
    else:
        h = hashlib.new(e.algo)
    error_sequence = 0
    while n < e.bytes:
        if cancel_event is not None and cancel_event.is_set():
            raise Cancelled()
        header = {"User-Agent": CLIENT, "Accept-Encoding": "identity"}
        if n:
            header["Range"] = f"bytes={n}-"
        try:
            answer = opener.open(urllib.request.Request(e.url, headers=header), timeout=timeout)
        except urllib.error.HTTPError as x:
            x.close()
            if x.code == 407:
                raise DownloadError("The proxy server asks for a login. Download the file in the web browser instead "
                                 "and use \"Use a file…\".") from None
            if x.code not in NETWORK_ERROR_CODES:
                raise DownloadError(f"The server answered {x.code} {x.reason} for {e.url}.") from None
            error_sequence += 1
            if error_sequence > attempts:
                raise DownloadError(f"The server answers {x.code} {x.reason} again and again. Try again later "
                                 "(\"Resume\" continues where it stopped).") from None
            _wait(pause, cancel_event)
            continue
        except (urllib.error.URLError, OSError, http.client.HTTPException) as x:
            if isinstance(getattr(x, "reason", None), ssl.SSLCertVerificationError) or \
                    isinstance(x, ssl.SSLCertVerificationError):
                raise DownloadError("Download failed: " + _network_text(x)) from None
            error_sequence += 1
            if error_sequence > attempts:
                raise DownloadError(f"No connection to {urllib.parse.urlparse(e.url).hostname}: {_network_text(x)}. "
                                 "Check the internet connection; \"Resume\" continues where it stopped. Behind a "
                                 "proxy that needs a configuration script, download the file in the web browser "
                                 "and use \"Use a file…\".") from None
            _wait(pause, cancel_event)
            continue
        with answer:
            if n and answer.status == 200:            # server ignores Range: from the start
                n, h = 0, hashlib.new(e.algo)
            elif answer.status == 206:
                m = re.match(r"bytes (\d+)-\d+/(\d+|\*)", answer.headers.get("Content-Range", ""))
                if not m or int(m.group(1)) != n:
                    raise DownloadError(f"The server sent the wrong part of {e.file_path}. Try again later.")
                if m.group(2) != "*" and int(m.group(2)) != e.bytes:
                    raise DownloadError(f"{e.file_path} on the server has another size ({size_text(int(m.group(2)))} "
                                     f"instead of {size_text(e.bytes)}): the catalog of this SeqVerdict version is "
                                     "out of date.")
            length = answer.headers.get("Content-Length")
            if answer.status == 200 and length and int(length) != e.bytes:
                raise DownloadError(f"{e.file_path} on the server has another size ({size_text(int(length))} instead of "
                                 f"{size_text(e.bytes)}): the catalog of this SeqVerdict version is out of date.")
            try:
                f = open(part, "ab" if n else "wb")
            except OSError as x:
                raise DownloadError(f"Cannot write {part}: {x}") from None
            with f:
                while n < e.bytes:
                    if cancel_event is not None and cancel_event.is_set():
                        raise Cancelled()
                    try:
                        block = answer.read1(min(BLOCK, e.bytes - n))     # what is there: progress and cancel right away
                    except (OSError, http.client.HTTPException) as x:
                        err = x
                        break
                    if not block:
                        err = ConnectionError("connection closed by the server")
                        break
                    try:
                        f.write(block)
                    except OSError as x:
                        raise DownloadError(f"Cannot write {part}: {x}") from None
                    h.update(block)
                    n += len(block)
                    error_sequence = 0
                    report("download_entry", n, e.bytes)
                else:
                    err = None
        if n < e.bytes:
            error_sequence += 1
            if error_sequence > attempts:
                raise DownloadError(f"The connection breaks again and again ({_network_text(err)}). \"Resume\" "
                                 "continues where it stopped.")
            _wait(min(pause, 2.0), cancel_event)
    if h.hexdigest() != e.checksum:
        wrong = target_path.with_name(target_path.name + WRONG)
        os.replace(part, wrong)
        raise DownloadError(f"Checksum wrong after the download ({e.algo}): the file was kept as {wrong.name} and "
                         "is not used. Please download again.")
    os.replace(part, target_path)
    return target_path


def download_set(entries, folder, progress_cb=None, cancel_event=None, **kw) -> list:
    """download_entry() for files that belong together, one after the other; returns the paths. Files that are already
    there are not fetched again. The progress of the download runs over the sum of all files."""
    report, total, before, paths = progress_cb or _none_text, sum(e.bytes for e in entries), 0, []
    for e in entries:
        def part(phase, n, of, start=before):
            if phase == "download_entry":
                report(phase, start + n, total)
            else:
                report(phase, n, of)              # check of an existing part: of this part only
        paths.append(download_entry(e, folder, part, cancel_event, **kw))
        before += e.bytes
    return paths


# --------------------------------------------------------------------------------------------- existing file
@dataclass
class Adoption:
    target_path: Path
    entry: Entry | None      # None = foreign model (not in the catalog)
    kind: str                     # linked | copied | present
    warning: str = ""


def _normal(name: str) -> str:
    """'Carbon-X-Q8_0 (1).gguf' -> 'carbon-x-q8_0.gguf' (the browser appends numbers)."""
    stem, file_suffix = os.path.splitext(name.lower())
    return re.sub(r"\s*\(\d+\)$", "", stem).strip() + file_suffix


def kind_from_name(name: str):
    """model_file | assembly | mane | None. MANE by the start of the name: browsers put their number in different
    places ("….summary (1).txt.gz", "….summary.txt(1).gz")."""
    n = name.lower()
    return "model_file" if n.endswith(".gguf") else "assembly" if n.endswith(".2bit") else \
        "mane" if n.startswith("mane.") and n.endswith(".gz") else None


def _same_file(a: Path, b: Path) -> bool:
    try:
        return a.samefile(b)
    except OSError:
        return False


def _copy(source: Path, target_path: Path, algo, report, cancel_event):
    """source -> target_path.part (with checksum in the stream) -> returns (hash or None, part path)."""
    part = target_path.with_name(target_path.name + PART)
    h = hashlib.new(algo) if algo else None
    total, n = source.stat().st_size, 0
    try:
        with open(source, "rb") as q, open(part, "wb") as z:
            while block := q.read(8 * BLOCK):
                if cancel_event is not None and cancel_event.is_set():
                    raise Cancelled()
                z.write(block)
                if h:
                    h.update(block)
                n += len(block)
                report("copy", n, total)
    except (Cancelled, OSError):
        part.unlink(missing_ok=True)
        raise
    return h, part


def adopt(source, program_folder=None, progress_cb=None, cancel_event=None, folder=None) -> Adoption:
    """Bring an existing model (.gguf), genome (.2bit) or MANE file into the program folder (see module header).
    folder = {'model_file': path, 'assembly': path, 'mane': path} instead of the subfolders of program_folder (e.g.
    --genome-folder)."""
    source = Path(source)
    report = _throttled(progress_cb or _none_text)
    if not source.is_file():
        raise DownloadError(f"File not found: {source}")
    kind = kind_from_name(source.name)
    if kind is None:
        raise DownloadError("Please choose a model file (.gguf), a genome file (.2bit) or a MANE file (MANE….gz).")
    try:
        with open(source, "rb") as f:
            start_pos = f.read(4)
    except OSError as x:
        raise DownloadError(f"Cannot read {source}: {x}") from None
    if not start_pos.startswith(MAGIC[kind]):
        raise DownloadError(f"{source.name} is not a {FORMAT[kind]} file (damaged, or not fully downloaded).")
    n = source.stat().st_size
    folder_d = folder or {}
    target_folder = Path(folder_d.get(kind) or Path(program_folder) / FOLDERS[kind])
    e = next((k for k in CATALOG if k.kind == kind and k.bytes == n), None)
    if e is None:
        same_name = next((k for k in CATALOG if k.kind == kind and _normal(source.name) == k.file_path.lower()), None)
        if same_name:
            raise DownloadError(f"{source.name} has {size_text(n)}, the catalog file has "
                             f"{size_text(same_name.bytes)}: not fully downloaded, or another version. "
                             "Please download it again.")
        if kind == "assembly":
            raise DownloadError(f"{source.name} is not one of the genome files SeqVerdict uses (hg19.2bit or hg38.2bit "
                             "from UCSC).")
        if kind == "mane":
            raise DownloadError(f"{source.name} is not one of the two files SeqVerdict uses from MANE release "
                             f"{MANE_RELEASE}: " + ", ".join(k.file_path for k in catalog("mane")) + ".")
    target_path = target_folder / (e.file_path if e else source.name)
    warning = "" if e else (f"{source.name} is not in the catalog: SeqVerdict is tested only with Carbon-X. The "
                            "prompt and the answer words may not fit this model.")
    if _same_file(source, target_path):
        return Adoption(target_path, e, "present", warning)
    if target_path.exists():
        if e and target_path.is_file() and target_path.stat().st_size == e.bytes:
            return Adoption(target_path, e, "present", warning)
        raise DownloadError(f"{target_path} already exists. Rename or delete it first.")
    algo = e.algo if e else None
    # 1. Hard link (same drive): immediate, no space; check the catalog file afterwards
    try:
        target_folder.mkdir(parents=True, exist_ok=True)
    except OSError as x:
        raise DownloadError(f"Cannot create the folder {target_folder}: {x}") from None
    tmp = target_path.with_name(target_path.name + ".new")
    tmp.unlink(missing_ok=True)
    try:
        os.link(source, tmp)
    except OSError:
        tmp = None
    if tmp is not None:
        try:
            if algo:
                h, _ = _read_checksum(tmp, algo, report, cancel_event)
                if h.hexdigest() != e.checksum:
                    raise DownloadError(f"Checksum wrong ({algo}): {source.name} is damaged or another version. "
                                     "Please download it again.")
            os.replace(tmp, target_path)
        finally:
            if tmp.exists():
                tmp.unlink()
        target_path.with_name(target_path.name + PART).unlink(missing_ok=True)     # remainder of a cancelled download
        return Adoption(target_path, e, "linked", warning)
    # 2. Copy (other drive, stick, network drive) with checksum in the stream
    precheck(target_folder, n, target_path.name)
    h, part = _copy(source, target_path, algo, report, cancel_event)
    if h and h.hexdigest() != e.checksum:
        part.unlink(missing_ok=True)
        raise DownloadError(f"Checksum wrong ({algo}): {source.name} is damaged or another version. Please download "
                         "it again.")
    os.replace(part, target_path)
    return Adoption(target_path, e, "copied", warning)


def adopt_set(source, folder, progress_cb=None, cancel_event=None) -> list:
    """adopt() for one of the MANE files; the other one comes along if it is still missing in the folder and lies next
    to the source. Returns one Adoption per file."""
    kind = kind_from_name(Path(source).name)
    parts = [adopt(source, None, progress_cb, cancel_event, {kind: folder})]
    for e in catalog(kind):
        neighbour = Path(source).with_name(e.file_path)
        if app_state(folder, e)[0] != "present" and neighbour.is_file():
            parts.append(adopt(neighbour, None, progress_cb, cancel_event, {kind: folder}))
    return parts


if __name__ == "__main__":       # overview for developers: python seqverdict_download.py [program folder]
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
    for k in CATALOG:
        print(f"{k.key_str:12} {k.file_path:39} {size_text(k.bytes):>8}  {app_state(base / k.folder, k)}  {k.url}")
