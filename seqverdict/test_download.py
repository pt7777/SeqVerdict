#!/usr/bin/env python3
"""Tests for seqverdict_download.py (0.5.2: download and "Use a file…"), update_llama.py and the parts of
build_package.py that hang off them. No internet: a local test web server (TestServer) serves small files,
redirects like Hugging Face (302), can ignore Range, drop the connection mid-stream or answer with 503/404.
smoke_test_gui.py also uses the TestServer.

Call: python test_download.py -v
"""
from __future__ import annotations

import dataclasses
import hashlib
import os
import shutil
import socket
import ssl
import sys
import tempfile
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mane_stage as MS                  # noqa: E402
import seqverdict_download as L          # noqa: E402


# ------------------------------------------------------------------------------------------- Test-Webserver
class TestServer:
    """Small HTTP server in one thread. files = {"/path": bytes}. Switches (changeable any time):
    range_on (honour Range), cancel_after (bytes, then connection closed; once), status_sequence (list of codes
    that come before the success), redirect ({"/old": "/new"}), pause (seconds per 64-KiB block).
    requests: list of (path, Range header)."""

    def __init__(self, files_list: dict):
        self.files_list = dict(files_list)
        self.range_on = True
        self.cancel_after = None
        self.status_sequence = []
        self.redirect = {}
        self.pause = 0.0
        self.requests = []
        server = self

        class Handler(BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def log_message(self, *a):
                pass

            def do_GET(self):
                server.requests.append((self.path, self.headers.get("Range")))
                if self.path in server.redirect:
                    self.send_response(302)
                    self.send_header("Location", server.redirect[self.path])
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                if server.status_sequence:
                    code = server.status_sequence.pop(0)
                    self.send_response(code)
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                payload = server.files_list.get(self.path)
                if payload is None:
                    self.send_response(404)
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                start = 0
                r = self.headers.get("Range")
                if r and server.range_on:
                    start = int(r.split("=")[1].split("-")[0])
                    self.send_response(206)
                    self.send_header("Content-Range", f"bytes {start}-{len(payload) - 1}/{len(payload)}")
                else:
                    self.send_response(200)
                part = payload[start:]
                self.send_header("Content-Length", str(len(part)))
                self.send_header("Accept-Ranges", "bytes" if server.range_on else "none")
                self.end_headers()
                limit = server.cancel_after
                if limit is not None:
                    server.cancel_after = None
                    self.wfile.write(part[:limit])
                    self.wfile.flush()
                    self.close_connection = True
                    try:
                        self.connection.shutdown(socket.SHUT_RDWR)
                    except OSError:
                        pass
                    return
                for i in range(0, len(part), 65536):
                    if server.pause:
                        import time
                        time.sleep(server.pause)
                    try:
                        self.wfile.write(part[i:i + 65536])
                    except OSError:
                        return

        self.httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.httpd.daemon_threads = True
        self.url = f"http://127.0.0.1:{self.httpd.server_address[1]}"
        self.thread = threading.Thread(target=self.httpd.serve_forever, daemon=True)
        self.thread.start()

    def stop(self):
        self.httpd.shutdown()
        self.httpd.server_close()


def entry(payload: bytes, url: str, file_path="test-q8_0.gguf", kind="model_file", algo="sha256", key_str="t8",
            size=None, checksum=None) -> L.Entry:
    return L.Entry(key_str, kind, file_path, len(payload) if size is None else size, algo,
                     checksum or hashlib.new(algo, payload).hexdigest(), url, f"Test {file_path}", "Note")


def gguf(n: int, seed_value: int = 1) -> bytes:
    """Fake model: GGUF header + pseudo-random data (same seed = same content)."""
    rnd = __import__("random").Random(seed_value)
    return b"GGUF" + bytes(rnd.getrandbits(8) for _ in range(n - 4))


TWOBIT = b"\x43\x27\x41\x1a" + bytes(range(200)) * 5     # .2bit signature (little endian) + padding


class DownloadTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="seqverdict-download-"))
        self.payload = gguf(300_000)
        self.srv = TestServer({"/cdn/test-q8_0.gguf": self.payload})
        self.srv.redirect = {"/resolve/test-q8_0.gguf": "/cdn/test-q8_0.gguf"}
        self.e = entry(self.payload, f"{self.srv.url}/resolve/test-q8_0.gguf")
        self.folder = self.tmp / "models"

    def tearDown(self):
        self.srv.stop()
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_complete_via_redirect(self):
        reported = []
        target_path = L.download_entry(self.e, self.folder, lambda *a: reported.append(a), pause=0)
        self.assertEqual(target_path.read_bytes(), self.payload)
        self.assertFalse((self.folder / "test-q8_0.gguf.part").exists())
        self.assertEqual(reported[-1], ("download_entry", len(self.payload), len(self.payload)))
        self.assertEqual(L.app_state(self.folder, self.e), ("present", len(self.payload)))
        self.assertEqual(L.download_entry(self.e, self.folder, pause=0), target_path)          # already there: nothing to do
        self.assertEqual(len(self.srv.requests), 2)                              # 302 + file, no second fetch

    def test_connection_drops_and_resumes(self):
        self.srv.cancel_after = 100_000
        target_path = L.download_entry(self.e, self.folder, pause=0)
        self.assertEqual(target_path.read_bytes(), self.payload)
        ranges = [r for p, r in self.srv.requests if p.startswith("/cdn/")]
        self.assertEqual(ranges[0], None)
        self.assertTrue(ranges[1] and ranges[1].startswith("bytes=") and int(ranges[1][6:-1]) >= 100_000 - 65536,
                        ranges)

    def test_cancel_and_resume(self):
        cancel_event = threading.Event()

        def report(phase, n, total):          # progress comes throttled (every 0.2 s)
            if n >= 120_000:
                cancel_event.set()
        self.srv.pause = 0.1
        with self.assertRaises(L.Cancelled):
            L.download_entry(self.e, self.folder, report, cancel_event, pause=0)
        part = self.folder / "test-q8_0.gguf.part"
        n = part.stat().st_size
        self.assertTrue(0 < n < len(self.payload), n)
        z, m = L.app_state(self.folder, self.e)
        self.assertEqual((z, m), ("part", n))
        self.srv.pause = 0
        phases = []
        target_path = L.download_entry(self.e, self.folder, lambda p, *a: phases.append(p), pause=0)
        self.assertEqual(target_path.read_bytes(), self.payload)
        self.assertEqual(phases[0], "check")                                  # existing part is read
        self.assertEqual(self.srv.requests[-1][1], f"bytes={n}-")

    def test_server_without_range_starts_over(self):
        part = self.folder / "test-q8_0.gguf.part"
        self.folder.mkdir()
        part.write_bytes(self.payload[:50_000])
        self.srv.range_on = False
        target_path = L.download_entry(self.e, self.folder, pause=0)
        self.assertEqual(target_path.read_bytes(), self.payload)

    def test_wrong_part_gives_wrong_checksum(self):
        part = self.folder / "test-q8_0.gguf.part"
        self.folder.mkdir()
        part.write_bytes(b"GGUF" + b"x" * 49_996)                              # not the start of the file
        with self.assertRaises(L.DownloadError) as f:
            L.download_entry(self.e, self.folder, pause=0)
        self.assertIn("Checksum wrong", str(f.exception))
        self.assertTrue((self.folder / "test-q8_0.gguf.bad").is_file())
        self.assertFalse((self.folder / "test-q8_0.gguf").exists() or part.exists())

    def test_other_size_on_server(self):
        e = entry(self.payload, self.e.url, size=len(self.payload) + 1)
        with self.assertRaises(L.DownloadError) as f:
            L.download_entry(e, self.folder, pause=0)
        self.assertIn("out of date", str(f.exception))

    def test_404_and_503(self):
        e = entry(self.payload, f"{self.srv.url}/missing.gguf")
        with self.assertRaises(L.DownloadError) as f:
            L.download_entry(e, self.folder, pause=0)
        self.assertIn("404", str(f.exception))
        self.srv.status_sequence = [503, 503]
        self.assertEqual(L.download_entry(self.e, self.folder, pause=0).read_bytes(), self.payload)
        self.srv.status_sequence = [503] * 9
        e2 = entry(self.payload, self.e.url, file_path="two.gguf")
        with self.assertRaises(L.DownloadError) as f:
            L.download_entry(e2, self.folder, pause=0, attempts=2)
        self.assertIn("503", str(f.exception))

    def test_no_connection(self):
        s = socket.socket()
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
        s.close()
        e = entry(self.payload, f"http://127.0.0.1:{port}/x.gguf")
        with self.assertRaises(L.DownloadError) as f:
            L.download_entry(e, self.folder, pause=0, attempts=1)
        self.assertIn("No connection to 127.0.0.1", str(f.exception))

    def test_file_with_other_size_stays(self):
        self.folder.mkdir()
        (self.folder / "test-q8_0.gguf").write_bytes(b"GGUF old")
        self.assertEqual(L.app_state(self.folder, self.e)[0], "other")
        with self.assertRaises(L.DownloadError):
            L.download_entry(self.e, self.folder, pause=0)
        self.assertEqual((self.folder / "test-q8_0.gguf").read_bytes(), b"GGUF old")

    def test_delete(self):
        """0.5.3 ‘Delete’: file, download remainder and .bad gone; a hard link frees no space."""
        self.folder.mkdir()
        target_path = self.folder / "test-q8_0.gguf"
        target_path.write_bytes(self.payload)
        (self.folder / "test-q8_0.gguf.bad").write_bytes(b"GGUF x")
        self.assertEqual(L.remove(self.folder, self.e), len(self.payload) + 6)
        self.assertEqual(L.app_state(self.folder, self.e), ("missing", 0))
        self.assertEqual(sorted(self.folder.iterdir()), [])
        (self.folder / "test-q8_0.gguf.part").write_bytes(self.payload[:1000])
        self.assertEqual(L.app_state(self.folder, self.e)[0], "part")
        self.assertEqual(L.remove(self.folder, self.e), 1000)
        self.assertEqual(L.remove(self.folder, self.e), 0)
        own = self.tmp / "own.gguf"
        own.write_bytes(self.payload)
        os.link(own, target_path)
        self.assertTrue(L.linked(target_path))
        self.assertEqual(L.remove(self.folder, self.e), 0)
        self.assertFalse(target_path.exists())
        self.assertEqual(own.read_bytes(), self.payload)
        self.assertFalse(L.linked(own))

    def test_space_and_fat32(self):
        with mock.patch.object(L.shutil, "disk_usage", return_value=mock.Mock(free=10)):
            with self.assertRaises(L.DownloadError) as f:
                L.download_entry(self.e, self.folder, pause=0)
        self.assertIn("Not enough free space", str(f.exception))
        with mock.patch.object(L, "is_fat", return_value=True):
            L.precheck(self.folder, 1000, "small.2bit")                       # small file: works on FAT32
            with self.assertRaises(L.DownloadError) as f:
                L.precheck(self.folder, 100, "large.gguf", total=5 * 1024 ** 3)
        self.assertIn("FAT32", str(f.exception))
        self.assertTrue(L.filesystem("/"))                                        # Linux: from /proc/mounts
        self.assertFalse(L.removable_drive(self.tmp))


class TestAdopt(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="seqverdict-file-"))
        self.payload = gguf(200_000, seed_value=2)
        self.prog = self.tmp / "SeqVerdict"
        self.dl = self.tmp / "Downloads"
        self.dl.mkdir()
        self.catalog = (entry(self.payload, "http://x/m.gguf", file_path="carbon-x-q8_0.gguf", key_str="q8_0"),
                        entry(TWOBIT, "http://x/hg38.2bit", file_path="hg38.2bit", kind="assembly", algo="md5",
                                key_str="hg38"))
        self.p = mock.patch.object(L, "CATALOG", self.catalog)
        self.p.start()

    def tearDown(self):
        self.p.stop()
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_catalog_file_from_browser_linked(self):
        q = self.dl / "Carbon-X-Q8_0 (1).gguf"
        q.write_bytes(self.payload)
        phases = []
        u = L.adopt(q, self.prog, lambda p, *a: phases.append(p))
        self.assertEqual((u.kind, u.target_path, u.entry.key_str, u.warning),
                         ("linked", self.prog / "models" / "carbon-x-q8_0.gguf", "q8_0", ""))
        self.assertTrue(os.path.samefile(q, u.target_path))
        self.assertEqual(set(phases), {"check"})
        self.assertEqual(L.adopt(q, self.prog).kind, "present")
        self.assertEqual([p.name for p in (self.prog / "models").iterdir()], ["carbon-x-q8_0.gguf"])

    def test_copies_when_link_fails(self):
        q = self.dl / "carbon-x-q8_0.gguf"
        q.write_bytes(self.payload)
        phases = []
        with mock.patch.object(L.os, "link", side_effect=OSError("other drive")):
            u = L.adopt(q, self.prog, lambda p, *a: phases.append(p))
        self.assertEqual(u.kind, "copied")
        self.assertFalse(os.path.samefile(q, u.target_path))
        self.assertEqual(u.target_path.read_bytes(), self.payload)
        self.assertEqual(set(phases), {"copy"})

    def test_wrong_checksum_leaves_nothing(self):
        q = self.dl / "carbon-x-q8_0.gguf"
        q.write_bytes(b"GGUF" + b"\0" * (len(self.payload) - 4))                  # same size, different content
        for link in (True, False):
            with mock.patch.object(L.os, "link", side_effect=None if link else OSError("x")) if not link else \
                    mock.patch.object(L, "MAGIC", L.MAGIC):
                with self.assertRaises(L.DownloadError) as f:
                    L.adopt(q, self.prog)
            self.assertIn("Checksum wrong", str(f.exception))
            self.assertEqual(list((self.prog / "models").iterdir()), [])
        self.assertTrue(q.is_file())                                              # source stays

    def test_incomplete_foreign_and_wrong(self):
        half = self.dl / "carbon-x-q8_0 (2).gguf"
        half.write_bytes(self.payload[:1000])
        with self.assertRaises(L.DownloadError) as f:
            L.adopt(half, self.prog)
        self.assertIn("not fully downloaded", str(f.exception))
        foreign = self.dl / "other-model.gguf"
        foreign.write_bytes(b"GGUF foreign")
        u = L.adopt(foreign, self.prog)
        self.assertEqual((u.target_path.name, u.entry), ("other-model.gguf", None))
        self.assertIn("not in the catalog", u.warning)
        g = self.dl / "hg18.2bit"
        g.write_bytes(TWOBIT + b"x")
        with self.assertRaises(L.DownloadError) as f:
            L.adopt(g, self.prog)
        self.assertIn("hg19.2bit or hg38.2bit", str(f.exception))
        broken = self.dl / "broken.gguf"
        broken.write_bytes(b"<html>")
        with self.assertRaises(L.DownloadError) as f:
            L.adopt(broken, self.prog)
        self.assertIn("is not a GGUF model file", str(f.exception))
        txt = self.dl / "note_text.txt"
        txt.write_text("x")
        with self.assertRaises(L.DownloadError):
            L.adopt(txt, self.prog)

    def test_genome_in_own_folder(self):
        q = self.dl / "hg38.2bit"
        q.write_bytes(TWOBIT)
        genome = self.tmp / "own-genomes"
        u = L.adopt(q, folder={"model_file": self.prog / "models", "assembly": genome})
        self.assertEqual((u.target_path, u.kind, u.entry.algo), (genome / "hg38.2bit", "linked", "md5"))


class TestMane(unittest.TestCase):
    """0.5.10: the two MANE files belong together: one state, one download, "Use a file…" takes the neighbour along."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="seqverdict-mane-"))
        self.folder = self.tmp / "SeqVerdict" / "mane"
        self.dl = self.tmp / "Downloads"
        self.dl.mkdir()
        self.payload = [b"\x1f\x8b" + gguf(n, seed_value=n) for n in (150_000, 50_000)]
        self.names = [MS.GFF_NAME, MS.SUMMARY_NAME]
        self.srv = TestServer({f"/{n}": d for n, d in zip(self.names, self.payload)})
        self.entries = tuple(dataclasses.replace(e, bytes=len(d), checksum=hashlib.sha256(d).hexdigest(),
                                                 url=f"{self.srv.url}/{e.file_path}")
                             for e, d in zip(L.catalog("mane"), self.payload))
        self.total = sum(len(d) for d in self.payload)
        self.p = mock.patch.object(L, "CATALOG", self.entries)
        self.p.start()

    def tearDown(self):
        self.p.stop()
        self.srv.stop()
        shutil.rmtree(self.tmp, ignore_errors=True)

    def state(self):
        return L.set_state(self.folder, self.entries)

    def fetched(self):
        return [p.lstrip("/") for p, _ in self.srv.requests]

    def test_state_of_both_files(self):
        self.assertEqual(self.state(), ("missing", 0))
        self.folder.mkdir(parents=True)
        (self.folder / self.names[1]).write_bytes(self.payload[1])
        self.assertEqual(self.state(), ("part", len(self.payload[1])))          # one of two = not usable yet
        (self.folder / (self.names[0] + ".part")).write_bytes(self.payload[0][:1000])
        self.assertEqual(self.state(), ("part", len(self.payload[1]) + 1000))
        (self.folder / (self.names[0] + ".part")).unlink()
        (self.folder / self.names[0]).write_bytes(self.payload[0])
        self.assertEqual(self.state(), ("present", self.total))
        (self.folder / self.names[0]).write_bytes(b"\x1f\x8b older release")
        self.assertEqual(self.state()[0], "other")

    def test_download_both_progress_over_the_sum(self):
        reported = []
        paths = L.download_set(self.entries, self.folder, lambda *a: reported.append(a), pause=0)
        self.assertEqual(paths, [self.folder / n for n in self.names])
        self.assertEqual([p.read_bytes() for p in paths], self.payload)
        self.assertEqual(self.state(), ("present", self.total))
        done = [n for phase, n, total in reported if phase == "download_entry"]
        self.assertEqual({total for phase, n, total in reported}, {self.total})
        self.assertEqual((done, done[-1]), (sorted(done), self.total))
        self.assertIn(len(self.payload[0]), done)                              # end of the first file
        L.download_set(self.entries, self.folder, pause=0)
        self.assertEqual(self.fetched(), self.names)                           # there already: nothing fetched again

    def test_cancel_in_second_file_then_resume(self):
        cancel_event = threading.Event()

        def report(phase, n, total):
            if n >= len(self.payload[0]):
                cancel_event.set()
        with self.assertRaises(L.Cancelled):
            L.download_set(self.entries, self.folder, report, cancel_event, pause=0)
        self.assertEqual(L.app_state(self.folder, self.entries[0])[0], "present")
        self.assertEqual(self.state()[0], "part")
        self.srv.requests.clear()
        L.download_set(self.entries, self.folder, pause=0)
        self.assertEqual(self.state(), ("present", self.total))
        self.assertEqual(self.fetched(), self.names[1:])

    def test_wrong_checksum_of_one_file(self):
        self.srv.files_list["/" + self.names[1]] = self.payload[1][:-1] + b"x"
        with self.assertRaises(L.DownloadError) as f:
            L.download_set(self.entries, self.folder, pause=0)
        self.assertIn(self.names[1], str(f.exception))
        self.assertEqual(L.app_state(self.folder, self.entries[0])[0], "present")
        self.assertNotEqual(self.state()[0], "present")

    def test_kind_from_name(self):
        for name, kind in (("m.GGUF", "model_file"), ("hg38.2bit", "assembly"), (self.names[0], "mane"),
                           ("MANE.GRCh38.v1.5.summary (1).txt.gz", "mane"), ("mane.grch38.v1.5.summary.txt(1).gz", "mane"),
                           ("clinvar_20261201.vcf.gz", None), ("MANE.GRCh38.v1.5.summary.txt", None), ("x.gz", None)):
            self.assertEqual(L.kind_from_name(name), kind, name)

    def test_adopt_takes_the_neighbour_along(self):
        for n, d in zip(self.names, self.payload):
            (self.dl / n).write_bytes(d)
        for chosen in self.names:
            parts = L.adopt_set(self.dl / chosen, self.folder)
            self.assertEqual([u.target_path.name for u in parts][0], chosen)
            self.assertEqual({(u.target_path.name, u.kind) for u in parts}, {(n, "linked") for n in self.names})
            self.assertEqual(self.state(), ("present", self.total))
            self.assertEqual([u.kind for u in L.adopt_set(self.dl / chosen, self.folder)], ["present"])
            for e in self.entries:
                L.remove(self.folder, e)
        self.assertEqual(sorted(p.name for p in self.dl.iterdir()), sorted(self.names))     # sources untouched

    def test_adopt_one_file_with_browser_name(self):
        q = self.dl / "MANE.GRCh38.v1.5.summary.txt (1).gz"
        q.write_bytes(self.payload[1])
        (u,) = L.adopt_set(q, self.folder)
        self.assertEqual((u.target_path, u.kind, u.warning), (self.folder / self.names[1], "linked", ""))
        self.assertEqual(self.state()[0], "part")

    def test_adopt_wrong_files(self):
        older = self.dl / "MANE.GRCh38.v1.4.summary.txt.gz"
        older.write_bytes(b"\x1f\x8b older release")
        unpacked = self.dl / self.names[1]
        unpacked.write_bytes(b"#NCBI_GeneID\tEnsembl_Gene\n")                  # unpacked by the browser, old name
        for q, text in ((older, "is not one of the two files SeqVerdict uses from MANE release 1.5"),
                        (unpacked, "is not a gzip")):
            with self.assertRaises(L.DownloadError) as f:
                L.adopt_set(q, self.folder)
            self.assertIn(text, str(f.exception))
            self.assertEqual(self.state(), ("missing", 0))


class CertificateCheck(unittest.TestCase):
    """0.5.9: the system checks certificates (truststore); without truststore the stored certificates only."""

    def test_truststore_when_installed(self):
        try:
            import truststore
        except ImportError:
            self.skipTest("truststore not installed")
        self.assertIsInstance(L._ssl_context(), truststore.SSLContext)

    def test_fallback_without_truststore(self):
        with mock.patch.dict(sys.modules, {"truststore": None}):
            c = L._ssl_context()
        self.assertEqual(type(c).__name__, "SSLContext")
        self.assertEqual(type(c).__module__, "ssl")
        self.assertEqual(c.verify_mode, ssl.CERT_REQUIRED)
        self.assertTrue(c.check_hostname)


class Catalog(unittest.TestCase):
    def test_catalog(self):
        models = L.catalog("model_file")
        self.assertEqual([(e.key_str, e.recommended) for e in models], [("q5_k_m", True), ("q8_0", False), ("q4_k_m", False)])   # 0.5.4
        self.assertEqual([e.file_path for e in L.catalog("assembly")], ["hg38.2bit", "hg19.2bit"])
        mane = L.catalog("mane")                                                             # 0.5.10
        self.assertEqual([e.file_path for e in mane], [MS.GFF_NAME, MS.SUMMARY_NAME])
        self.assertEqual({(e.folder, e.algo, f"release_{L.MANE_RELEASE}/" in e.url) for e in mane}, {("mane", "sha256", True)})
        for e in L.CATALOG:
            self.assertTrue(e.url.startswith("https://") and e.url.endswith(e.file_path), e.url)
            self.assertEqual(len(e.checksum), 64 if e.algo == "sha256" else 32)


if __name__ == "__main__":
    unittest.main()
