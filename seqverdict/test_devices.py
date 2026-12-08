#!/usr/bin/env python3
"""Tests for S3: device list, server parameters, device test, job object structure, name suffix (no Tk, no model).

The fake server (fake_server.py) plays llama-server: --list-devices from FAKE_DEVICES, graphics card without
"--device none" (FAKE_GPU_PAUSE, FAKE_GPU_ERROR). With a real hg38.2bit also: test variant = KRAS G12D.
Start: python test_devices.py -v
"""
from __future__ import annotations

import ctypes
import json
import os
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import seqverdict_devices as GE   # noqa: E402
import seqverdict_core as K       # noqa: E402
import seqverdict_server as S     # noqa: E402

FAKE = [sys.executable, str(HERE / "fake_server.py")]
REAL_GENOMES = HERE.parent / "genome"
KRAS_60 = ("TATTCGTCCACAAAATGATTCTGAATTAGCTGTATCGTCAAGGCACTCTTGCCTACGCCACCAGCTCCAACTACCACAAGTTTATATTCAGTCATTTTC"
           "AGCAGGCCTTATAATAAAAATA")      # Section "Checked example" of the handover (Ensembl REST)
CARD = "Vulkan0: Test card 4000 (4096 MiB, 3800 MiB free)"
ENVIRONMENT = ("FAKE_DEVICES", "FAKE_PAUSE", "FAKE_GPU_PAUSE", "FAKE_GPU_ERROR", "FAKE_LOAD_TIME", "FAKE_USED")


class Environment:
    def __init__(self, **values_list):
        self.values_list = values_list

    def __enter__(self):
        for k in ENVIRONMENT:
            os.environ.pop(k, None)
        os.environ.update({k: str(v) for k, v in self.values_list.items()})

    def __exit__(self, *a):
        for k in ENVIRONMENT:
            os.environ.pop(k, None)


class DeviceList(unittest.TestCase):
    def test_formats(self):
        self.assertEqual(S.read_devices("Available devices:\n  (none)\n"), [])
        nv = S.read_devices("ggml_vulkan: Found 1 Vulkan devices:\n"
                            "ggml_vulkan: 0 = NVIDIA GeForce GTX 1650 (NVIDIA) | uma: 0 | fp16: 1 | bf16: 0\n"
                            "Available devices:\n  Vulkan0: NVIDIA GeForce GTX 1650 (4096 MiB, 3591 MiB free)\n")
        self.assertEqual(nv, [S.Device("Vulkan0", "NVIDIA GeForce GTX 1650", 4096, 3591, False)])
        amd = S.read_devices("ggml_vulkan: 0 = AMD Radeon RX 7600 (AMD proprietary driver) | uma: 0 | fp16: 1\n"
                             "ggml_vulkan: 1 = AMD Radeon(TM) Graphics (AMD proprietary driver) | uma: 1 | fp16: 1\n"
                             "Available devices:\n  Vulkan0: AMD Radeon RX 7600 (8176 MiB, 7900 MiB free)\n"
                             "  Vulkan1: AMD Radeon(TM) Graphics (16384 MiB, 15000 MiB free)\n")
        self.assertEqual([(g.text, g.integrated) for g in amd],
                         [("AMD Radeon RX 7600", False), ("AMD Radeon(TM) Graphics", True)])
        self.assertEqual(GE.device_name(amd), "AMD Radeon RX 7600 + AMD Radeon(TM) Graphics (Vulkan)")
        self.assertEqual(GE.device_name([]), "CPU")

    def test_fake_and_real_build(self):
        with Environment(FAKE_DEVICES=CARD):
            g, err = S.device_list(FAKE)
        self.assertEqual((g, err), ([S.Device("Vulkan0", "Test card 4000", 4096, 3800, False)], ""))
        with Environment():
            self.assertEqual(S.device_list(FAKE), ([], ""))
        g, err = S.device_list([sys.executable, "-c", "import sys; print('broken'); sys.exit(5)"])
        self.assertEqual(g, [])
        self.assertIn("code 5", err)
        real = GE.find_paths(HERE.parent)["cpu"]
        if real:                                   # container: CPU build b12774 reports "(none)"
            self.assertEqual(S.device_list(real), ([], ""))


class Parameter(unittest.TestCase):
    def test_context(self):
        self.assertEqual([S.context_for(w, K.max_tokens_for()) for w in (60, 500, 1000, 4000)],
                         [2048, 2048, 2560, 8192])
        self.assertEqual(S.context_for(4000, K.max_tokens_for(True)), 8704)

    def test_command(self):
        cpu = S.LlamaServer("llama-server", "m.gguf", ctx=2048).command(8080)
        self.assertEqual(cpu[cpu.index("-c") + 1], "2048")
        self.assertEqual(cpu[cpu.index("--cache-ram") + 1], "0")
        self.assertEqual(cpu[cpu.index("--device") + 1], "none")
        self.assertEqual(cpu[cpu.index("-ngl") + 1], "0")
        self.assertEqual(cpu[cpu.index("-np") + 1], "1")
        self.assertEqual(cpu[cpu.index("-lv") + 1], "4")     # otherwise the line "offloaded X/Y layers" is missing in b12774
        gpu = S.LlamaServer("llama-server", "m.gguf", gpu=True).command(8080)
        self.assertNotIn("--device", gpu)
        # 0.5.4: no threads -t = physical cores, -tb = all logical ones; with threads only -t (CLI --threads)
        physical, logical = S.cores()
        if physical and logical > physical:
            self.assertEqual((cpu[cpu.index("-t") + 1], cpu[cpu.index("-tb") + 1]), (str(physical), str(logical)))
        fixed = S.LlamaServer("llama-server", "m.gguf", threads=4).command(8080)
        self.assertEqual(fixed[fixed.index("-t") + 1], "4")
        self.assertNotIn("-tb", fixed)
        import struct
        core = struct.pack("<II", 0, 48) + bytes(40)                     # RelationProcessorCore, 48 Bytes (x64)
        self.assertEqual(S.cores_from_buffer(core * 6), 6)
        self.assertEqual(S.cores_from_buffer(core * 2 + struct.pack("<II", 2, 16) + bytes(8) + core), 3)
        self.assertEqual(S.cores_from_buffer(core + struct.pack("<II", 0, 0) + core), 1)   # broken size: stop
        self.assertEqual(S.cores_from_buffer(b""), 0)
        alt = S.cores
        try:
            for val, expected in (((6, 12), ["-t", "6", "-tb", "12"]), ((6, 6), ["-t", "6"]), ((0, 8), [])):
                S.cores = lambda val=val: val
                self.assertEqual(S.threads_parameter(), expected)
        finally:
            S.cores = alt
        self.assertNotIn("-ngl", gpu)            # default "auto" with --fit
        self.assertIn("--cache-ram", gpu)
        self.assertEqual(gpu[gpu.index("-lv") + 1], "4")

    def test_request_like_s1(self):
        b = K.ask_server("P")
        self.assertEqual((b["max_tokens"], b["stop"], b["temperature"], b["logprobs"], b["top_logprobs"]),
                         (8, ["\n"], 0, True, 20))
        self.assertEqual(b["chat_template_kwargs"], {"enable_thinking": False})
        b = K.ask_server("P", reasoning=True)
        self.assertEqual(b["max_tokens"], 400)
        self.assertNotIn("stop", b)

    def test_job_structure(self):
        if ctypes.sizeof(ctypes.c_void_p) == 8:
            self.assertEqual(ctypes.sizeof(S._LimitsExtended), 144)   # JOBOBJECT_EXTENDED_LIMIT_INFORMATION x64
        self.assertIsNone(S.job_object(None) if os.name != "nt" else None)

    def test_layers_from_log(self):
        with tempfile.TemporaryDirectory() as t:
            log = Path(t) / "s.log"
            log.write_text("load_tensors: offloaded 12/41 layers to GPU\n...\nload_tensors: offloaded 13/41 layers "
                           "to GPU\n")
            self.assertEqual(S.layers_from_log(log), "13/41")
            self.assertEqual(S.layers_from_log(Path(t) / "missing.log"), "")
            # 0.4.0: only the last start counts (CPU start after a GPU start: no layers, no device)
            log.write_text("\n=== 2026-12-03 19:27:53 llama-server.exe -m q8.gguf\n"
                           "0.01.508.729 I llama_prepare_model_devices: using device Vulkan1 (NVIDIA RTX A500 Laptop GPU) "
                           "(0000:03:00.0) - 3368 MiB free\nload_tensors: offloaded 4/41 layers to GPU\n"
                           "\n=== 2026-12-03 19:28:23 llama-server.exe -m q8.gguf --device none -ngl 0\n...\n")
            self.assertEqual((S.layers_from_log(log), S.devices_from_log(log)), ("", []))

    def test_devices_from_log(self):
        """0.4.0: device name only for the devices llama.cpp uses (e.g. Iris Xe listed, unused)."""
        with tempfile.TemporaryDirectory() as t:
            log = Path(t) / "s.log"
            log.write_text("\n=== alt\nllama_prepare_model_devices: using device Vulkan0 (Alt) - 1 MiB free\n"
                           "\n=== 2026-12-03 19:28:02 llama-server.exe\n"
                           "0.01.349.216 I llama_prepare_model_devices: using device Vulkan1 (NVIDIA RTX A500 Laptop GPU) "
                           "(0000:03:00.0) - 3368 MiB free\n"
                           "0.01.349.300 I llama_prepare_model_devices: using device Vulkan2 (Intel(R) Arc(TM) A770 "
                           "Graphics (DG2)) - 15000 MiB free\n"
                           "llama_model_load_from_file_impl: using device Vulkan1 (NVIDIA RTX A500 Laptop GPU) - 3368 "
                           "MiB free\nload_tensors: offloaded 4/41 layers to GPU\n")
            used = S.devices_from_log(log)
            self.assertEqual(used, [("Vulkan1", "NVIDIA RTX A500 Laptop GPU"),
                                       ("Vulkan2", "Intel(R) Arc(TM) A770 Graphics (DG2)")])
            self.assertEqual(S.devices_from_log(Path(t) / "missing.log"), [])
            self.assertEqual(S.LlamaServer("x", "m.gguf", log=log).devices(), used)
        gpus = [S.Device("Vulkan0", "Intel(R) Iris(R) Xe Graphics", 32596, 30000, True),
                S.Device("Vulkan1", "NVIDIA RTX A500 Laptop GPU", 3965, 3368)]
        self.assertEqual(GE.display_name(gpus, [("Vulkan1", "x")]), "NVIDIA RTX A500 Laptop GPU (Vulkan)")
        self.assertEqual(GE.display_name(gpus, [["Vulkan9", "New card"]]), "New card (Vulkan)")   # from the JSON
        self.assertEqual(GE.display_name(gpus, []), "Intel(R) Iris(R) Xe Graphics + NVIDIA RTX A500 Laptop GPU (Vulkan)")
        self.assertEqual(GE.display_name([], None), "CPU")

    def test_name_suffix(self):
        """0.5.0: <VCF name>.<model file without .gguf>; without model file (only --server) as up to 0.4.1."""
        e = K.Settings(vcf="/d/sample.vcf.gz", name_suffix="carbon-x-q4_k_m")
        self.assertEqual(K.output_base(e).name, "sample.carbon-x-q4_k_m")
        e = K.Settings(vcf="/d/sample.vcf.gz", name_suffix="carbon-x-q8_0", control="swap")
        self.assertEqual(K.output_base(e).name, "sample.carbon-x-q8_0.control-swap")
        self.assertEqual(K.output_base(K.Settings(vcf="/d/sample.vcf")).name, "sample.carbon-x")
        self.assertEqual(K.model_stem("C:\\Programs\\SeqVerdict\\models\\carbon-x-q8_0.gguf"), "carbon-x-q8_0")
        self.assertEqual(K.model_stem("/x/models/Other-Model.Q4_K_M.GGUF"), "Other-Model.Q4_K_M")
        self.assertEqual(K.model_stem(""), "")
        e = K.Settings(vcf="/d/test10_hg38.vcf", name_suffix=K.model_stem("/p/models/carbon-x-q8_0.gguf"))
        self.assertEqual(K.output_base(e).name, "test10_hg38.carbon-x-q8_0")     # like the Windows files up to 0.4.1


class ProgramFolder(unittest.TestCase):
    def test_paths_and_models(self):
        name = GE.exe_name()
        with tempfile.TemporaryDirectory() as t:
            o = Path(t)
            self.assertEqual(GE.find_paths(o), {"cpu": None, "gpu": None})
            (o / "llama" / "vulkan").mkdir(parents=True)
            (o / "llama" / "vulkan" / name).write_text("")
            self.assertEqual(GE.find_paths(o), {"cpu": None, "gpu": o / "llama" / "vulkan" / name})
            (o / "llama" / "b1-linux" / "x").mkdir(parents=True)
            (o / "llama" / "b1-linux" / "x" / name).write_text("")
            self.assertEqual(GE.find_paths(o)["cpu"], o / "llama" / "b1-linux" / "x" / name)
            (o / "llama" / "cpu").mkdir()
            (o / "llama" / "cpu" / name).write_text("")
            self.assertEqual(GE.find_paths(o)["cpu"], o / "llama" / "cpu" / name)
            (o / "models").mkdir()
            for n in ("carbon-x-q8_0.gguf", "carbon-x-q4_k_m.gguf", "readme.txt"):
                (o / "models" / n).write_text("x")
            self.assertEqual([p.name for p in GE.find_models(o)], ["carbon-x-q4_k_m.gguf", "carbon-x-q8_0.gguf"])

    def test_logo_files(self):
        """0.5.0: logo/seqverdict.ico with 16/24/32/48/256 px (16 and 24 sharpened by hand, so own images)."""
        try:
            from PIL import Image
        except ImportError:
            self.skipTest("Pillow missing")
        def download(name):
            with Image.open(HERE / "logo" / name) as im:
                return im.convert("RGBA")
        with Image.open(HERE / "logo" / "seqverdict.ico") as ico:
            self.assertEqual(sorted(ico.ico.sizes()), [(16, 16), (24, 24), (32, 32), (48, 48), (256, 256)])
            small = {g: ico.ico.getimage((g, g)).convert("RGBA") for g in (16, 24)}
        for g in (16, 24):
            png = download(f"seqverdict-{g}.png")
            self.assertEqual(small[g].tobytes(), png.tobytes())
            scaled = download("seqverdict-256.png").resize((g, g), Image.LANCZOS)
            self.assertNotEqual(scaled.tobytes(), png.tobytes(), "not just a shrunk 256-px image")

    def test_fingerprint_and_memory(self):
        with tempfile.TemporaryDirectory() as t:
            m = Path(t) / "carbon-x-q8_0.gguf"
            m.write_bytes(b"x" * 1000)
            card = [S.Device("Vulkan0", "Card", 4096, 4000)]
            a = GE.fingerprint("b1 (abc)", card, m)
            self.assertEqual(a, GE.fingerprint("b1 (abc)", [S.Device("Vulkan0", "Card", 4096, 100)], m))  # free memory does not matter
            self.assertNotEqual(a, GE.fingerprint("b2 (def)", card, m))
            self.assertNotEqual(a, GE.fingerprint("b1 (abc)", card, m, window=500))     # 0.5.4: new window
            self.assertNotEqual(a, GE.fingerprint("b1 (abc)", [S.Device("Vulkan0", "Card", 8192, 4000)], m))
            m.write_bytes(b"x" * 1001)
            self.assertNotEqual(a, GE.fingerprint("b1 (abc)", card, m))
            m.write_bytes(b"\0")
            with open(m, "r+b") as f:             # 15.8 GB "model" without disk space (sparse file)
                f.truncate(15_755_742_080)
            self.assertIn("tight", GE.memory_warning(m, 16 * 2**30, []))
            self.assertEqual(GE.memory_warning(m, 32 * 2**30, []), "")
            self.assertEqual(GE.memory_warning(m, 16 * 2**30, [S.Device("Vulkan0", "XTX", 24560, 23000)]), "")
            self.assertIn("tight", GE.memory_warning(m, 16 * 2**30, [S.Device("Vulkan0", "iGPU", 24560, 1, True)]))
            self.assertIsNotNone(GE.memory())


class DeviceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.t = Path(self.tmp.name)
        self.model_file = self.t / "carbon-x-q4_k_m.gguf"
        self.model_file.write_bytes(b"fake")
        self.ways = {"cpu": FAKE, "gpu": FAKE}
        self.gpus = [S.Device("Vulkan0", "Test card 4000", 4096, 3800)]

    def tearDown(self):
        self.tmp.cleanup()

    def runner(self, cancel_event=None, phases=None):
        return GE.device_test(self.ways, self.gpus, self.model_file, self.t / "no-genomes", self.t / "logs",
                              cancel_event or threading.Event(),
                              phase=phases.append if phases is not None else (lambda x: None))

    def test_gpu_faster_cpu_cancelled(self):
        phases = []
        with Environment(FAKE_GPU_PAUSE=0.05, FAKE_PAUSE=3, FAKE_USED="Vulkan1",
                      FAKE_DEVICES="Vulkan0: Intel(R) Iris(R) Xe Graphics (32596 MiB, 30000 MiB free);"
                                     "Vulkan1: Test card 4000 (4096 MiB, 3800 MiB free)"):
            t0 = time.monotonic()
            t = self.runner(phases=phases)
            duration = time.monotonic() - t0
        self.assertEqual(t["picked"], "gpu")
        self.assertIsNotNone(t["gpu"]["seconds"])
        self.assertEqual(t["gpu"]["layers"], "41/41")
        self.assertEqual(t["gpu"]["devices"], [["Vulkan1", "Test card 4000"]])      # only the card in use
        self.assertEqual(t["cpu"].get("devices", []), [])
        self.assertIsNone(t["cpu"]["seconds"])
        self.assertLess(t["cpu"]["slower_than_s"], 2)
        self.assertLess(duration, 2.9, "CPU measurement ends as soon as it is slower than the graphics card")
        self.assertTrue(phases[0].startswith("Device test 1/2") and phases[1].startswith("Device test 2/2"))
        self.assertIn("over", GE.test_label(t))
        log = (self.t / "logs" / "device-test-cpu.log").read_text()
        self.assertIn("--device none", log)
        self.assertNotIn("--device", (self.t / "logs" / "device-test-gpu.log").read_text())

    def test_gpu_slower(self):
        with Environment(FAKE_GPU_PAUSE=0.6, FAKE_PAUSE=0.05):
            t = self.runner()
        self.assertEqual(t["picked"], "cpu")
        self.assertLess(t["cpu"]["seconds"], t["gpu"]["seconds"])

    def test_gpu_does_not_start(self):
        with Environment(FAKE_GPU_ERROR="start", FAKE_PAUSE=0.05):
            t = self.runner()
        self.assertEqual(t["picked"], "cpu")
        self.assertIn("ErrorOutOfDeviceMemory", t["gpu"]["err"])
        self.assertIsNotNone(t["cpu"]["seconds"])
        self.assertIn("error", GE.test_label(t))

    def test_cancel(self):
        ab = threading.Event()
        with Environment(FAKE_LOAD_TIME=30):
            threading.Timer(1.0, ab.set).start()
            t0 = time.monotonic()
            with self.assertRaises(K.Cancelled):
                self.runner(cancel_event=ab)
        self.assertLess(time.monotonic() - t0, 10)

    def test_test_variant(self):
        p = GE.sample_prompt(self.t / "no-genomes")
        ref = p.split("\n")[0].removeprefix("Reference: ")
        self.assertEqual(len(ref), 2 * K.WINDOW_DEFAULT + 1)
        if (REAL_GENOMES / "hg38.2bit").is_file():
            p = GE.sample_prompt(REAL_GENOMES)
            ref, alt = (z.split(": ")[1] for z in p.split("\n")[:2])
            w = K.WINDOW_DEFAULT                              # variant at index w (0.5.4: 2000, before 500)
            self.assertEqual(ref[w - 60:w + 61], KRAS_60)
            self.assertEqual(alt[w], "T")
            self.assertEqual(ref[:w], alt[:w])


if __name__ == "__main__":
    unittest.main()
