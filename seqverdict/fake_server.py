#!/usr/bin/env python3
"""Fake llama-server for the tests of SeqVerdict (no model).

Endpoints like llama-server: GET /health, /props, /v1/models; POST /v1/chat/completions (with logprobs).
Verdict deterministic from the sequences: indel -> pathogenic, otherwise from a hash (P between 0.05 and 0.95).
Control for tests: POST /_mode {"answer": normal|markdown|likely|unclear|empty|newline_first,
  "logprobs": normal|none|without_classes, "status": 500, "count_n": 2, "pause": 0.5}; GET /_requests (transcript).
Call like llama-server: python fake_server.py --host 127.0.0.1 --port 8099 -m file.gguf [further ones are ignored]
Environment: FAKE_LOAD_TIME=seconds (for that long /health = 503), FAKE_PAUSE=seconds per answer (start value for
  "pause", e.g. for the GUI smoke test), FAKE_ANSWER=start value for "answer" (e.g. unclear for the watcher).
Forms standard/free, position and marked (seqverdict_core.PROMPTS); if the request ends with an
  assistant message (answer start "<answer>"), only verdict + "</answer>" comes.
Graphics card (S3): FAKE_DEVICES="Vulkan0: Test card (4096 MiB, 3800 MiB free)" (several with ";") is the output
  of --list-devices (else "(none)"). Without "--device none" on the command line the server counts as graphics card:
  FAKE_GPU_PAUSE=seconds per answer (instead of FAKE_PAUSE), FAKE_GPU_ERROR=start (code 1 on loading) or
  =N (process ends at the N-th request, like a driver crash); log line "offloaded 41/41 layers to GPU".
  Used devices (0.4.0): per device from FAKE_DEVICES one line "llama_prepare_model_devices: using device …" like
  b12774; FAKE_USED="Vulkan1" (comma list) limits them (listed but unused like the Iris Xe).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


def verdict_for(ref: str, alt: str):
    if len(ref) != len(alt):
        return "pathogenic", 0.9
    h = int(hashlib.sha256(f"{ref}|{alt}".encode()).hexdigest()[:8], 16)
    p = 0.05 + 0.9 * (h % 1000) / 999
    return ("pathogenic" if p >= 0.5 else "benign"), p


def _entry(tok, top):
    top = sorted(top, key=lambda x: -x[1])
    return {"id": 0, "token": tok, "logprob": next((lp for t, lp in top if t == tok), -0.01),
            "bytes": list(tok.encode()), "top_logprobs": [{"id": 0, "token": t, "logprob": lp,
                                                           "bytes": list(t.encode())} for t, lp in top]}


def sequences(prompt: str) -> tuple:
    """(reference, variant) from the request text of the forms standard/free, position and marked (seqverdict_core.PROMPTS)."""
    m = re.search(r"Reference: ([A-Z]*)\nVariant: ([A-Z]*)", prompt)
    if m:
        return m.groups()
    m = re.search(r"position (\d+) in the reference sequence.*?reference allele ([A-Z]+) is changed to the alternate "
                  r"allele ([A-Z]+)\..*?Reference DNA sequence:\n\n([A-Z]+)", prompt, re.S)
    if m:
        pos, r, a, ref = int(m.group(1)), m.group(2), m.group(3), m.group(4)
        return ref, ref[:pos - 1] + a + ref[pos - 1 + len(r):]
    m = re.search(r"Reference DNA sequence:\n\n(?:<dna>)?([A-Z]*)(?:</dna>)?\[([A-Z]+)>([A-Z]+)\]"
                  r"(?:<dna>)?([A-Z]*)", prompt)
    if m:
        li, r, a, re_ = m.groups()
        return li + r + re_, li + a + re_
    return "", ""


def build_answer(prompt: str, body: dict, run_mode: dict):
    ref, alt = sequences(prompt)
    # Last message from the assistant (form P/M starts with "<answer>"): llama-server continues it, Carbon-X
    # then writes the verdict, closes the tag and stops.
    resume = ((body.get("messages") or [{}])[-1] or {}).get("role") == "assistant"
    word, p = verdict_for(ref, alt)
    kind = run_mode.get("answer", "normal")
    piece = ["Path", "ogenic"] if word == "pathogenic" else ["Ben", "ign"]
    other = "Ben" if word == "pathogenic" else "Path"
    p_w = p if word == "pathogenic" else 1 - p
    classes = [(piece[0], math.log(p_w * 0.98)), (other, math.log((1 - p_w) * 0.98)), ("Un", math.log(0.02))]
    reas = f"Mock reasoning: reference {len(ref)} bp, variant {len(alt)} bp."
    if kind == "markdown":
        toks = [("**", [("**", math.log(0.9))] + [(t, lp + math.log(0.1)) for t, lp in classes])] + \
               [(piece[0], classes), (piece[1], []), ("**", [])]
    elif kind == "likely":
        toks = [("Likely", [("Likely", math.log(0.7))] + [(t, lp + math.log(0.3)) for t, lp in classes]),
                (" " + piece[0].lower(), [(" " + t.lower(), lp) for t, lp in classes]), (piece[1], [])]
    elif kind == "unclear":
        toks = [("Uncertain", [("Uncertain", -0.1), ("Path", -3.0), ("Ben", -3.5)])]
    elif kind == "empty":
        toks = []
    elif kind == "newline_first":
        toks = [("\n", [("\n", -0.05)]), (piece[0], classes), (piece[1], [])]
    else:
        toks = [(piece[0], classes), (piece[1], [])]
    if resume:
        toks += [("</answer>", [])]
    else:
        toks += [("\n", [])] + [(" " + w if i else w, []) for i, w in enumerate(reas.split(" "))]
    stop = body.get("stop") or []
    max_t = int(body.get("max_tokens") or 10**6)
    out_dir, finish = [], "stop"
    for t, top in toks:
        if any(s in t for s in stop) and out_dir:
            break
        if any(s in t for s in stop) and not out_dir:
            break                        # like llama-server: stop right at the beginning -> empty text
        if len(out_dir) >= max_t:
            finish = "length"
            break
        out_dir.append((t, top))
    text = "".join(t for t, _ in out_dir)
    ch = {"index": 0, "finish_reason": finish, "message": {"role": "assistant", "content": text}}
    lpm = run_mode.get("logprobs", "normal")
    if body.get("logprobs") and lpm != "none":
        content_value = []
        for t, top in out_dir:
            if lpm == "without_classes":
                top = [(x, lp) for x, lp in top if not re.match(r"(?i)\s*(p|pa|path|b|be|ben)", x)] or [(t, -0.01)]
            content_value.append(_entry(t, (top or [(t, -0.01)])[: int(body.get("top_logprobs") or 0) or 1]))
        ch["logprobs"] = {"content": content_value}
    n_prompt = len(prompt) // 4
    return {"id": "fake", "object": "chat.completion", "model": "fake", "choices": [ch],
            "usage": {"prompt_tokens": n_prompt, "completion_tokens": len(out_dir), "total_tokens": n_prompt + len(out_dir)}}


class State:
    def __init__(self, model_file, gpu=False):
        self.model_file, self.run_mode, self.requests, self.gpu = model_file, {}, [], gpu
        pause = os.environ.get("FAKE_GPU_PAUSE" if gpu else "FAKE_PAUSE")
        if pause:
            self.run_mode = {"pause": float(pause)}
        if os.environ.get("FAKE_ANSWER"):
            self.run_mode["answer"] = os.environ["FAKE_ANSWER"]
        err = os.environ.get("FAKE_GPU_ERROR", "") if gpu else ""
        self.crash_at = int(err) if err.isdigit() else 0
        self.lock = threading.Lock()
        self.ready_from = time.monotonic() + float(os.environ.get("FAKE_LOAD_TIME", "0") or 0)


def handler_for(z: State):
    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def _json(self, code, d):
            payload = json.dumps(d).encode()
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        def do_GET(self):
            if self.path == "/health":
                if time.monotonic() < z.ready_from:
                    return self._json(503, {"error": {"code": 503, "message": "Loading model"}})
                return self._json(200, {"status": "ok"})
            if self.path == "/props":
                return self._json(200, {"model_path": z.model_file, "build_info": "b0-fake",
                                        "default_generation_settings": {"n_ctx": 8192}})
            if self.path == "/v1/models":
                return self._json(200, {"object": "list", "data": [{"id": os.path.basename(z.model_file)}]})
            if self.path == "/_requests":
                with z.lock:
                    return self._json(200, z.requests)
            self._json(404, {"error": "unknown"})

        def do_POST(self):
            length = int(self.headers.get("Content-Length") or 0)
            try:
                body = json.loads(self.rfile.read(length) or b"{}")
            except ValueError:
                return self._json(400, {"error": "no JSON"})
            if self.path == "/_mode":
                with z.lock:
                    z.run_mode = body
                    z.requests.clear()
                return self._json(200, {"ok": True})
            if self.path != "/v1/chat/completions":
                return self._json(404, {"error": "unknown"})
            with z.lock:
                z.requests.append(body)
                if z.crash_at and len(z.requests) >= z.crash_at:
                    print("ggml_vulkan: Device lost (fake crash)", flush=True)
                    os._exit(134)
                run_mode = dict(z.run_mode)
                status = run_mode.get("status")
                if status and run_mode.get("count_n", 1) > 0:
                    z.run_mode["count_n"] = run_mode.get("count_n", 1) - 1
                else:
                    status = None
            if run_mode.get("pause"):
                time.sleep(float(run_mode["pause"]))
            if status:
                return self._json(int(status), {"error": {"code": int(status), "message": "fake error"}})
            prompt = "".join(m.get("content", "") for m in body.get("messages", []) if m.get("role") == "user")
            self._json(200, build_answer(prompt, body, run_mode))
    return H


def start_server(host="127.0.0.1", port=0, model_file="fake/carbon-x-q8_0.gguf"):
    """For tests in the same process: (server, url)."""
    z = State(model_file)
    srv = ThreadingHTTPServer((host, port), handler_for(z))
    srv.daemon_threads = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://{host}:{srv.server_address[1]}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8099)
    ap.add_argument("-m", "--model", default="fake/carbon-x-q8_0.gguf")
    ap.add_argument("--version", action="store_true")
    ap.add_argument("--list-devices", action="store_true")
    ap.add_argument("--device", default="")
    a, _remainder = ap.parse_known_args()
    if a.version:
        print("version: 0.0.0-fake (build 1, commit abc1234)")
        return
    if a.list_devices:
        devices = [g.strip() for g in os.environ.get("FAKE_DEVICES", "").split(";") if g.strip()]
        print("Available devices:\n" + ("\n".join("  " + g for g in devices) if devices else "  (none)"))
        return
    gpu = a.device != "none"
    if gpu and os.environ.get("FAKE_GPU_ERROR") == "start":
        print("ggml_vulkan: vk::Device::createBuffer: ErrorOutOfDeviceMemory (fake error)", flush=True)
        raise SystemExit(1)
    if gpu:
        used = [x.strip() for x in os.environ.get("FAKE_USED", "").split(",") if x.strip()]
        for g in os.environ.get("FAKE_DEVICES", "").split(";"):
            m = re.match(r"\s*(\S+): (.*) \((\d+) MiB, (\d+) MiB free\)", g)
            if m and (not used or m.group(1) in used):
                print(f"0.01.508.729 I llama_prepare_model_devices: using device {m.group(1)} ({m.group(2)}) "
                      f"(0000:03:00.0) - {m.group(4)} MiB free", flush=True)
        print("load_tensors: offloaded 41/41 layers to GPU", flush=True)
    z = State(a.model, gpu=gpu)
    srv = ThreadingHTTPServer((a.host, a.port), handler_for(z))
    srv.daemon_threads = True
    print(f"Fake llama-server on http://{a.host}:{a.port}", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
