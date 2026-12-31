#!/usr/bin/env python3
"""
End-to-end live verification of https://lipidcat.github.io/ using headless Chrome CDP
on real external MZmine Q-TOF data (MSV000088283: CARA_C18_neg_quant.csv + CARA_C18_neg.mgf).
Uses pure Python stdlib (socket + hashlib + base64 + struct) for WebSocket CDP — zero extra deps.
"""

import base64
import hashlib
import json
import os
import socket
import struct
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

CASE_DIR = Path(__file__).resolve().parents[1]
CHROME = os.environ.get("CHROME_PATH", r"C:\Program Files\Google\Chrome\Application\chrome.exe")
DATA_DIR = CASE_DIR / "data" / "MSV000088283"
OUT_JSON = CASE_DIR / "results" / "live_webapp_verification.json"


class SimpleCDP:
    """Minimal pure-Python RFC6455 WebSocket client for Chrome DevTools Protocol."""

    def __init__(self, ws_url: str, timeout: float = 60.0):
        assert ws_url.startswith("ws://")
        rest = ws_url[5:]
        host_port, path = rest.split("/", 1)
        path = "/" + path
        host, port_s = host_port.split(":")
        self.sock = socket.create_connection((host, int(port_s)), timeout=timeout)
        key = base64.b64encode(os.urandom(16)).decode("ascii")
        req = (
            f"GET {path} HTTP/1.1\r\n"
            f"Host: {host_port}\r\n"
            f"Upgrade: websocket\r\n"
            f"Connection: Upgrade\r\n"
            f"Sec-WebSocket-Key: {key}\r\n"
            f"Sec-WebSocket-Version: 13\r\n\r\n"
        )
        self.sock.sendall(req.encode("ascii"))
        buf = b""
        while b"\r\n\r\n" not in buf:
            buf += self.sock.recv(4096)
        hdr, extra = buf.split(b"\r\n\r\n", 1)
        assert b"101" in hdr.splitlines()[0], f"WS handshake failed: {hdr}"
        self._buf = bytearray(extra)
        self._id = 0

    def _recv_exact(self, n: int) -> bytes:
        while len(self._buf) < n:
            chunk = self.sock.recv(65536)
            if not chunk:
                raise EOFError("WebSocket closed")
            self._buf.extend(chunk)
        out = bytes(self._buf[:n])
        del self._buf[:n]
        return out

    def _send_text(self, text: str) -> None:
        payload = text.encode("utf-8")
        mask = os.urandom(4)
        header = bytearray([0x81])
        ln = len(payload)
        if ln < 126:
            header.append(0x80 | ln)
        elif ln < 65536:
            header.append(0x80 | 126)
            header.extend(struct.pack("!H", ln))
        else:
            header.append(0x80 | 127)
            header.extend(struct.pack("!Q", ln))
        header.extend(mask)
        masked = bytes(b ^ mask[i & 3] for i, b in enumerate(payload))
        self.sock.sendall(bytes(header) + masked)

    def _recv_msg(self) -> str:
        chunks = []
        while True:
            b0, b1 = self._recv_exact(2)
            fin = (b0 & 0x80) != 0
            opcode = b0 & 0x0F
            masked = (b1 & 0x80) != 0
            ln = b1 & 0x7F
            if ln == 126:
                ln = struct.unpack("!H", self._recv_exact(2))[0]
            elif ln == 127:
                ln = struct.unpack("!Q", self._recv_exact(8))[0]
            mask = self._recv_exact(4) if masked else None
            data = self._recv_exact(ln)
            if mask:
                data = bytes(b ^ mask[i & 3] for i, b in enumerate(data))
            if opcode == 0x8:
                raise EOFError("WS close frame")
            if opcode == 0x9:  # ping -> pong
                continue
            chunks.append(data)
            if fin:
                return b"".join(chunks).decode("utf-8", errors="replace")

    def call(self, method: str, params: dict | None = None) -> dict:
        self._id += 1
        cid = self._id
        self._send_text(json.dumps({"id": cid, "method": method, "params": params or {}}))
        while True:
            msg = json.loads(self._recv_msg())
            if msg.get("id") == cid:
                if "error" in msg:
                    raise RuntimeError(f"CDP error on {method}: {msg['error']}")
                return msg.get("result", {})

    def eval_js(self, expr: str):
        res = self.call("Runtime.evaluate", {"expression": expr, "returnByValue": True, "awaitPromise": True})
        if "exceptionDetails" in res:
            raise RuntimeError(f"JS exception: {res['exceptionDetails']}")
        return res.get("result", {}).get("value")

    def close(self):
        try:
            self.sock.close()
        except Exception:
            pass


def wait_for(fn, timeout=60.0, poll=0.4, desc="condition"):
    t0 = time.time()
    while time.time() - t0 < timeout:
        val = fn()
        if val:
            return val
        time.sleep(poll)
    raise TimeoutError(f"Timed out waiting for {desc}")


def main():
    port = 9229
    with tempfile.TemporaryDirectory() as udir:
        proc = subprocess.Popen(
            [
                CHROME,
                "--headless=new",
                "--disable-gpu",
                "--no-sandbox",
                f"--remote-debugging-port={port}",
                f"--user-data-dir={udir}",
                "about:blank",
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            # Wait for DevTools HTTP endpoint
            targets = wait_for(
                lambda: _try_get_json(f"http://127.0.0.1:{port}/json"),
                timeout=20.0,
                desc="Chrome DevTools",
            )
            page = next(t for t in targets if t.get("type") == "page")
            cdp = SimpleCDP(page["webSocketDebuggerUrl"], timeout=90.0)
            cdp.call("Page.enable")
            cdp.call("DOM.enable")
            cdp.call("Runtime.enable")

            # 1. Open live deployed Web App Screen page
            url = "https://lipidcat.github.io/#/screen"
            print(f"[live-web] Navigating to {url} ...", flush=True)
            cdp.call("Page.navigate", {"url": url})

            # Wait for DB bundle to load & file input to appear
            wait_for(
                lambda: cdp.eval_js("document.querySelector('input[type=file]') !== null"),
                timeout=45.0,
                desc="Lipid CAT DB load & Screen DropZone",
            )
            title = cdp.eval_js("document.title")
            body_head = cdp.eval_js("document.body.innerText.slice(0, 300)")
            print(f"[live-web] Loaded: title={title!r}", flush=True)

            # 2. Upload CARA_C18_neg_quant.csv (6,137 rows, real MZmine table)
            neg_csv = str(DATA_DIR / "CARA_C18_neg_quant.csv")
            neg_mgf = str(DATA_DIR / "CARA_C18_neg.mgf")
            doc = cdp.call("DOM.getDocument", {"depth": -1})
            root_id = doc["root"]["nodeId"]
            inp = cdp.call("DOM.querySelector", {"nodeId": root_id, "selector": "input[type=file]"})
            cdp.call("DOM.setFileInputFiles", {"nodeId": inp["nodeId"], "files": [neg_csv]})
            print(f"[live-web] Uploaded {os.path.basename(neg_csv)}; waiting for table parse...", flush=True)

            wait_for(
                lambda: "6,137" in (cdp.eval_js("document.body.innerText") or "") or "6137" in (cdp.eval_js("document.body.innerText") or ""),
                timeout=45.0,
                desc="table parse (6,137 rows)",
            )
            print("[live-web] Table parsed cleanly (6,137 rows detected)!", flush=True)

            # Switch Polarity to Negative (click button/radio containing 'Negative')
            sw = cdp.eval_js(
                """
                (() => {
                  const btns = [...document.querySelectorAll('button, label, [role=radio]')];
                  const neg = btns.find(b => /^neg(ative)?$/i.test(b.textContent.trim()));
                  if (neg) { neg.click(); return 'clicked:' + neg.textContent.trim(); }
                  return 'not_found';
                })()
                """
            )
            print(f"[live-web] Polarity switch: {sw}", flush=True)

            # Attach paired MGF (CARA_C18_neg.mgf) via second file input
            doc = cdp.call("DOM.getDocument", {"depth": -1})
            inps = cdp.call("DOM.querySelectorAll", {"nodeId": doc["root"]["nodeId"], "selector": "input[type=file]"})
            print(f"[live-web] File inputs available: {len(inps['nodeIds'])}", flush=True)
            # Find the input that accepts .mgf/.msp
            mgf_node = None
            for nid in inps["nodeIds"]:
                attrs = cdp.call("DOM.getAttributes", {"nodeId": nid}).get("attributes", [])
                ad = dict(zip(attrs[0::2], attrs[1::2]))
                if "mgf" in ad.get("accept", "").lower():
                    mgf_node = nid
                    break
            if mgf_node is None:
                mgf_node = inps["nodeIds"][-1]
            cdp.call("DOM.setFileInputFiles", {"nodeId": mgf_node, "files": [neg_mgf]})
            print(f"[live-web] Attached {os.path.basename(neg_mgf)}; waiting for MGF link...", flush=True)

            wait_for(
                lambda: "CARA_C18_neg.mgf" in (cdp.eval_js("document.body.innerText") or ""),
                timeout=45.0,
                desc="MGF spectrum link",
            )
            link_text = cdp.eval_js(
                """
                (() => {
                  const txt = document.body.innerText;
                  const m = txt.match(/CARA_C18_neg\\.mgf[^\\n]*/);
                  return m ? m[0] : txt.slice(0, 600);
                })()
                """
            )
            print(f"[live-web] MGF linked: {link_text}", flush=True)

            # Click the primary Screen button
            clicked = cdp.eval_js(
                """
                (() => {
                  const btns = [...document.querySelectorAll('button')];
                  const run = btns.find(b => /screen/i.test(b.textContent) && !b.disabled && !/screen table/i.test(b.textContent));
                  const alt = btns.find(b => /^screen/i.test(b.textContent.trim()) && !b.disabled);
                  const target = alt || run;
                  if (target) { target.click(); return target.textContent.trim(); }
                  return 'NO_BTN:' + btns.map(b => b.textContent.trim()).join('|');
                })()
                """
            )
            print(f"[live-web] Clicked run button: {clicked}", flush=True)

            # Wait for screening results (look for Remove / Keep & flag / Review / Keep summary)
            wait_for(
                lambda: "Remove" in (cdp.eval_js("document.body.innerText") or "") and "Keep & flag" in (cdp.eval_js("document.body.innerText") or ""),
                timeout=90.0,
                desc="live Web App screening completion",
            )
            time.sleep(1.0)
            result_text = cdp.eval_js("document.body.innerText")

            # Also test Positive mode on CARA_C18_pos_quant.csv + CARA_C18_pos.mgf!
            out = {
                "url": url,
                "dataset": "MSV000088283 (C18 Neg MZmine Quant CSV + MGF, 6,137 features)",
                "polarity_switch": sw,
                "mgf_link_text": link_text,
                "clicked_button": clicked,
                "page_text_excerpt": result_text[:3500],
            }
            OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
            with open(OUT_JSON, "wt", encoding="utf-8") as fh:
                json.dump(out, fh, indent=2)
            print("\n=== LIVE WEB APP RESULT TEXT (first 1800 chars) ===")
            print(result_text[:1800])
            cdp.close()
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except Exception:
                proc.kill()


def _try_get_json(url: str):
    try:
        with urllib.request.urlopen(url, timeout=3) as r:
            return json.loads(r.read().decode("utf-8"))
    except Exception:
        return None


if __name__ == "__main__":
    main()
