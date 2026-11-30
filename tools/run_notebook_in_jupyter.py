"""Run a notebook on a kernel of an already open JupyterLab server, and leave the session alive.

Development helper, not part of the pipeline. It lets an assistant (or a script) execute
notebooks/results.ipynb in the user's own JupyterLab, so that when the user opens the notebook it is
attached to the same kernel with every variable in memory.

How it works:
1. finds a running Jupyter server through ~/Library/Jupyter/runtime (macOS) or
   ~/.local/share/jupyter/runtime (Linux), and its root directory; the notebook must be inside it
   (start JupyterLab from the repository folder or a parent of it);
2. opens (or reuses) a session for the notebook with the requested kernel, restarting it so that
   execution counts start at 1;
3. sends each code cell as an execute_request over the kernel's websocket and collects the outputs;
4. saves the notebook with its outputs through the server's contents API.

If no server is running, run the notebook locally instead:
    .venv/bin/python -c "import nbformat; from nbclient import NotebookClient; nb = nbformat.read('notebooks/results.ipynb', 4); NotebookClient(nb, kernel_name='feng2021', record_timing=False, resources={'metadata': {'path': 'notebooks'}}).execute(); nbformat.write(nb, 'notebooks/results.ipynb')"
(record_timing=False keeps per-cell timestamps out of the committed file).

Usage:  python tools/run_notebook_in_jupyter.py notebooks/results.ipynb [--kernel feng2021]
"""

import argparse
import asyncio
import datetime
import glob
import json
import os
import urllib.request
import uuid
from pathlib import Path

import nbformat
from tornado.websocket import websocket_connect


def find_server() -> dict:
    files = glob.glob(os.path.expanduser("~/Library/Jupyter/runtime/jpserver-*.json")) + \
        glob.glob(os.path.expanduser("~/.local/share/jupyter/runtime/jpserver-*.json"))
    for f in sorted(files, key=os.path.getmtime, reverse=True):
        info = json.load(open(f))
        try:
            urllib.request.urlopen(urllib.request.Request(f"{info['url'].rstrip('/')}/api/status",
                                                          headers={"Authorization": f"token {info.get('token', '')}"}), timeout=3)
            return info
        except Exception:
            continue
    raise SystemExit("No running Jupyter server found. Start JupyterLab from the repository folder, or run the notebook locally (see the docstring).")


class Server:
    def __init__(self, info: dict):
        self.base = info["url"].rstrip("/")
        self.token = info.get("token", "")
        self.headers = {"Authorization": f"token {self.token}", "Content-Type": "application/json"}

    def api(self, method: str, path: str, body=None):
        data = json.dumps(body).encode() if body is not None else None
        r = urllib.request.urlopen(urllib.request.Request(f"{self.base}{path}", data=data, headers=self.headers, method=method), timeout=60)
        text = r.read()
        return json.loads(text) if text else None


def execute_request(session: str, code: str) -> dict:
    return {"header": {"msg_id": uuid.uuid4().hex, "username": "runner", "session": session, "msg_type": "execute_request",
                       "version": "5.3", "date": datetime.datetime.now(datetime.UTC).isoformat()},
            "parent_header": {}, "metadata": {}, "channel": "shell",
            "content": {"code": code, "silent": False, "store_history": True, "user_expressions": {},
                        "allow_stdin": False, "stop_on_error": True}}


async def run(notebook: Path, kernel: str) -> None:
    info = find_server()
    server = Server(info)
    root = Path(info.get("root_dir") or info.get("notebook_dir")).resolve()
    try:
        rel = notebook.resolve().relative_to(root).as_posix()
    except ValueError:
        raise SystemExit(f"{notebook} is outside the server's root {root}. Start JupyterLab from the repository folder.")
    nb = nbformat.from_dict(server.api("GET", f"/api/contents/{rel}?content=1")["content"])

    sessions = [s for s in server.api("GET", "/api/sessions") if s["path"] == rel]
    for old in [s for s in sessions if s["kernel"]["name"] != kernel]:
        server.api("DELETE", f"/api/sessions/{old['id']}")
    sessions = [s for s in sessions if s["kernel"]["name"] == kernel]
    if sessions:
        s = sessions[0]
        server.api("POST", f"/api/kernels/{s['kernel']['id']}/restart", {})
        await asyncio.sleep(3)
    else:
        s = server.api("POST", "/api/sessions", {"path": rel, "type": "notebook", "name": notebook.name, "kernel": {"name": kernel}})
    kid = s["kernel"]["id"]
    print(f"session {s['id'][:8]} on kernel {kernel} ({server.base})", flush=True)

    ws = await websocket_connect(f"{server.base.replace('http', 'ws')}/api/kernels/{kid}/channels?session_id={uuid.uuid4().hex}&token={server.token}",
                                 max_message_size=200 * 1024 * 1024)
    n = 0
    for cell in nb.cells:
        if cell.cell_type != "code":
            continue
        n += 1
        msg = execute_request(uuid.uuid4().hex, cell.source)
        await ws.write_message(json.dumps(msg))
        outputs, count, error, replied, idle = [], None, None, False, False
        while not (replied and idle):           # execute_reply (shell) and idle (iopub) arrive in any order
            r = json.loads(await ws.read_message())
            if r.get("parent_header", {}).get("msg_id") != msg["header"]["msg_id"]:
                continue
            kind, c = r["msg_type"], r["content"]
            if kind == "stream":
                outputs.append(nbformat.v4.new_output("stream", name=c["name"], text=c["text"]))
            elif kind == "display_data":
                outputs.append(nbformat.v4.new_output("display_data", data=c["data"], metadata=c.get("metadata", {})))
            elif kind == "execute_result":
                outputs.append(nbformat.v4.new_output("execute_result", data=c["data"], metadata=c.get("metadata", {}),
                                                      execution_count=c["execution_count"]))
            elif kind == "error":
                error = c
                outputs.append(nbformat.v4.new_output("error", ename=c["ename"], evalue=c["evalue"], traceback=c["traceback"]))
            elif kind == "execute_reply":
                count, replied = c.get("execution_count"), True
            elif kind == "status" and c["execution_state"] == "idle":
                idle = True
        cell.outputs, cell.execution_count = outputs, count
        print(f"  cell {n} [{count}]: {', '.join(o.output_type for o in outputs) or 'no output'}", flush=True)
        if error:
            print(f"  ERROR {error['ename']}: {error['evalue']}")
            break
    ws.close()
    server.api("PUT", f"/api/contents/{rel}", {"type": "notebook", "format": "json", "content": nb})
    print("saved with outputs; the session stays open")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("notebook", type=Path)
    ap.add_argument("--kernel", default="feng2021")
    a = ap.parse_args()
    asyncio.run(run(a.notebook, a.kernel))
