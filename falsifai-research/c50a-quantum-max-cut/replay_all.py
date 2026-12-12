#!/usr/bin/env python3
"""Offline integrity and exact diagnostic replay of immutable author-side artifacts."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

def canonical(data):
    return json.dumps(json.loads(data), sort_keys=True, separators=(",", ":"), allow_nan=False)

def need(ok, message):
    if not ok:
        raise RuntimeError(message)

def blob(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    modes = ap.add_mutually_exclusive_group()
    modes.add_argument("--hash-only", action="store_true")
    modes.add_argument("--js-only", action="store_true")
    args = ap.parse_args()
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / "MANIFEST.json").read_bytes())
    need(manifest["schema"] == "falsifai.qmc-public-replay.v1", "unexpected schema")
    sources = {}
    for entry in manifest["files"]:
        name = entry["path"]
        path = Path(name)
        need(not path.is_absolute() and ".." not in path.parts and name not in sources, f"unsafe or duplicate path: {name}")
        need((root / path).resolve().is_relative_to(root), f"path escapes root: {name}")
        data = (root / path).read_bytes()
        need(len(data) == entry["bytes"] and blob(data) == entry["git_blob_sha1"], f"hash mismatch: {name}")
        sources[name] = data
    print(f"Verified {len(sources)} pinned Git blobs", flush=True)
    if args.hash_only:
        return
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONOPTIMIZE="")
    passed = 0
    with tempfile.TemporaryDirectory(prefix="qmc50-replay-") as tmp:
        work = Path(tmp)
        for name, data in sources.items():
            path = work / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        for step in manifest["replay"]:
            argv = list(step["argv"])
            if args.js_only and argv[0] != "node":
                continue
            need(argv[0] in ("python3", "node") and argv[1] in sources, "unexpected command")
            if argv[0] == "python3":
                argv[0] = sys.executable
            # Delete a generated output before executing, so a silent no-op cannot pass.
            if "file" in step:
                (work / step["file"]).unlink()
            result = subprocess.run(argv, cwd=work, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if "file" in step:
                data = (work / step["file"]).read_bytes()
                need(canonical(data) == canonical(sources[step["file"]]), f"generated result mismatch: {step['file']}")
            elif "stdout" in step:
                need(canonical(result.stdout) == canonical(sources[step["stdout"]]), f"stdout mismatch: {step['stdout']}")
            elif "enclosed" in step:
                lines = [line for line in result.stdout.decode().splitlines() if line.endswith(" enclosed")]
                need(len(lines) == step["enclosed"] and len(set(lines)) == step["enclosed"], "coefficient replay count mismatch")
                expected = [line for line in sources[step["lines_file"]].decode().splitlines() if line.endswith(" enclosed")]
                need(lines == expected, "coefficient replay values/order mismatch")
            else:
                raise RuntimeError("unchecked replay step")
            passed += 1
            print("PASS", " ".join(step["argv"]), flush=True)
    print(f"Replayed {passed} diagnostic commands. No native/kernel or human verification implied.")

if __name__ == "__main__":
    main()
