#!/usr/bin/env python3
"""Verify recovered source archive, exact mirror and pinned direct gate (no pair replay)."""
import hashlib, json, pathlib, re, subprocess, sys, tempfile, zipfile
def sha(b): return hashlib.sha256(b).hexdigest()
if len(sys.argv)!=4: raise SystemExit("usage: audit.py ORIGINAL.zip MIRROR.json DIRECT.mjs")
z,mirror,gate=map(pathlib.Path,sys.argv[1:])
assert sha(z.read_bytes())=="612db00aed706e072c4dd32fa3c6731468e685a0fdc9923a73c277e260e751c2"
with zipfile.ZipFile(z) as f:
    assert len(f.infolist())==16 and f.testzip() is None
    paths={pathlib.PurePosixPath(x.filename).name:x for x in f.infolist() if not x.is_dir()}
    assert len(paths)==15
    manifest=f.read(paths["SHA256SUMS.txt"]).decode().strip().splitlines()
    assert len(manifest)==14
    for line in manifest:
        h,name=line.split(None,1)
        assert sha(f.read(paths[pathlib.PurePosixPath(name.lstrip("*")).name]))==h
    head=f.read(paths["head_2403.json"])
    assert head==mirror.read_bytes() and sha(head)=="0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203"
    log=f.read(paths["engine_run_2403.log"])
    assert sha(log)=="80c4a73d0d0453fd3c9f57f25120373c7bf4ea2b50defeb3a766754b7a47002c"
    assert b"MPFR-1536" in log and b"7566.21" in log
    profile=json.loads(head)
    assert (profile["N"],profile["F"],profile["threads"])==(2403,1792,4)
g=gate.read_bytes()
# Verify the exact Git blob, not a mutable branch version.
assert hashlib.sha1(b"blob "+str(len(g)).encode()+b"\0"+g).hexdigest()=="0d6ee2ce732f3f19b0d8568b58499d5e554e842b"
with tempfile.TemporaryDirectory() as t:
    f=pathlib.Path(t)/"head.json";f.write_bytes(head)
    for num,den in [(823827,1),(847012311,1024)]:
        out=json.loads(subprocess.check_output(["node",str(gate.resolve()),str(f),sha(head),str(num),str(den)]))
        assert all(x["strict"] for x in out["targets"])
        print(json.dumps(out,sort_keys=True))
