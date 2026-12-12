#!/usr/bin/env python3
"""Fail-closed tests of the actual, unchanged offline archive Python CLI."""
import hashlib, importlib.util, json, shutil, subprocess, sys, tempfile
from pathlib import Path

root=Path(sys.argv[1]).resolve()
wrapper=Path(sys.argv[2]).resolve()
assert hashlib.sha1(f'blob {wrapper.stat().st_size}\0'.encode()+wrapper.read_bytes()).hexdigest()=='2f120a0053e9e6fdae68cb90286a86f26ed019a9'
spec=importlib.util.spec_from_file_location('replay',wrapper)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
controls=[]
with tempfile.TemporaryDirectory() as d:
    dst=Path(d)/'offline';shutil.copytree(root,dst)
    for name,_,pin in m.SPECS:
        p=dst/name;raw=p.read_bytes();assert m.blob(raw)==pin
        for kind in ('mutation','missing'):
            if kind=='mutation': p.write_bytes(raw+b' ')
            else: p.unlink()
            proc=subprocess.run([sys.executable,str(wrapper),'--offline-dir',str(dst)],capture_output=True,text=True,timeout=30)
            expected='source identity: '+name if kind=='mutation' else 'FileNotFoundError'
            assert proc.returncode!=0 and expected in proc.stderr and not proc.stdout, (kind,name,proc.returncode,proc.stderr)
            controls.append({'path':name,'kind':kind,'exit':proc.returncode})
            p.write_bytes(raw)
    assert all(m.blob((dst/name).read_bytes())==pin for name,_,pin in m.SPECS)
print(json.dumps({'wrapper_blob':'2f120a0053e9e6fdae68cb90286a86f26ed019a9','controls_rejected':len(controls),'controls':controls,'scope':'Actual unchanged Python OS CLI rejects mutated or missing input before Node arithmetic; archived files restored and rehashed.'},indent=2))
