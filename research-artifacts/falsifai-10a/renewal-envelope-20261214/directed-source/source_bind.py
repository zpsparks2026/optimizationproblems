#!/usr/bin/env python3
"""Bind and extract Du's actual source; no upstream source is redistributed."""
from pathlib import Path
from hashlib import sha1,sha256
import argparse

BLOB='b85b1f21fe63503ed88449bc7b738b61030f18b3'
IV='bc87862a5600ef051ce64cb2c2c5f154fd790ad3832a90820fe96563549846d3'

def main():
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('--output',type=Path,default=Path('iv_excerpt.hpp'));a=p.parse_args()
    b=a.source.read_bytes();g=sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
    if g!=BLOB:raise SystemExit(f'source blob mismatch: {g}')
    iv=b''.join(b.splitlines(keepends=True)[156:182]);h=sha256(iv).hexdigest()
    if h!=IV:raise SystemExit(f'interval source mismatch: {h}')
    a.output.write_bytes(iv);print('bound source:',g,'excerpt SHA256:',h)
if __name__=='__main__':main()
