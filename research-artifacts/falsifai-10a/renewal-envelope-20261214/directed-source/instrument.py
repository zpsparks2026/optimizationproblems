#!/usr/bin/env python3
"""Prepare an instrumented local copy, not a native admission or execution."""
from pathlib import Path
from hashlib import sha1,sha256
import argparse
from source_bind import BLOB


def once(s,old,new,n=1):
    if s.count(old)!=n:raise ValueError(f'expected {n} anchors, got {s.count(old)}: {old}')
    return s.replace(old,new)


def main():
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    b=a.source.read_bytes();g=sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
    if g!=BLOB:raise SystemExit(f'source blob mismatch {g}')
    s=b.decode(); guard=Path(__file__).with_name('profile_guard.hpp').read_text()
    s=once(s,'extern "C" {',guard+'\nextern "C" {')
    s=once(s,'omp_set_num_threads(n_threads);','omp_set_dynamic(0);\n    omp_set_num_threads(n_threads);')
    for msg,team in [('FE_UPWARD unavailable','n_threads'),('FE_UPWARD main thread failed','1'),('FE_UPWARD pair thread failed','n_threads')]:
        needle='hard_require(std::fesetround(FE_UPWARD) == 0 && std::fegetround() == FE_UPWARD, "'+msg+'");'
        s=once(s,needle,needle+'\n        require_upward_profile('+team+');')
    # The output JSON remains the original format. Record the binary/source digest and toolchain externally.
    a.output.write_text(s);print('original blob',g,'instrumented SHA256',sha256(s.encode()).hexdigest())
if __name__=='__main__':main()
