#!/usr/bin/env python3
"""Reproduce only the pinned local bin assignment; never run energy or convolution loops."""
import ast, hashlib, json, math, platform, sys
from pathlib import Path
from fractions import Fraction as F
source=Path(sys.argv[1]).read_bytes()
if hashlib.sha256(source).hexdigest()!='71f754f885638ac27161d0aa3ed574208aa70fb5b811333ff7052d9888162dfb': raise ValueError('source SHA256')
s=source.decode(); tree=ast.parse(s)
# Exactly the source definitions/scalars before P, and the three local-geometry assignments.
kept=[]; geometry=[]
for node in tree.body:
    segment=ast.get_source_segment(s,node) or ''
    if segment.startswith('P=[profiles('):break
    kept.append(node)
for node in tree.body:
    segment=ast.get_source_segment(s,node) or ''
    if segment.startswith(('h=1/128','x=np.arange(-20*1024','idx=np.rint((B[0].l/2')):geometry.append(node)
# Source uses semicolon-separated assignments (separate AST nodes). Explicitly select all needed targets.
want={'h','dx','d','x','B','G','idx','K','dev','rad'}
geometry=[]
for node in tree.body:
    if not isinstance(node,ast.Assign):continue
    names=set()
    for target in node.targets:
        names.update(x.id for x in ast.walk(target) if isinstance(x,ast.Name))
    if names and names<=want:geometry.append(node)
# The only selected x assignment must be the local grid, never an energy loop.
actual=set()
for node in geometry:
    for target in node.targets:actual.update(x.id for x in ast.walk(target) if isinstance(x,ast.Name))
if actual!=want or len(geometry)!=9:raise ValueError(('geometry selection',actual,len(geometry)))
ns={}; exec(compile(ast.Module(body=kept+geometry,type_ignores=[]),str(sys.argv[1]),'exec'),ns)
np=ns['np'];B=ns['B'][0];dev=float(ns['dev']);rad=ns['rad'];K=ns['K']
width=float(np.max(np.nextafter(B.h-B.l,np.inf)))
expected=F(6456246647098369,1152921504606846976)
bound=F(19251854472045918595012036411,3435973836800000000000000000000)
if len(ns['x'])!=40960 or K!=1983 or rad!=24 or F.from_float(dev)!=expected or not F.from_float(dev)<bound:raise ValueError('observed source geometry or bound mismatch')
print(json.dumps(dict(scope='local source geometry only; no energy integration or convolutions',source_sha256=hashlib.sha256(source).hexdigest(),rows=len(ns['x']),K=K,dev=dev,dev_exact=str(F.from_float(dev)),radius=rad,max_B_width=width,original_PROFILE_match=True,python=platform.python_version(),numpy=np.__version__,platform=platform.platform()),indent=2))
