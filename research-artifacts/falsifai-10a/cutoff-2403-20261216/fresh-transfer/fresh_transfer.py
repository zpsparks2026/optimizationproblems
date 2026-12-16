#!/usr/bin/env python3
"""Source-linked conditional transfer only. No upstream material redistributed.
Run --self-test, or --archive ORIGINAL_ZIP [--fresh independently_validated.json].
Fresh numerical validity, source/profile identity, and global tail premises must
be established separately. A successful arithmetic gate is not an attestation.
"""
import argparse, hashlib, json, re
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile

ZIP_SHA = '612db00aed706e072c4dd32fa3c6731468e685a0fdc9923a73c277e260e751c2'
HEAD_SHA = '0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203'
LOG_SHA = '80c4a73d0d0453fd3c9f57f25120373c7bf4ea2b50defeb3a766754b7a47002c'
SOURCE = 'https://github.com/d3lefts/d3lefts/tree/48ea993beb8a38dcec575664af9aea521b6c5704/research/optimization-constants/2026-12-16/10a'
PREVIOUS = 'https://github.com/zpsparks2026/optimizationproblems/tree/8cb2f3f6ce2870e3250128a5e30b7b5adc746c58/research-artifacts/falsifai-10a/cutoff-2403-20261216'
TARGETS = {'original': (Q('1.779666514404009'),Q('1.7796665145')),
           'hybrid': (Q('1.779666511766963'),Q('1.779666512'))}
PI_LO = Q('3.14159265358979323846264')
S = 10**18

def require(c,msg):
    if not c: raise ValueError(msg)

def atan(x,n):
    require(0<x<1 and n%2==0,'atan domain')
    l=sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return l,l+x**(2*n+1)/Q(2*n+1)

def budgets():
    al,au=atan(Q(1,5),64); bl,bu=atan(Q(1,239),64)
    require(PI_LO<16*al-4*bu,'Machin lower')
    return {k:PI_LO/2*(1/u-1/t) for k,(u,t) in TARGETS.items()}

def dy(s):
    m=re.fullmatch(r'(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)',s,re.I)
    require(m is not None,'hex syntax')
    f=m[3] or ''; v=int(m[2]+f,16)*Q(2)**(int(m[4])-4*len(f))
    v=-v if m[1] else v
    require(abs(v)<=Q(2)**1024-Q(2)**971,'binary64 overflow')
    w=abs(v)*2**1074; require(w.denominator==1,'binary64 lattice')
    n=w.numerator; shift=max(0,n.bit_length()-53)
    require(n%(1<<shift)==0,'binary64 significand')
    return v

def pairs(o):
    require(o['N']==2403 and o['F']==1792,'profile cutoffs')
    a=[tuple(map(dy,z)) for z in o['coefficients_hex']]
    require(len(a)==2404 and all(len(z)==2 for z in a),'shape')
    require(all(l<=u and (i%2 or l==u==0) for i,(l,u) in enumerate(a)),'order or parity')
    return a

def width(a): return sum((u-l for l,u in a),Q(0))

def distance(old,fresh):
    require(len(old)==len(fresh),'length')
    return sum((max(Q(0),l-v,w-u) for (l,u),(v,w) in zip(old,fresh)),Q(0))

def overlap(old,fresh):
    return len(old)==len(fresh) and all(max(l,v)<=min(u,w) for (l,u),(v,w) in zip(old,fresh))

def up_units(n):
    require(n>=0,'negative units')
    k=max(0,n.bit_length()-53); m=1<<k
    return (n+m-1)//m*m

def upward_sum(a):
    scale=2**1074; s=0
    for l,u in a[1::2]:
        w=(u-l)*scale; require(w.denominator==1,'width lattice')
        s=up_units(s+up_units(w.numerator))
    return Q(s,scale)

def parse_json(raw):
    def obj(items):
        d={}
        for k,v in items:
            require(k not in d,'duplicate JSON key');d[k]=v
        return d
    def bad(x): raise ValueError('nonfinite JSON '+x)
    return json.loads(raw,parse_float=Decimal,parse_constant=bad,object_pairs_hook=obj)

def printed_up(value,printed):
    """One decimal display unit for a positive outward-printed diagnostic."""
    d=Decimal(str(printed)); unit=Q(10)**d.as_tuple().exponent
    return Q(d)-unit<value<=Q(d)

def read_archive(path):
    raw=Path(path).read_bytes();require(hashlib.sha256(raw).hexdigest()==ZIP_SHA,'archive SHA256')
    with ZipFile(path) as z:
        files=[n for n in z.namelist() if not n.endswith('/')];m={Path(n).name:n for n in files}
        require(len(m)==len(files) and z.testzip() is None,'archive names or CRC')
        head=z.read(m['head_2403.json']); log=z.read(m['engine_run_2403.log'])
        require(hashlib.sha256(head).hexdigest()==HEAD_SHA,'head SHA256')
        require(hashlib.sha256(log).hexdigest()==LOG_SHA,'log SHA256')
    o=parse_json(head); a=pairs(o); s=upward_sum(a)
    text=log.decode('ascii'); require('MPFR-1536 + FE_UPWARD, 4 threads, libmpfr=4.2.1' in text,'reported engine profile')
    require(o['threads']==4 and o['engine']=='C++20_MPFR1024_FE_UPWARD_FROM_SCRATCH','metadata')
    fields=re.search(r'sum_widths=([^,]+), ([\d.]+)s, total=([\d.]+)s\)',text)
    require(fields is not None and printed_up(s,fields[1]),'log width display')
    require(printed_up(s,o['sum_coeff_widths']),'JSON width display')
    require(Q(Decimal(fields[3]))==Q(o['wall_seconds']),'reported time')
    return a,{'exact_width_ceil_1e18':ceil(width(a)*S),'upward_width_ceil_1e18':ceil(s*S),'reported_precision':1536,'historical_runtime_attested':False}

def ceil(x): return -((-x.numerator)//x.denominator)

def tests():
    B=budgets(); require(int(B['original']*S)==47607254 and int(B['hybrid']*S)==115575957,'budget regression')
    reported=Q(101675028,S);require(B['original']<reported<B['hybrid'],'width screen')
    from itertools import product
    trials=0
    for l,u,v,w in product(range(-3,4),repeat=4):
        if l>u or v>w:continue
        old=[(Q(l),Q(u))];fresh=[(Q(v),Q(w))];e=distance(old,fresh)
        for x in (Q(v),Q(w),(Q(v)+w)/2):
            require(abs(x-min(max(x,l),u))<=e,'projection distance');trials+=1
        if overlap(old,fresh):require(e<=width(fresh),'overlap transfer')
    for v in B.values():
        lo=Q(int(v*S),S);hi=lo+Q(1,S)
        require(lo<v<hi,'strict budget boundary')
    # Pointwise distance can be smaller than width, even if the original is wide.
    require(distance([(Q(0),Q(10))],[(Q(2),Q(8))])==0,'containment')
    require(distance([(Q(0),Q(1))],[(Q(2),Q(3))])==2,'disjoint')
    require(not overlap([(Q(0),Q(1))],[(Q(2),Q(3))]),'reject overlap only')
    rejected=0
    for bad in ('0x1p+1024','0x1p-1075','0x1.00000000000001p+0','nan'):
        try:dy(bad)
        except ValueError:rejected+=1
        else:raise ValueError('bad hex accepted')
    require(dy('0x0.0000000000001p-1022')==Q(2)**-1074,'min subnormal')
    require(printed_up(Q('1.0167502774890225893294835e-10'),'1.01676e-10'),'JSON printed up')
    require(printed_up(Q('1.0167502774890225893294835e-10'),'1.017e-10'),'log printed up')
    require(not printed_up(Q('1.0167502774890225893294835e-10'),'1.0167e-10'),'downward print rejected')
    return {'projection_cases':trials,'bad_hex_rejected':rejected,'strict_budget_floor_1e18':{k:int(v*S) for k,v in B.items()},'reported_old_width_screen_only':{'width_ceil_1e18':101675028,'original':False,'hybrid':True},'scope':'synthetic exact tests, no fresh physical execution'}

def main():
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--archive');p.add_argument('--fresh');args=p.parse_args()
    require(args.self_test or args.archive,'choose mode');require(not args.fresh or args.archive,'fresh needs archive')
    out=tests() if args.self_test else {}
    if args.archive:
        old,meta=read_archive(args.archive);out['archive']=meta
        if args.fresh:
            fresh=pairs(parse_json(Path(args.fresh).read_bytes()));e=distance(old,fresh);w=width(fresh);ov=overlap(old,fresh)
            if ov:require(e<=w,'overlap theorem')
            out['fresh']={'overlap':ov,'width_ceil_1e18':ceil(w*S),'projection_distance_ceil_1e18':ceil(e*S),'conditional_arithmetic_pass':{k:e<v for k,v in budgets().items()},'requires_independent_physical_and_tail_validity':True}
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
