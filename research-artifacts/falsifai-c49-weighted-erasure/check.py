#!/usr/bin/env python3
"""Exact checker for the 74-slot price refinement. No external dependencies."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from pathlib import Path
from hashlib import sha1
from urllib.request import urlopen
import json, re, sys
URL = 'https://raw.githubusercontent.com/aliuyar1234/sunflower-capacity-49a-lean4/263d484e4b37e59520504aad99ca94003a19a607/Sunflower/Seeds.lean'
BLOB = 'e8d6d2cc60fc540109daffdd7badccfd3ca0802f'
Q, R, T = F(1570736073,10**9), F(1010134083771,10**12), F(813559002599,10**12)
L, B, r = F(50361447,1000), F(7737076,1000), 74

def need(ok, msg):
    if not ok: raise ValueError(msg)

def decode(data,name,n):
    m=re.search(r'def '+name+r' : List ℕ :=\s*\[([0-9,\s]+)\]',data.decode())
    need(m is not None,'column declaration')
    cols=list(map(int,m.group(1).split(',')))
    need(all(0<=c<2**n for c in cols),'column range')
    return [sum(((c>>i)&1)<<j for j,c in enumerate(cols)) for i in range(n)]

def strong(rows,n):
    need(len(set(rows))==len(rows) and all(0<=x<2**n for x in rows),'row shape')
    count=0
    for x,y,z in cwr(sorted(rows),3):
        need(x==z or not (x&y==x&z==y&z),'quiet nonconstant triple')
        count+=1
    return count

def matrix(D,H):
    # Independent direct enumeration of all tile tuples, grouped by zero count.
    links=[[h>>1 for h in H if (h&1)==1-p] for p in range(2)]
    poly=[[[0]*25 for _ in range(2)] for _ in range(2)]
    for d in D:
        a,b,s,e=((d>>i)&1 for i in range(4))
        for x in links[a]:
            for y in links[b]:
                j=24-(d>>4).bit_count()-x.bit_count()-y.bit_count()
                poly[s][1-e][j]+=1
    return poly

def evalmat(poly,t):
    return [[sum(c*t**j for j,c in enumerate(row)) for row in rows] for rows in poly]

def check_mv(M,w,f):
    need(min(w)>0 and max(w)<=2*w[0],'initial vector factor')
    need(all(sum(x*y for x,y in zip(row,w))>=f*w[i] for i,row in enumerate(M)),'subeigenvector')

def verify_price(q,R,t,L,B,r):
    need(1<q<2 and 1<R and 0<t<=1,'signs')
    need(q**24<=R*L,'tile price')
    need(t*t*q**20<=r*r*R,'exact active-slot price')
    need(B>R**(12*r)*F(200001,200000),'strict pattern gain')
    k=2**24; d=24*k+1
    need(k==64*262144 and 262144>200000,'Bernoulli groups')
    need(t*2**64>4*(d+1)*R**(r//2),'finite layer slack')
    return [ (24*r*d-4*d)+1,24*r*d+1 ]

def main(raw):
    need(sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==BLOB,'source blob')
    D,H=decode(raw,'D',27),decode(raw,'H',121)
    orbit={sum(1<<((a*a*i+b)%11) for i in g) for a in range(1,11) for b in range(11) for g in [(0,1,2,3,4,5,6),(0,1,2,3,4,6,7),(0,1,2,6,9)]}
    need(set(H)==orbit,'leaf orbit')
    counts=[strong(D,8),strong(H,11)]
    pairs=0
    for x,y in cwr(H,2):
        need((x&y)>>1,'disjoint traces'); pairs+=1
    poly=matrix(D,H); M=evalmat(poly,F(1)); N=evalmat(poly,T)
    need(M==[[26325,15916],[36300,26325]],'matrix at one')
    check_mv(M,(15916000,24036447),L)
    check_mv(N,(10000000,13550012),B)
    interval=verify_price(Q,R,T,L,B,r)
    controls=0
    for f in [lambda: strong([1,2,4],3),lambda: strong([1,1],3),lambda: verify_price(Q,R,T+F(1,10**6),L,B,r),lambda: verify_price(Q+F(1,10**6),R,T,L,B,r),lambda: check_mv(N,(10000000,13550012),B+1)]:
        try: f()
        except ValueError: controls+=1
    need(controls==5,'corruption controls')
    print(json.dumps(dict(source_blob=BLOB,core_leaf_triples=counts,trace_pairs=pairs,tiles=sum(sum(sum(row) for row in rows) for rows in poly),polynomial=poly,Q=str(Q),R=str(R),T=str(T),L=str(L),B=str(B),slots=r,finite_n_interval=interval,controls_rejected=controls,status='PASS'),indent=2))
if __name__=='__main__':
    main(Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urlopen(URL).read())
