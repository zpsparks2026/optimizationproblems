#!/usr/bin/env python3
"""Exact outward compactification of alternate_standalone.py's verified trace.
This is a downstream certificate, not independent reconstruction of the trace.
Use Python 3 with assertions enabled.
"""
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
if not __debug__: raise SystemExit('assertions required')
PIN='34e2a25427945f1a2653c9eef19b414dec4e3eaf96826562f78a6211b789d16a'
G=10**12

def margins(a,b,c,d,p,q,R,lower):
    k,l=R.numerator,R.denominator
    # Positive means each component of the vector inequality holds strictly.
    m0=l*(a*q+b*p)-G*k*q
    m1=l*(c*q+d*p)-G*k*p
    if lower:
        e0=2*a-G; e1=2*c*q-G*p
    else:
        m0,m1=-m0,-m1
        e0=G-a; e1=G*p-c*q
    return [m0,m1,e0,e1]

def main():
    raw=Path('results.json').read_bytes();assert sha256(raw).hexdigest()==PIN
    data=json.loads(raw);out=[];controls=0
    for row in data['rounds']:
        Q=int(row['scale']);mt=[]
        for j,(M,t) in enumerate(zip(row['matrices'],row['vectors'])):
            L=j==0; M=list(map(int,M)); t=F(t);p,q=t.numerator,t.denominator
            R=F(row['R'] if L else row['U'])
            K=[(x*G+(0 if L else Q-1))//Q for x in M]
            assert all(x>0 for x in K)
            for x,y in zip(M,K):
                if L:assert y*Q<=x*G<(y+1)*Q
                else:assert (y-1)*Q<x*G<=y*Q
            m=margins(*K,p,q,R,L);assert min(m[:2])>0 and min(m[2:])>=0
            bad=[0]*4 if L else [2*k for k in K]
            assert min(margins(*bad,p,q,R,L))<0;controls+=1
            mt.append(dict(kind='lower' if L else 'upper',matrix=K,vector=[p,q],rate=[R.numerator,R.denominator],cross_margins=m))
        out.append(dict(seed=row['seed'],target=row['target'],matrices=mt))
    print(json.dumps(dict(source_sha256=PIN,grid=G,rounds=out,controls=controls,scope='compact exact vector inequalities; not a kernel or native receipt'),indent=2))
if __name__=='__main__':main()
