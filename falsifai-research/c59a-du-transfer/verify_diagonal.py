"""Diagonal reserve correction; run after verify_matrix.mjs on the same pinned input.
No upstream certificate bytes redistributed. Python 3 stdlib only.
Usage: python3 verify_diagonal.py /path/to/BidiscBohr/Cert/MainData.lean
"""
import ast
import hashlib
import re
import sys
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest() == "14c8dc685b8cbd5761ccee3fd08596d329bf0c1d"
def arr(name):
    parts = {}
    for k, v in re.findall(r"^def "+name+r"_(\d+) : .*? := (\[[0-9a-fx,\[\] ]*\])$", raw.decode(), re.M):
        assert int(k) not in parts
        parts[int(k)] = ast.literal_eval(v)
    assert sorted(parts) == list(range(len(parts)))
    return [row for k in range(len(parts)) for row in parts[k]]
P,Q = arr("ResPos"),arr("ResNeg")
N=91
assert all(len(A)==N and all(len(row)==N for row in A) for A in (P,Q))
mons=[(a,n-a) for n in range(13) for a in range(n,-1,-1)]
idx={p:i for i,p in enumerate(mons)}
sw=[idx[b,a] for a,b in mons]
j0=[idx.get((a+1,b),N) for a,b in mons]
j1=[idx.get((a,b+1),N) for a,b in mons]
m=[]
for i in range(N):
    assert Q[i][i]==0
    assert all(0<=P[i][j]<2**40 and 0<=Q[i][j]<2**40 and P[i][j]-Q[i][j]==P[j][i]-Q[j][i] for j in range(N))
    m.append(P[i][i]-sum(P[i][j]+Q[i][j] for j in range(N) if j!=i)-(2 if i<3 else 0))
assert min(m)==25195569474
d=[0]*(N+1)
for i in reversed(range(N)):
    d[i]=min(m[i]+d[j0[i]],m[sw[i]]+d[j1[i]])-1
def valid(x):
    return x[N]==0 and all(x[i]==x[sw[i]] and m[i]+x[j0[i]]-x[i]>0 and m[sw[i]]+x[j1[i]]-x[i]>0 for i in range(N))
assert valid(d)
assert d[0]==333104571737
bad=d.copy(); bad[0]+=1
assert not valid(bad)
D=2**62
B=F(4294959058,2**32)-F(2*d[0],D)
assert B==F(2305838253366549159,2305843009213693952)
r0=F(2101,6938); S=10**20
u={n:F(isqrt(n*S*S)+1,S) for n in range(2,61)}
assert all(v*v>n for n,v in u.items())
def U(k):
    r=F(k,10**16); t=r/r0
    return t*B+sum(2*(t**n-t)*u[n]*r0**n for n in range(2,13))+sum(2*u[n]*r**n for n in range(13,61))+2*r**61*(61-60*r)/(1-r)**2
k=3028250531645374
assert F(k,10**16)>r0
assert 1-U(k)>F(4684085505,10**25)
assert U(k+1)>1
assert F(k,10**16)-r0==F(547138901203,17345000000000000000)
print("PASS: diagonal correction",d[0],"budget",B,"radius",F(k,10**16),"positive slack > 4.684085505e-16")
