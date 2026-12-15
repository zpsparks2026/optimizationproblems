#!/usr/bin/env python3
"""Exact source-bound record coefficients, independent modular replay and fixed-point transfer comparisons.
Usage: python3 verify_record_poly.py alternate_standalone.py gu_results.json coefficients.json
No original source rows or third-party table included."""
import ast, hashlib, json, sys
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path
assert __debug__
source, trace, coeff=map(Path,sys.argv[1:4]); data=source.read_bytes(); raw=trace.read_bytes()
assert hashlib.sha256(data).hexdigest()=='ab5b197715bed54ed58ad65565af1e43a4c905fbb43eadd89638ea6673e17cb0'
assert hashlib.sha256(raw).hexdigest()=='b58b84815b1a42aa59c81d9e80e8f660f5a00b239b151deb142dbb6bc65f98bc'
rows=next(ast.literal_eval(n.value) for n in ast.parse(data).body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ROWS' for t in n.targets))
J=json.loads(coeff.read_text()); C=J['cells']; assert len(C)==4 and J['radix_bits']==192
assert int(J['coefficient_bound'])==54**28<2**192
P=[[list(map(int,c[k])) for c in C] for k in ('admitted','unrestricted')]
assert all(len(a)==139 and min(a)>=0 and sum(a)<=54**28 for group in P for a in group)
assert all(0<=a<=b for p,q in zip(*P) for a,b in zip(p,q))
assert [(c['in'],c['out']) for c in C]==[(0,0),(0,1),(1,0),(1,1)]

def bit(r,k): return (r>>k)&1
# Independent backward modular DP: retain score states and use one special absorbing key None.
def backward(s,t,x,mod,admitted,scalar=True):
 total=0
 for root in (0,1):
  d=[{},{}];d[root][(0,0)]=1
  for j in range(27,-1,-1):
   nxt=[defaultdict(int),defaultdict(int)]
   for r in rows:
    if j==14 and bit(r,2)!=s or j==27 and 1-bit(r,5)!=t: continue
    i,k=bit(r,0),1-bit(r,1); h=1-bit(r,4)
    p=3*(i+k)-2;q=abs(i-k)-2*h*(i+k-1);delta=i-k
    a,b,g1,g2=(i,k,4*p-2*delta,3*q-4*delta) if j<14 else (1-k,1-i,3*q,4*p)
    m=sum(bit(r,e) for e in (2,3,5,6,7) if (j,e) not in ((14,2),(27,5)))
    w=((2-bit(r,4)) if scalar else 1)*pow(x,m,mod)%mod
    for v,n in d[b].items():
     v2=None if r==236 or v is None or not admitted else (v[0]+g1,v[1]+g2)
     nxt[a][v2]=(nxt[a][v2]+w*n)%mod
   d=nxt
  total+=sum(v for k,v in d[root].items() if k is None or k[0]>=1+root and k[1]>=2-root)
 return total%mod

def ev(poly,x,p):return sum(c*pow(x,m,p) for m,c in enumerate(poly))%p
mod_checks=0
for g,admitted in enumerate((True,False)):
 for i,(s,t) in enumerate(((0,0),(0,1),(1,0),(1,1))):
  for x,p in ((3,1000000007),(37,1000000009)):
   assert ev(P[g][i],x,p)==backward(s,t,x,p,admitted);mod_checks+=1
# A normalized true entry is sum c_m (X/f^7)^m ((64+Y)/f^7)^(138-m)/f^28.
# Use fixed denominator 2^96 for each factor and exact integers for all comparisons.
Q=2**96; f=F(5573,2500); tilt=F(100001,100000)
def edge_interval(poly,X,Y):
 a=X/f**7;b=(64+Y)/f**7;c=1/f
 def floor(z):return z.numerator*Q//z.denominator
 u,v,w=map(floor,(a,b,c));assert min(u,v,w)>0
 # lower and upper integer numerators have common denominator Q^166
 def num(u,v,w):
  up=[u**i for i in range(139)];vp=[v**i for i in range(139)]
  return w**28*sum(co*up[m]*vp[138-m] for m,co in enumerate(poly))
 return num(u,v,w),num(u+1,v+1,w+1),Q**166
checks=[]
for r in json.loads(raw)['rounds']:
 s,v,p,q=[F(x)*F(r['price_shrink']) for x in r['prices']];X=(48+2*(12+44*s)*v)*p;Y=128*q
 n=0; positive=[]
 for i,(a,b) in enumerate(((X,Y),(X*tilt**-718,Y*tilt**9),(X*tilt**6,Y*tilt**-137))):
  for cell in range(4):
   lo,hi,d=edge_interval(P[0 if i==0 else 1][cell],a,b)
   old=int(r['matrices'][i][cell]);sc=int(r['scale'])
   assert lo<=hi
   gap=lo*sc-old*d if i==0 else old*d-hi*sc
   assert gap>0,(r['target'],i,cell)
   positive.append(gap.bit_length());n+=1
 checks.append(dict(target=r['target'],strict_entry_comparisons=n,min_integer_gap_bits=min(positive)))
# Explicit in-cone record coefficient for n=1 and n=2, from coefficient convolution.
def conv(a,b):
 out=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out
K=P[0]; p1=K[0]; p2=[x+y for x,y in zip(conv(K[0],K[0]),conv(K[1],K[2]))]
small=[]
for n,cs in ((1,p1),(2,p2)):
 N=138*n; total=inside=0; records=0
 for A,c in enumerate(cs):
  if not c:continue
  for B in range(N-A+1):
   z=c*comb(N-A,B)*64**(N-A-B)
   total+=z
   if 9*B<=718*A and 6*A<=137*B:
    inside+=z;records+=1
 assert total==sum(c*65**(N-A) for A,c in enumerate(cs))
 assert 0<inside<total
 small.append(dict(macros=n,record_count=str(total),in_cone_record_count=str(inside),nonzero_in_cone_count_pairs=records))
# Verify rejection of reversed ports, removed admission, omitted scalar multiplicity and wrong normalization.
assert ev(P[0][1],3,1000000007)!=ev(P[0][2],3,1000000007)
assert ev(P[0][0],3,1000000007)!=ev(P[1][0],3,1000000007)
assert ev(P[0][0],3,1000000007)!=backward(0,0,3,1000000007,True,False)
# Exact interval test at integer X=Y=1: the wrong scalar exponent shifts by f or 1/f.
lo,hi,d=edge_interval(P[0][0],F(1),F(1))
assert lo*f>hi and hi/f<lo
print(json.dumps(dict(scope='ordinary exact coefficient count and transfer binding, not a full capacity theorem or native receipt',source_sha256=hashlib.sha256(data).hexdigest(),trace_sha256=hashlib.sha256(raw).hexdigest(),coefficient_sha256=hashlib.sha256(coeff.read_bytes()).hexdigest(),modular_independent_checks=mod_checks,strict_transfer_comparisons=checks,small_cone_counts=small,controls=['port swap','admission removed','scalar multiplicity removed','scalar normalization exponent shifted']),indent=2))
