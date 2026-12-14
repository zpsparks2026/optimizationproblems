#!/usr/bin/env python3
"""Bridge the already frozen Gu-rate targets to the elementary binary cap.
No external source table is included. The finite simultaneous node-law proof
and Lu geometry remain the mathematical inputs. Recompute only the old
binary-seed stage; read the two frozen Gu matrix certificates by pinned digest.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import alternate_standalone as alt

assert __debug__
BASE=Path(__file__).resolve().parent
EXPECTED={
 'alternate_standalone.py':'ab5b197715bed54ed58ad65565af1e43a4c905fbb43eadd89638ea6673e17cb0',
 'old_results.json':'34e2a25427945f1a2653c9eef19b414dec4e3eaf96826562f78a6211b789d16a',
 'frontier_check.py':'a5d5660f23058017eb1e2a09670bb08b38046e567c734e070a5b690a353f55f6',
 'gu_results.json':'b58b84815b1a42aa59c81d9e80e8f660f5a00b239b151deb142dbb6bc65f98bc',
}
for name,digest in EXPECTED.items():
    assert sha256((BASE/name).read_bytes()).hexdigest()==digest, name
old=json.loads((BASE/'old_results.json').read_text())['rounds'][0]
gu=json.loads((BASE/'gu_results.json').read_text())['rounds']
eta,B=F(10661655,33554432),F(320731,10**6)
assert eta>alt.ETA>0 and B>alt.B>0
assert min((144,182,183,252,641))>=131
assert alt.D==131072 and alt.DIM==994 and alt.Q==(2**48)**28
assert F(old['seed'])==2 and F(old['target'])==F('2.2293447')
assert F(gu[0]['seed'])<F(old['target'])
assert F(gu[1]['seed'])==F(gu[0]['target'])
assert [F(r['target']) for r in gu]==[F('2.2297185'),F('2.2297192')]
assert F('2.229710563')<F(gu[0]['target'])

# Original weak-price inputs: all four matrices are nonnegative polynomials in
# eta and B. Independently verify the new entries dominate the weak entries.
def inner(z,pars,e,b):
    s,v,p,q=(F(k)*alt.SLACK for k in pars)
    A=z*e/3; C=z*b/3
    D0=12+44*s; N=48+2*D0*v; x=(4+4*z)/N; y=F(1,16)
    U=A*(3*x+180*y); V=C
    return [(A*F(251,22),A,C,s**251),(A*640/D0,A,C,v**640),
            (A*(137*x+6*y),A,C,p**137*q**6),
            (A*(3*V*U**2+178*y*U**3),A*U**3,C*U**3,p**9*q**718)], N*p,128*q
seed,pars,tau,rr,uu=alt.ROUNDS[0]
assert seed==old['seed'] and tau==old['target'] and rr==old['R'] and uu==old['U']
weak,X,Y=inner(F(seed),pars,alt.ETA,alt.B)
strong,X2,Y2=inner(F(seed),pars,eta,B)
assert (X,Y)==(X2,Y2)==alt.inputs(seed,pars)
for w,s in zip(weak,strong):
    assert w[3]==s[3] and all(x>y>0 for x,y in zip(s[:3],w[:3]))
    a,b,c,h=w; r=h*(1+alt.DELTA)
    assert a>=alt.ALPHA*r and a*r+b*c>=r*r
assert alt.ALPHA*(1+alt.D*alt.DELTA)>1

# Recompute the one old stage's direct-admission matrix and both relaxed tails.
L,_=alt.mat(X,Y,True)
U,_=alt.mat(X*alt.tilt**(-718),Y*alt.tilt**9,False)
V,_=alt.mat(X*alt.tilt**6,Y*alt.tilt**(-137),False)
assert [[str(v) for v in m] for m in (L,U,V)]==old['matrices']
R,T=F(rr),F(uu)
for M,t,r,lower in zip((L,U,V),map(F,old['vectors']),(R,T,T),(True,False,False)):
    a,b,c,d=[F(v,alt.Q) for v in M]
    assert min(a,b,c,d,t)>0
    if lower:
        assert a+b*t>r and c+d*t>r*t and a>=F(1,2) and c>=t/2
    else:
        assert a+b*t<r and c+d*t<r*t and a<=1 and c<=t
H=(alt.f/F(tau))**994
assert R>T>0 and R**256>=8*T**256 and H>F(1,2) and R*H>1+F(1,200000)
# First finite cap dimension, starting from {0,1} in F_3.
d=alt.D
E=(8*d+1)+3154*d
n=200000*(E+3)
width=994*(n+1)
assert width==82392593998400994
widths=[str(width)]
for row in gu:
    # Check the already-frozen exact inner and outer certificates as input to
    # the new seed chain. No repeat of either large Gu walk enumeration.
    terms,_,_=inner(F(row['seed']),row['prices'],eta,B)
    for a,b,c,h in terms:
        r=h*(1+alt.DELTA)
        assert a>=alt.ALPHA*r and a*r+b*c>=r*r
    H=(F(row['target'])/alt.f)**994; h=H*F(100001,100000)
    for j,(M,t) in enumerate(zip(row['matrices'],map(F,row['vectors']))):
        a,b,c,e=[F(int(v),alt.Q) for v in M]
        assert min(a,b,c,e,t)>0
        if j==0:
            assert a+b*t>h and c+e*t>h*t and a>h/2 and c>h*t/2
        else:
            assert a+b*t<H and c+e*t<H*t
    E=(8*d+1)*width+3154*d
    n=100000*(E+3)
    width=994*n
    widths.append(str(width))
# Strictness follows symbolically from binomial: (1+1/k)^k>2 for k>1.
# Negative controls on seed reuse and rate dominance.
assert not F('2.2293450')<=F(old['target'])
assert not F(1,4)>=alt.ETA
out={
 'scope':'ordinary finite bootstrap from binary cap; model/local proof reconstruction; no human or native certification',
 'new_digits':False,'source_geometry_required':'Lu seven-dimensional finite geometry only; no Lu numerical seed theorem',
 'node_law':'finite Gu/Wu simultaneous law, independently reconstructed in FINITE_NODE_LAW.md',
 'weak_rate_floors':[str(alt.ETA),str(alt.B)],'strong_rate_floors':[str(eta),str(B)],
 'strict_inner_entry_dominance_checks':12,'weak_inner_certificate_count':4,
 'recomputed_old_matrix_entries':12,'gu_exact_inner_checks':8,'gu_exact_outer_coordinate_checks':16,
 'seed_chain':['2','2.2293447','2.2297185','2.2297192'],
 'actual_seeds':['2','2.229206468135','2.2297185'],
 'sufficient_dimensions':widths,'negative_controls':2,'source_digests':EXPECTED,
}
print(json.dumps(out,indent=2))
