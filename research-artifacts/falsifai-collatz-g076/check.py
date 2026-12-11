#!/usr/bin/env python3
"""G076 new finite-cell bounds; run G075's pinned verify.py separately first.
Usage: python3 check.py /path/to/G075/witnesses.txt
Exact rational arithmetic; no floating-point decisions.
"""
from fractions import Fraction as F
from pathlib import Path
import json,sys
A=F(37,8); B=F(5,8); Q=10**15; R=415037499278844

def logs(a,b):
    # Independent exact Fraction series with a positive geometric tail.
    z=F(a-b,a+b); z2=z*z; power=z; n=1; total=F(0)
    assert 0<z<=F(1,3)
    while 2*power/n > F(1,2**260):
        total+=2*power/n; power*=z2; n+=2
    return total,total+2*power/(n*(1-z2))

l2=logs(2,1); l32=logs(3,2); lA=logs(37,24)
assert l2[0]>F(2,3) and A<F(81,16) and A<8 and B<1
# Disjoint last-run recurrence (independent of JS automaton).
w=[[0]*69 for _ in range(2)]
for n in range(1,69):
    for b,r in ((0,2),(1,3)):
        w[b][n]=int(n<=r)+sum(w[1-b][n-k] for k in range(1,min(n-1,r)+1))
C=w[0][68]+w[1][68]
assert C==24589469950191200
assert lA[1]/l2[0]+A*C/2**69 < B
assert F(Q-R-1,Q)<l32[0]/l2[1] and l32[1]/l2[0]<F(Q-R+1,Q)
assert 2**69>Q
pts=sorted((i*R)%Q for i in range(41));gaps=[b-a for a,b in zip(pts,pts[1:])]+[Q-pts[-1]+pts[0]]
assert min(gaps)>160 and F(max(gaps)+160,Q)<F(1,27)
assert F(2,9)*A/27+F(1,2**39)<F(1,26)
# Negative control: the same orbit grid does not justify width 1/28.
assert F(max(gaps)-160,Q)>F(1,28)

def ell_min(b):
    lo,hi=0,b
    while hi-lo>1:
        mid=(lo+hi)//2
        if 52*3**mid>2**b: hi=mid
        else:lo=mid
    assert 52*3**hi>2**b and 52*3**(hi-1)<=2**b
    return hi

j=36; result=[]; old_failed=0
for tok in Path(sys.argv[1]).read_text().split():
    u,n,kind,b=tok.split(':');u,n,b=map(int,(u,n,b))
    assert j<u<=32768 and b-u>=39 and kind in 'stf'
    ell=ell_min(b);N=ell+1;T=2*N
    assert ell>=40 and 200*N<2**j
    e=200*j-125*N-1
    assert e>0 and (T**200).bit_length()<=e
    # Negative control: old global diameter cannot certify all these bands at new beta.
    N0=(12*(b-1)+18)//19+1;T0=2*N0;e0=200*j-125*N0-1
    if e0<=0 or (T0**200).bit_length()>e0:old_failed+=1
    result.append((j,u,b,ell,e-(T**200).bit_length()));j=u
assert j==32768 and len(result)==179 and old_failed>0
print(json.dumps(dict(bands=len(result),end=j,word_count=C,max_gap_numerator=max(gaps),min_gap_numerator=min(gaps),gap_denominator=Q,min_ell=min(x[3] for x in result),min_b_minus_u=min(x[2]-x[1] for x in result),minimum_scaled_bit_slack=min(x[4] for x in result),old_global_failed_bands=old_failed,limiting_row=min(result,key=lambda x:x[4])),indent=2))
