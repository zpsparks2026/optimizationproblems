"""Bind the existing finite-height and homogeneous-count proofs.
Exact small binomial certificate, no new capacity digits or finite cap enumeration.
"""
from fractions import Fraction as F
from math import comb
import json

T=1-F(3,10**8)
f=F('2.2292')
ROUND=[('2.2296877','1.242940',25,2**21,52),
       ('2.2296884','1.243300',3,2**24,50)]
D=2048
DET=137*718-9*6
Q=DET*D


def choose(n,k):
    a=1
    for j in range(1,k+1):
        a,rem=divmod(a*(n-j+1),j)
        assert rem==0
    return a


def bound(n,k,delta):
    assert 0<=k<=n
    a=choose(n,k)
    assert a==comb(n,k)
    return a*delta**k


def classes(m):
    M=138*m
    return (M+1)*(M+2)//2


def main():
    out=[];controls=0
    for target,r,ppm,n,k in ROUND:
        x=(f/F(target))**994
        delta=F(ppm,10**6)
        # These are the exact prior height-slack outer inequalities, at their
        # recorded whole-ppm lower margin, not a new outer DP computation.
        assert F('0.32')*x*T**414>F(1,4)
        assert F(r)*x*T**414>1+delta
        assert not F(r)*x*T**414>1+delta+F(1,10**6);controls+=1
        m=n+1;C=classes(m)
        term=bound(n,k,delta)
        assert term>4*C
        # Reject a smaller block for this particular binomial witness.
        assert bound(n//2,k,delta)<=4*classes(n//2+1);controls+=1
        # Zero-growth mutation cannot certify any class.
        assert bound(n,k,F(0))<=4*C;controls+=1
        out.append({'target':target,'outer_margin_ppm_floor':ppm,'macros':m,'ambient_dimension':994*m,'binomial_index':k,'class_count_upper':C,'mass_over_target_floor':(term/(4*C)).numerator//(term/(4*C)).denominator})
    # Universal repeat multiplier for every integral composition in the cone.
    assert Q==201342976
    print(json.dumps({'scope':'homogeneous short-height citation-dependent transfer; not an explicit cap witness','height':D,'ray_determinant':DET,'universal_repeat_multiple':Q,'rounds':out,'negative_controls':controls},indent=2))

if __name__=='__main__':
    main()
