#!/usr/bin/env python3
"""Exact rational moment reduction and bounded nonparallel search; not universal."""
from fractions import Fraction as F
from math import gcd, isqrt
from itertools import product
import json

def square(x):
    if x<0:return None
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    return F(a,b) if a*a==x.numerator and b*b==x.denominator else None

def atom_moments(d,z,U):
    # u,v are actual half-widths, squared values U_+,U_-.
    up,um=U
    cp=z/2+d/4; cm=z/2-d/4
    return [sum(2*F(__import__('math').comb(r,j))*(cp**(r-j)*up**(j//2)-cm**(r-j)*um**(j//2)) for j in range(0,r+1,2)) for r in range(1,6)]

def formula_control():
    n=0
    for d,z,u in product(range(1,9),range(-7,8),range(0,9)):
        d,z,u=F(d),F(z,2),F(u,3)
        U=u*u+z*d/2
        if U<0:continue
        # u^2-v^2=-z*d/2, signed centered second moment zero.
        ps=atom_moments(d,z,(u*u,U))
        assert ps[0]==d and ps[1]==0
        C=ps[2]/d; M4=ps[3]/d;M5=ps[4]/d
        v=4*C;x=d*d
        assert M4==z*(v-x)/3
        assert 144*M5==80*C*C+20*C*x-x*x+60*z*z*(v-x)
        assert u*u==(v-x)/12+(z-d/2)**2/4
        assert U==(v-x)/12+(z+d/2)**2/4
        n+=1
    return n

def search(A,B,lim):
    x=F(A*A,B*B);y=F(1);ds=(F(A,B),F(1)); rows=0;ell=0;degenerate=0;hits=[];q90=[]
    A2=A*A;B2=B*B
    for q in range(1,lim+1):
        for p in range(-4*q,3*q+1):
            if gcd(abs(p),q)!=1:continue
            rows+=1
            l=(A2+B2)*q-5*B2*p;m=B2*p-A2*q;n=p-q
            if not m or not n:degenerate+=1;continue
            z=540*q*l*m*n
            if z<0:continue
            t=isqrt(z)
            if t*t!=z:continue
            ell+=1
            V=F(p,q);M4=F(t,540*B2*q*q)
            found=[];roots=[]
            for d in ds:
                s=3*M4/(V-d*d)
                widths=[square((V-d*d)/12+(s+sgn*d/2)**2/4) for sgn in (-1,1)]
                if any(w is None for w in widths):break
                u,v=widths
                a=s/2+d/4;b=s/2-d/4
                roots.append((a+u,a-u,b+v,b-v))
            if len(roots)==2:
                for r in range(1,6):
                    p1=sum(z**r for z in roots[0][:2])-sum(z**r for z in roots[0][2:]);p2=sum(z**r for z in roots[1][:2])-sum(z**r for z in roots[1][2:]);assert B*p1==A*p2
                hits.append({'V':str(V),'M4':str(M4),'nodes':[[str(z) for z in row] for row in roots]})
            if len(q90)<10:q90.append([str(V),str(M4),len(roots)])
    return {'eta':f'{A}/{B}','max_denominator':lim,'v_range':[-4,3],'reduced_v':rows,'degenerate_v_excluded':degenerate,'elliptic_hits':ell,'full_rational_hits':hits,'elliptic_examples':q90}

print(json.dumps({'moment_formula_controls':formula_control(),'searches':[search(729,512,1000),search(1024,729,1000),search(4,3,1000)]},indent=2))
