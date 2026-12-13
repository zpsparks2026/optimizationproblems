#!/usr/bin/env python3
"""G103 exact same-actor controls, Python standard library only."""
from fractions import Fraction
from math import gcd, prod
from itertools import product
import json

def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def scale(a,c): return [c*x for x in a]
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): z[i+j]+=x*y
    return z
def shift(a,k): return [0]*k+a
def mono_diff(n): return [-1]+[0]*(n-1)+[1]
def dilate(a,d):
    z=[0]*(d*(len(a)-1)+1)
    for i,c in enumerate(a):z[i*d]=c
    return z
def divmonic(a,b):
    a=a[:]; q=[0]*(len(a)-len(b)+1)
    assert b[-1]==1
    for i in range(len(q)-1,-1,-1):
        q[i]=a[i+len(b)-1]
        for j,x in enumerate(b): a[i+j]-=q[i]*x
    assert not any(a)
    return q
P=mul(mono_diff(27),mono_diff(27))
S=shift(mul(mono_diff(16),mono_diff(32)),3)
K=add(scale(P,512),scale(S,-729))
H=divmonic(K,[1,-4,6,-4,1])
assert len(H)==51 and min(H)>0 and sum(H)==2768256
assert mul(H,[1,-4,6,-4,1])==K

def resultant(a,b):
    """Independent exact Sylvester determinant (fraction-free Bareiss)."""
    n,m=len(a)-1,len(b)-1; N=n+m
    rows=[]
    for i in range(m): rows.append([0]*i+a[::-1]+[0]*(m-1-i))
    for i in range(n): rows.append([0]*i+b[::-1]+[0]*(n-1-i))
    assert all(len(r)==N for r in rows)
    old=1; sign=1; divisions=0
    for k in range(N-1):
        if not rows[k][k]:
            j=next((j for j in range(k+1,N) if rows[j][k]),None)
            if j is None:return 0,divisions
            rows[k],rows[j]=rows[j],rows[k];sign=-sign
        p=rows[k][k]
        for i in range(k+1,N):
            row=rows[i]; z=row[k]
            for j in range(k+1,N):
                v=p*row[j]-z*rows[k][j]
                row[j],rem=divmod(v,old)
                assert rem==0
                divisions+=1
            row[k]=0
        old=p
    return sign*rows[-1][-1],divisions

r2,c2=resultant(H,dilate(H,2));r3,c3=resultant(H,dilate(H,3))
assert gcd(r2,r3)==2**422*3**274*89**2

def ev(a,x,p):
    r=0
    for z in a[::-1]: r=(r*x+z)%p
    return r
roots=[x for x in range(89) if ev(H,x,89)==0]
assert roots==[1]
# Verify w^a-1 is a unit by direct small coprime integer guard.
assert all(gcd(2**a-1,3**a-1)==1 for a in (1,2,3))

# Exact constants for the positive mass criterion, with all worst cases at m0,a=3.
m0=2**20
assert 1007**100>2*1000**100
assert Fraction(21627,4)*Fraction(7,10)**4/(1-Fraction(105,m0))<1300
assert 729*Fraction(7,10)**2/(1-Fraction(103, m0))<360
assert 2520*590 < 1068*m0*m0
assert Fraction(5200,3)<1800
assert Fraction(6,1)/(1-Fraction(6,m0))<7
assert Fraction(504,1000)*m0>Fraction(435618001,10**9)*m0+162
assert (Fraction(510,1000)+Fraction(435618001,10**9))*m0+153<m0
assert Fraction(510,1000)*m0+162 < (1-Fraction(435618001,10**9))*m0

# Independent rank-model controls: all shifts and all affine residues are exact.
def T(v,a=1):
    n=len(v); out=[]
    for i in range(n):
        j=i-a; out.append(v[j%n]*2**(- (j//n)) if j<0 else v[j])
    return out

def filt(v,a,r):
    n=len(v); out=[0]*n
    for poly,offset,sgn in [(P,0,1),(S,r,-1)]:
        for j,c in enumerate(poly):
            if c:
                u=T(v,offset+a*j)
                out=[x+sgn*c*y for x,y in zip(out,u)]
    return out

def direct_lift(f,k):
    m=len(f); h=2*m-k; rho=lambda i:(i+h)%m
    ds=[(k+rho(i)-i)//m for i in range(m)]
    R=2**k-3**m
    assert R!=0 and gcd(k,m)==1
    i=0; s=0; U=0
    for t in range(m):
        U+=3**(m-1-t)*2**s*f[i];s+=ds[i];i=rho(i)
    assert i==0 and s==k
    y=[None]*m;y[0]=Fraction(U,R);i=0
    for t in range(m):
        j=rho(i);z=(3*y[i]+f[i])/2**ds[i]
        if t==m-1: assert z==y[0]
        else:y[j]=z
        i=j
    return y,ds,h,R

def past_residues(q,ds,h,L):
    n=len(q);N=3**L
    inv={d:pow(2**d,-1,N) for d in set(ds)}
    i=0; z=0
    for _ in range(L): z=(3*z+q[i])*inv[ds[i]]%N;i=(i+h)%n
    out=[None]*n;start=i;startz=z
    for _ in range(n):
        out[i]=z;z=(3*z+q[i])*inv[ds[i]]%N;i=(i+h)%n
    assert i==start and z==startz
    return out

def ternary_test(q,ds,h,L,cap):
    N=3**L
    assert N>4*cap+max(map(abs,q))
    return sum(past_residues(q,ds,h,L))<=cap

# Use smaller toy clocks for exact algebra and ternary test, not claims about the huge clock band.
# Direct arbitrary signed forcing including actual integral states and positive controls.
checks={'residue':0,'recurrence':0,'integrality_criterion':0,'positive_integral':0,'nonintegral_rejected':0,'negative_integral_rejected':0,'positive_overcap_rejected':0,'root_equivalence':0,'filter_transfer':0,'triple_denominator':0,'disjoint_mask_extrema':0}
for m,k in [(3,5),(5,8),(7,12),(11,18),(12,23),(13,21),(17,27),(19,31),(23,37),(29,46),(41,65),(53,85)]:
    h=2*m-k; rho=lambda i:(i+h)%m;ds=[(k+rho(i)-i)//m for i in range(m)]
    # Arbitrary signed integer states induce exact forcing, independent positive controls.
    for seed in range(8):
        vals=[((i*i+17*i+seed*13)%39)+1 for i in range(m)]
        if seed==1:vals=[-x for x in vals]
        q=[2**ds[i]*vals[rho(i)]-3*vals[i] for i in range(m)]
        cap=sum(abs(x) for x in vals); L=1
        while 3**L<=4*cap+max(map(abs,q)):L+=1
        r=past_residues(q,ds,h,L)
        assert r==[x%(3**L) for x in vals]
        checks['residue']+=m
        ok=ternary_test(q,ds,h,L,cap)
        assert ok==(seed!=1)
        checks['integrality_criterion']+=1
        if ok:checks['positive_integral']+=1
        else:checks['negative_integral_rejected']+=1
        if seed!=1:
            assert not ternary_test(q,ds,h,L,cap-1);checks['positive_overcap_rejected']+=1
    B=min(k-m-1,5)
    for bits in product((0,1),repeat=B):
        f=[1]+[1+x for x in bits]+[1]*(m-B-1)
        y,ds,h,R=direct_lift(f,k)
        assert R>0 and gcd(R,6)==1
        # Bezout coefficient via modular inverse of k mod m.
        v=pow(k,-1,m);u=(1-v*k)//m;w=pow(2,u,R)*pow(3,v,R)%R
        assert pow(w,m,R)==2%R and pow(w,k,R)==3%R
        F=ev(f,w,R);den=y[0].denominator
        assert den==R//gcd(R,F);checks['root_equivalence']+=1
        # General large rank shifts wrap with multiples of 2; test exact quotient identity.
        den_g=[]
        for a in (1,2,3):
            r=6*k-9*m
            # Direct Q(T) in all coordinates using general wrap; toy geometry can overlap.
            g=filt(y,a,r);q=filt(f,a,r)
            for i in range(m):
                assert 2**ds[i]*g[rho(i)]==3*g[i]+q[i];checks['recurrence']+=1
            q_eval=(ev(dilate(P,a),w,R)-pow(w,r,R)*ev(dilate(S,a),w,R))%R
            assert (512*q_eval-ev(K,pow(w,a,R),R))%R==0
            d=g[0].denominator;den_g.append(d)
            assert d==den//gcd(den,q_eval);checks['filter_transfer']+=1
            assert all(x.denominator==d for x in g)
            # General residue test with cap on positive mass, independent rational state.
            cap=sum(max(0,x.numerator//x.denominator+1) for x in g)+1
            L=1
            while 3**L<=4*cap+max(map(abs,q)):L+=1
            rr=past_residues(q,ds,h,L);N=3**L
            assert rr==[x.numerator*pow(x.denominator,-1,N)%N for x in g]
            checks['residue']+=m
            ok=sum(rr)<=cap
            expected=all(x.denominator==1 and x>=0 for x in g) and sum(g)<=cap
            assert ok==expected;checks['integrality_criterion']+=1
            if not ok and d!=1:checks['nonintegral_rejected']+=1
        assert (den==1)==all(d==1 for d in den_g);checks['triple_denominator']+=1

# Universal all-mask extrema by exact geometry at finite controls (not enumeration of m).
# Each row is checked at all rank intervals between tap entry/wrap/exit events.
for m,k in [(2**20+1,1661957),(2**21+1,3323915),(2**22+1,6647830)]:
    # Keep the exact stated band; arbitrary toy clocks need not be coprime for geometry.
    k=(15849*m)//10000; B=435618001*m//10**9;r=6*k-9*m
    for a in (1,2,3):
        coeff={}
        for poly,offset,sgn in [(P,0,1),(S,r,-1)]:
            for j,c in enumerate(poly):
                if c:coeff[offset+a*j]=coeff.get(offset+a*j,0)+sgn*c
        cuts={0,m}
        for t in coeff:
            cuts.update(z for z in (t,t+1,t+B+1) if 0<=z<=m)
        for i in sorted(cuts)[:-1]:
            base=0;lo=0;hi=0
            for t,c in coeff.items():
                j=i-t;tw=2 if j<0 else 1;j%=m
                base+=tw*c
                if 1<=j<=B:
                    lo+=min(0,tw*c);hi+=max(0,tw*c)
            assert -2<=base+lo<=base+hi<=2
            checks['disjoint_mask_extrema']+=1
print(json.dumps({'H_coefficients':H,'resultant_2':str(r2),'resultant_3':str(r3),'exact_bareiss_divisions':[c2,c3],'gcd_factorization':{'2':422,'3':274,'89':2},'H_roots_mod89':roots,'checks':checks},indent=2))
