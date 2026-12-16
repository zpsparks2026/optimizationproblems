#!/usr/bin/env python3
"""Exact arithmetic replay of sharp near-antipodal u_cap quartet price.
All new witnesses authored here. This is a local polynomial extremum, NOT a
43-point code or an unrestricted kissing-number bound. No solver/dispatch.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, isqrt
import json
from pathlib import Path
E=list(combinations(range(4),2));I={e:i for i,e in enumerate(E)}
P={k:[(p,(-1)**sum(p[i]>p[j] for i in range(k) for j in range(i+1,k))) for p in permutations(range(k))] for k in range(1,5)}
N=43; R={k:F(comb(N,k),comb(4,k)) for k in (2,3,4)};M=F(N,5)
BMAX=F(75404499,6250000); CAPS=(F(4),F(9),BMAX); TH=(174,180,190,194,198,199,200)

def det(A):
    return sum(sign*prod(A[i][p[i]] for i in range(len(A))) for p,sign in P[len(A)])
def prod(a):
    v=1
    for x in a:v*=x
    return v

def gram(z):
    return [[1000 if i==j else z[I[tuple(sorted((i,j)))]] for j in range(4)] for i in range(4)]
def valid(z):
    if min(z)<-1000 or max(z)>500:return False
    G=gram(z)
    return all(det([[G[i][j] for j in J] for i in J])>=0 for k in range(1,5) for J in combinations(range(4),k))
def canon(z):
    return min(tuple(z[I[tuple(sorted((p[i],p[j])))]] for i,j in E) for p in permutations(range(4)))

def K(d,b):return 80*b-7396+1720*d-100*d*d+(115210-4100*d)**2/328000

def bound(d,b):return F(301,200)*d*d*(2-d)**2*K(d,b)

def direct_row(G,x,y,b):
    r=lambda *z:R[len({x,y,*z})];t=G[x][y];v=[G[x][z]+G[y][z] for z in range(4)];a=1-t*t
    H=sum(r(i,j)*v[i]*G[i][j]*v[j] for i,j in product(range(4),repeat=2))-2*M*sum(r(i)*v[i]**2 for i in range(4))+M*M*(2+2*t)*r()
    return F(4,5)*b*a*a*r()-a*(1-t)*H/2

def expanded_row(G,x,y,b):
    i,j=[k for k in range(4) if k not in (x,y)];d=1+G[x][y];p=G[x][i]+G[y][i];q=G[x][j]+G[y][j];c=G[i][j]
    V=100*d**3-1720*d*d+7396*d+(2050*d-16605)*(p*p+q*q)+82000*c*p*q-80*b*d
    return -F(301,200)*d*(2-d)**2*V

def total(G,b,th,fn):return sum((fn(G,x,y,b) for x,y in E if G[x][y]<=-F(th,200)),F(0))

def rational_atoms():
    rows=set()
    for h in range(1,131):
        d=F(h,1000);s=(115210-4100*d)/164000;usq=d*s/4
        n=isqrt((usq*10**6).numerator//(usq*10**6).denominator)
        for k in range(max(1,n-1),n+3):
            u=F(k,1000);c=4*u*u/d-1
            if c>F(1,2):continue
            m=-((-1000*c.numerator)//c.denominator)
            for c0 in (m,m+1,m+10):
                for eps in (1,-1):
                    z=(h-1000,k,eps*k,k,eps*k,eps*c0)
                    if valid(z):rows.add(canon(z))
    # Double near-antipodal pairs, physically valid, both nonzero and zero d.
    for h,k in product((0,1,5,10,30,50,100,130),repeat=2):
        z=(h-1000,0,0,0,0,k-1000);assert valid(z);rows.add(canon(z))
    # aligned sum-directions at wide thresholds: two positive local terms possible
    for h in (100,130):
        z=(h-1000,h//2,h//2,h//2,h//2,h-1000);assert valid(z);rows.add(canon(z))
    return sorted(rows)

def main():
    # Exact proof bounds for every b in [0,BMAX], d in [0,13/100].
    # K>= lower bound ignoring positive 1720d, using endpoint for square.
    dmax=F(13,100);lo=-7396-100*dmax**2+(115210-4100*dmax)**2/328000
    assert lo>30000
    # K'=-4641/4 -195d/2; > -1200. d(2-d) <= 2*dmax.
    assert F(4641,4)+F(195,2)*dmax<1200
    assert 4*(1-dmax)*30000-1200*2*dmax>0
    # Double-pair bound uses e<=dmax; coefficient on (p-q)^2 nonnegative.
    assert 20500*(1-dmax)-F(16605,2)>0
    double_lo=7396-1720*dmax-115210*dmax-80*BMAX
    # A double-pair quartet has at most twice the worst per-anchor upper.
    # At narrow thresholds each is nonpositive, but not at the wider ones.
    assert 2*max(F(0),-double_lo)<lo
    dn=F(1,20);assert 7396-1720*dn-115210*dn-80*BMAX>0
    # Shared near-anchor vertex impossible by projected Cauchy.
    assert 2*(1-dmax)**2-1>F(1,2)
    sharp=[]
    for th,b in product(TH,CAPS):
        d=1-F(th,200);s=(115210-4100*d)/164000
        assert 0<s<1
        # algebraic witness off-diagonal t,u,u,u,u,c, u^2 = ds/4.
        # all dots <=1/2, and Schur eigenvalues 0 and 2-s.
        assert d*s/4<F(1,4) and -1<s-1<F(1,2)
        p2=d*s;c=s-1
        V=100*d**3-1720*d*d+7396*d+2*(2050*d-16605)*p2+82000*c*p2-80*b*d
        assert -F(301,200)*d*(2-d)**2*V==bound(d,b)
        sharp.append(dict(threshold=th,b=str(b),max=str(bound(d,b)),decimal=float(bound(d,b)),u_squared=str(d*s/4),c=str(c),rank=3 if d else None))
    rows=rational_atoms();stats=[];checks=0;perm_checks=0;double=0
    for z in rows:
        assert valid(z);g=[[F(x,1000) for x in r] for r in gram(z)]
        for th,b in product(TH,CAPS):
            a=total(g,b,th,direct_row);c=total(g,b,th,expanded_row);assert a==c
            assert a<=bound(1-F(th,200),b)
            count=sum(g[i][j]<=-F(th,200) for i,j in E)
            if count==2:
                if th>=190:assert a<=0
                double+=1
            checks+=1
        # independently permute full direct source for one critical branch/threshold
        a=total(g,F(4),199,direct_row)
        for p in permutations(range(4)):
            G=[[g[i][j] for j in p] for i in p];assert total(G,F(4),199,direct_row)==a;perm_checks+=1
        stats.append((z,g))
    # Find best exact rational atom for each target.
    for v in sharp:
        th=v['threshold'];b=F(v['b']);vals=[total(g,b,th,expanded_row) for z,g in stats];i=max(range(len(vals)),key=vals.__getitem__)
        v.update(best_milligrid=list(rows[i]),best_exact=str(vals[i]),best_decimal=float(vals[i]),ratio=float(vals[i]/F(v['max'])) if F(v['max']) else None)
    # Falsify tempting but wrong extrapolation of the double-pair sign.
    g=[[F(x,1000) for x in r] for r in gram((-870,65,65,65,65,-870))]
    wide=total(g,F(4),174,direct_row);assert wide>0
    assert not valid((-995,500,500,500,500,500))
    assert not valid((-1001,0,0,0,0,0))
    assert not valid((501,0,0,0,0,0))
    result=dict(scope='sharp local polynomial price over physical four-point Grams, no global kissing bound',thresholds=TH,caps=list(map(str,CAPS)),positive_K_lower=str(lo),wide_double_pair_lower_bracket=str(double_lo),wide_double_pair_positive_control=str(wide),atoms=len(rows),exact_checks=checks,permutation_checks=perm_checks,double_pair_checks=double,negative_controls=3,sharp=sharp,atoms_milli=[list(z) for z in rows])
    Path(__file__).with_name('sharp_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='atoms_milli'},indent=2))
if __name__=='__main__':main()
