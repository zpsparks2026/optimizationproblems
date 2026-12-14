#!/usr/bin/env python3
"""Exact direct-admission trace and finite seed transfer for the frozen alternate.
No imports of previous checkers; no third-party source code/tables.
The node law and seven-dimensional geometry are cited mathematical dependencies.
Run with Python 3 assertions enabled: python3 alternate_standalone.py > results.json
"""
from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import json, sys, time
from pathlib import Path

assert __debug__
ROWS=(209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78)
S=1<<48; Q=S**28; f=F(5573,2500); tilt=F(100001,100000); DIM=994
ETA=F(313456390457,10**12); B=F(288788,10**6)
SLACK=F(999999997,10**9); ALPHA=F(99,100); DELTA=F(1,10**7); D=131072
ROUNDS=(
 ('2',('1.003495554162525','1.001367859402579','1.005684020631529','1.004809248263807'),'2.2293447','1.066660','1.052'),
 ('2.2293447',('1.003929671878351','1.001537206794417','1.006967615977622','1.005407259214142'),'2.2296859','1.241910','1.225'),
 ('2.2296859',('1.003930283986650','1.001537445543624','1.006969440872986','1.005408102778954'),'2.2296864','1.242180','1.225'),
 ('2.22967738322',('1.003930268708794','1.001537439584588','1.006969395324184','1.005408081724069'),'2.2296864','1.242180','1.225'))

def bit(r,k):return (r//(2**k))%2

def decode(r,j):
    a=bit(r,0); b=1-bit(r,1); h=1-bit(r,4)
    P=3*(a+b)-2; R=abs(a-b)-2*h*(a+b-1); E=a-b
    if j<14: start,end=a,b; g1,g2=4*P-2*E,3*R-4*E
    else: start,end=1-b,1-a; g1,g2=3*R,4*P
    thresh=(1+a,2-a)
    return start,end,g1,g2,thresh

@lru_cache(None)
def rounded(X,Y,m,n,h,up):
    w=S*X**m*(64+Y)**n*(2-h)/f**(7*(m+n)+1)
    return (w.numerator+(w.denominator-1 if up else 0))//w.denominator

def rowdata(j,X,Y,s,t,up):
    omit=2 if j==14 else 5 if j==27 else -1
    for r in ROWS:
        if j==14 and bit(r,2)!=s:continue
        if j==27 and 1-bit(r,5)!=t:continue
        a,b,g,h,(l,u)=decode(r,j)
        m=sum(bit(r,k) for k in (2,3,5,6,7) if k!=omit)
        yield a,b,g,h,l,u,r==236,rounded(X,Y,m,5-(omit!=-1)-m,bit(r,4),up)

def trace(X,Y,s,t,admitted):
    # Backward suffix polynomial: retain two scores only for unblocked suffixes;
    # aggregate blocked suffixes separately. First row applies head thresholds.
    layers=[]
    for j in range(28):
        agg=Counter()
        for a,b,g,h,l,u,block,w in rowdata(j,X,Y,s,t,not admitted):
            agg[a,b,g if admitted else 0,h if admitted else 0,l if j==0 else 0,u if j==0 else 0,block or not admitted]+=w
        layers.append(agg)
    total=0;peak=0
    for root in (0,1):
        plain=[defaultdict(int),defaultdict(int)];plain[root][0,0]=1
        blocked=[0,0]
        for j in range(27,0,-1):
            nxt=[defaultdict(int),defaultdict(int)];nb=[0,0]
            sums=[sum(d.values()) for d in plain]
            for (a,b,g,h,l,u,block),w in layers[j].items():
                nb[a]+=w*blocked[b]
                if block:nb[a]+=w*sums[b]
                else:
                    for (x,y),v in plain[b].items():nxt[a][x+g,y+h]+=w*v
            plain,blocked=nxt,nb;peak=max(peak,sum(map(len,plain)))
        for (a,b,g,h,l,u,block),w in layers[0].items():
            if a==root:total+=w*(blocked[b]+sum(v for (x,y),v in plain[b].items() if block or x+g>=l and y+h>=u))
    return total,peak

def mat(X,Y,admitted):
    a=[trace(X,Y,s,t,admitted) for s,t in product((0,1),repeat=2)]
    return [v for v,_ in a],max(n for _,n in a)

def witness(M,r,lower):
    a,b,c,d=map(lambda x:F(x,Q),M)
    assert min(a,b,c,d)>0 and r>max(a,d)
    l,u=(r-a)/b,c/(r-d)
    if not lower:l,u=u,l
    assert 0<l<u
    t=(l+u)/2; grid=10**8; t=F(t.numerator*grid//t.denominator,grid)
    assert l<t<u
    assert valid(M,r,t,lower)
    return t

def valid(M,r,t,lower):
    a,b,c,d=map(lambda x:F(x,Q),M)
    if min(a,b,c,d,t)<=0:return False
    g=(a+b*t-r,c+d*t-r*t)
    return min(g)>0 and min(a,c/t)>=F(1,2) if lower else max(g)<0 and max(a,c/t)<=1

def inputs(seed,pars):
    z=F(seed);s,v,p,q=(F(k)*SLACK for k in pars);beta=z/3
    N=48+2*(12+44*s)*v; x=(4+4*z)/N; y=F(1,16)
    U=beta*ETA*(3*x+180*y); V=beta*B
    # All four matrices use nonnegative polynomial entries. In the mixed
    # chain, U^3 is included in each entry, not divided into an uncertain ratio.
    a0,b0,c0=beta*ETA,beta*ETA,beta*B
    terms=((a0*F(251,22),b0,c0,s**251),
           (a0*640/(12+44*s),b0,c0,v**640),
           (a0*(137*x+6*y),b0,c0,p**137*q**6),
           (a0*(3*V*U**2+178*y*U**3),b0*U**3,c0*U**3,p**9*q**718))
    for a,b,c,h in terms:
        r=h*(1+DELTA)
        assert a>=ALPHA*r and a*r+b*c>=r*r
        bad=h*F(10001,10000);assert a*bad+b*c<bad*bad
    assert ALPHA*(1+D*DELTA)>1
    assert 1<=z<3 and all(1<k<2 for k in (s,v,p,q))
    return N*p,128*q

def main():
    assert F(ROUNDS[0][0])==2
    assert all(F(ROUNDS[j][0])==F(ROUNDS[j-1][2]) for j in (1,2))
    results=[]; width=1; widths=[]
    for i,(seed,pars,target,rr,uu) in enumerate(ROUNDS):
        print(f"round {i+1}: {seed} -> {target}",file=sys.stderr,flush=True)
        started=time.monotonic()
        X,Y=inputs(seed,pars); R,U,tau=map(F,(rr,uu,target))
        L,peak=mat(X,Y,True)
        A,_=mat(X*tilt**(-718),Y*tilt**9,False)
        C,_=mat(X*tilt**6,Y*tilt**(-137),False)
        w=[witness(M,r,lower) for M,r,lower in ((L,R,True),(A,U,False),(C,U,False))]
        assert not valid([0]*4,R,w[0],True)
        assert not valid([2*x for x in A],U,w[1],False)
        assert not valid([2*x for x in C],U,w[2],False)
        assert R>U>0 and R**256>=8*U**256
        H=(f/tau)**DIM
        assert H>F(1,2) and R*H>1+F(1,200000)
        # Uniform loss from EFFECTIVE_FILLING_CONSTANT, with conservative
        # 2D layers, applies without requiring the older sharper dyadic estimate.
        if i<3:
            E=(8*D+1)*width+3154*D
            n=200000*(E+3)
            assert n>=256 and n//200000==E+3
            width=DIM*(n+1);widths.append(width)
        print(f"round {i+1} verified in {time.monotonic()-started:.2f}s, peak {peak}",file=sys.stderr,flush=True)
        results.append(dict(seed=seed,target=target,scale=str(Q),matrices=[[str(k) for k in M] for M in (L,A,C)],vectors=[str(t) for t in w],R=rr,U=uu,max_live_states=peak,price_controls=4,matrix_controls=3))
        # Persist completed rounds before proceeding, so a timeout retains the exact evidence.
        if '--checkpoint' in sys.argv: Path('partial.json').write_text(json.dumps({'rounds':results,'conservative_seed_widths':widths},indent=2)+'\n')
    assert F(ROUNDS[2][2])>F('2.22967738323') and F(ROUNDS[2][2])<F('2.2296884')
    print(json.dumps(dict(scope='alternate certificate; cited node law and geometry, not independent human or native certification',algorithm='backward direct admission with separate blocker state; exact integer trace',rounds=results,conservative_seed_widths=widths),indent=2))
if __name__=='__main__':main()
