from fractions import Fraction as F
from math import isqrt
import sys,hashlib,json
from pathlib import Path
Q=1<<100
K=24000

def atan_bounds(d,n):
    s=sum((F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n)),F(0))
    other=s+F((-1)**n,(2*n+1)*d**(2*n+1))
    return min(s,other),max(s,other)
def expneg_bounds(x,n=20):
    assert 0<x<1
    term=F(1);s=term
    for j in range(1,n+1):
        term*=-x/j;s+=term
    other=s-term*x/(n+1)
    return min(s,other),max(s,other)
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def divup(x,y):return -((-x)//y)
def enclose(N,sign,aa):
    l,h=atan_bounds(5,30);l2,h2=atan_bounds(239,10)
    pi0,pi1=16*l-4*h2,16*h-4*l2
    s=isqrt(N*Q*Q)
    c0,c1=2*pi0*Q/(s+1),2*pi1*Q/s
    e0=expneg_bounds(c1)[0];e1=expneg_bounds(c0)[1]
    z0,z1=fl(Q*e0),ce(Q*e1)
    assert 0<z0<z1<Q and c0*(K+1)>1
    lo=[Q];hi=[Q]
    for n in range(1,K+2):
        lo.append(lo[-1]*z0//Q);hi.append(divup(hi[-1]*z1,Q))
    # bound tail of Fourier series |a_n|/n<=1 for this family
    tail=divup(2*hi[K+1]*Q,Q-z1)
    if sign==1:
        wl,wh=lo,hi
    else:
        # E1(c*n)= integral_n^infty exp(-c*t)/t dt. Monotone unit intervals.
        wl=[0]*(K+2);wh=wl.copy();wh[K+1]=ce(F(hi[K+1],1)/(c0*(K+1)))
        for n in range(K,0,-1):
            wl[n]=wl[n+1]+lo[n+1]//(n+1)
            wh[n]=wh[n+1]+divup(hi[n],n)
    S0=S1=0
    for n,a in enumerate(aa,1):
        assert abs(a)<=n
        u,v=(wl[n],wh[n]) if a>=0 else (wh[n],wl[n])
        S0+=(2*a*u)//n;S1+=divup(2*a*v,n)
    return {'Q':str(Q),'N':N,'sign':sign,'K':K,'exp_bounds_scaled':[str(z0),str(z1)],'sum_lower_scaled':str(S0),'sum_upper_scaled':str(S1),'fourier_tail_scaled':str(tail),'final_lower_scaled':str(S0-tail),'final_upper_scaled':str(S1+tail),'outward_milli':[1000*(S0-tail)//Q,divup(1000*(S1+tail),Q)]}

out=[]
for A,B,N,sign in [(729,512,12926256,1),(1024,729,24822480,-1)]:
    path=Path(__file__).parent/f'a-{A}-{B}.txt';data=path.read_bytes();aa=list(map(int,data.split()));assert len(aa)==K
    d=enclose(N,sign,aa);d.update(A=A,B=B,coeff_sha256=hashlib.sha256(data).hexdigest());out.append(d)
print(json.dumps(out,indent=2))
