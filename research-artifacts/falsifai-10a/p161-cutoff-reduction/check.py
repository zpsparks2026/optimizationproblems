#!/usr/bin/env python3
"""Exact rational contour-cutoff certificate. No floats in any decision."""
from fractions import Fraction as F
from math import isqrt
import json
S=10**60
N,T=1401,64
A=list(map(F,['683664790512221/5000000000000000','210251029030421/2500000000000000','2136926142618817/50000000000000000','3815733882548219/250000000000000000']))
def ceil(x): return -(-x.numerator//x.denominator)
def floor(x): return x.numerator//x.denominator
def sqrtlo(x): return F(isqrt(floor(x*S*S)),S)
def sqrthi(x):
    a=sqrtlo(x)
    return a if a*a==x else a+F(1,S)
def expbox(x):
    assert 0<=x<=100
    xl=floor(x*S); xu=ceil(x*S)
    lo=hi=sl=su=S
    for n in range(1,401):
        lo=lo*xl//(S*n)
        hi=-(-hi*xu//(S*n))
        sl+=lo; su+=hi
    # upper bound on terms beyond 400; geometric ratio <=100/401
    tail=F(hi*xu,S*401)/(1-F(xu,S*402))
    return F(sl,S),F(su+ceil(tail),S)
def atanbox(x):
    s=sum(((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(128)),F(0))
    return s,s+x**257/257
p1,p2=atanbox(F(1,5)),atanbox(F(1,239))
PI=(16*p1[0]-4*p2[1],16*p1[1]-4*p2[0])
# Round rational endpoints outward to prevent denominator growth.
PL,PU=F(floor(PI[0]*S),S),F(ceil(PI[1]*S),S)
assert F(314159,100000)<PL<PU<F(314160,100000)
def bound(M,y,t):
    I=y; J=F(1); R=F(0)
    for k,a in enumerate(A,1):
        el,eh=expbox(2*k*y)
        sh=(eh-1/eh)/2
        ch=(eh+1/el)/2
        I+=a*sh;J+=2*k*a*ch;R+=a*ch
    # Round intermediate positive upper bounds up to 60 digits.
    I,J,R=(F(ceil(v*S),S) for v in (I,J,R))
    C=(2*J/sqrtlo(2*PL)*sqrthi(1/t**N)
       /sqrtlo(sqrtlo(1-t*t))*expbox(I*I/(2*(1-t)))[1]
       *(2*R+sqrthi(2*PU*(1+t))))
    C=F(ceil(C*S),S)
    u=2*PL*(M+1)/T
    decay=expbox(y*u)[0]
    gap=1-1/expbox(y*2*PL/T)[0]
    return 2*C/(decay*T*u*gap), (I,J,R,C)
# Same N=1401 source, not a new preprocessing candidate.
# 3e-12 prior analytic L2 ceiling, 1.631e-11 prior additional numerical L2 ceiling.
# Alias terms for retained m have |k| >= K-M > 2100; the old R2100 bound still covers them.
# Add R_M only, keeping the original full error envelope for every other term.
BASE=F('1.931e-11')
Q=2**62
full_gate=2591317930427582545
rows=[]
for M,y,t,cap,allow in [(1500,F('0.333'),F('0.9775'),F('6.17e-9'),F('1.25e-8')),(1600,F('0.349'),F('0.976'),F('2.04e-10'),F('5e-10')),(1655,F('0.3563'),F('0.9751'),F('2.94e-11'),F('1e-10')),(1700,F('0.3625'),F('0.9744'),F('5.83e-12'),F('1e-10')),(1800,F('0.375'),F('0.973'),F('1.48e-13'),F('1e-10'))]:
    tail,params=bound(M,y,t)
    assert tail<cap, (M,'tail cap', str(tail.numerator)[:20])
    e=BASE+cap
    error=e*(2+e)
    assert error<allow,(M,'mass allowance')
    # No claim of increased FFT/aggregation cost: same old upper budgets are kept, requires source review.
    assert allow>=F('1e-10')
    gate=full_gate+ceil((allow-F('1e-10'))*Q)
    count=(M+1)*(M+2)//2
    old=(2100+1)*(2100+2)//2
    rows.append(dict(M=M,y=str(y),t=str(t),tail_upper_decimal=f'{ceil(tail*10**22)}/10^22',tail_claim=str(cap),primitive_mass_upper_decimal=f'{ceil(error*10**22)}/10^22',primitive_allowance=str(allow),pairs=count,avoided_pairs=old-count,raw_Q62_sufficient_gate=gate,physical_I_upper=f'{ceil(params[0]*10**12)}/10^12',C_upper=f'{ceil(params[3])}'))
# Fail controls: increasing frequency tail claim or using too-small primitive allowance.
assert bound(1500,F('0.333'),F('0.9775'))[0]>F('6e-9')
assert bound(1600,F('0.349'),F('0.976'))[0]>F('2e-10')
assert (BASE+F('2.04e-10'))*(2+BASE+F('2.04e-10'))>F('4e-10')
assert (BASE+F('6.17e-9'))*(2+BASE+F('6.17e-9'))>F('1.2e-8')
print(json.dumps(dict(scope='conditional restricted-frequency proof; no actual head',N=N,T=T,original_pairs=old,rows=rows,negative_controls=4),indent=2))
