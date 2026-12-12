"""Exact conditional localized tail for P161; Python 3 stdlib. Assertions must be enabled.
Usage: python coarse_tail.py near_caps.json
Peng arXiv:2610.24417v1 Sec. 5; localized cutoff from earlier source-linked falsIF.ai replay.
"""
from fractions import Fraction as Q
from math import factorial, comb, isqrt
import json,sys
from pathlib import Path
assert len(sys.argv)==2
data=json.loads(Path(sys.argv[1]).read_text()); p=[Q(x) for x in data['p']]
assert len(data['caps'])==768 and all(int(v)>0 for v in data['caps'])
sq=sum(int(x)**2 for x in data['caps'])
assert sq==28200371270042
assert len(p)==81 and sum(map(abs,p))==Q(999998991214846427,10**18)
assert p[0]>0>p[1] and p[0]+9*p[1]>0
piL=Q(314159,100000); piU=Q(314160,100000)
def atan(q,n):
    t=sum(((-1)**k*Q(1,(2*k+1)*q**(2*k+1)) for k in range(n)),Q(0)); return t,t+Q(1,(2*n+1)*q**(2*n+1))
a0,a1=atan(5,10); b0,b1=atan(239,10)
assert piL<16*a0-4*b1<16*a1-4*b0<piU
mass=sum(map(abs,p)); real0=p[0]+p[1]+sum(map(abs,p[2:])); assert real0>0
def expU(r):
    assert 0<r<1
    t=Q(1); z=t
    for j in range(1,20): t=t*r/j; z+=t
    return z+t*r/20/(1-r/21)
def up(x,scale=10**15): return Q(-(-x.numerator*scale//x.denominator),scale)
def sqrtU(x,scale=10**15):
    a=x.numerator*scale**2; b=x.denominator; v=isqrt(a//b); return Q(v+(v*v*b<a),scale)
L=7*piL/64; W=5*piL/64
cosU=1-L**2/2+L**4/24
D=[Q(1)]+[Q(factorial(23),factorial(23-k))*comb(k-1,(k-1)//2)/W**k for k in range(1,13)]
rows=[]
for num in range(20,59):
    r=Q(num,1000); E=up(expU(r),10**12)
    m=up(sum(abs(v)*E**(2*j+1) for j,v in enumerate(p)))
    Ra=real0+m-mass; Rb=cosU+E-1
    if not(0<=Ra<1 and 0<=Rb<1): continue
    primary=sqrtU((1+m*m)/(1-Ra*Ra)); aux=up(((1+E*E)/(1-Rb*Rb))**2)
    M=up(piU/2*primary*aux)
    G=up(sum(comb(12,k)*D[k]*factorial(16-k)*M/r**(16-k) for k in range(13)),1)
    rows.append((G,r,E,m,Ra,Rb,primary,aux,M))
assert rows
G,r,E,m,Ra,Rb,primary,aux,M=min(rows)
nearSq=Q(sq,2048)
def tail(N):
    assert N>0 and N%2
    near=sqrtU(nearSq/Q(14*N**7),10**18); far=sqrtU(G**2/Q(62*N**31),10**18)
    return near,far,near+far
budget=Q(1478,10**9) # diagnostic rounded down; not proven head margin
out={'near_sum_sq':str(sq),'near_l2_upper':str(sqrtU(nearSq)), 'far_derivative_global_upper':str(G),'radius':str(r),'admissible_radii':len(rows),'density_bounds':{k:str(v) for k,v in zip(['exp','mass','primary_real','aux_real','primary_L1','aux_L1_four','kernel_abs'],[E,m,Ra,Rb,primary,aux,M])},'thresholds':[]}
for N in (161,403,601,801,1001,1201,1401,1603,2001):
    n,f,t=tail(N);out['thresholds'].append({'N':N,'near':str(n),'far':str(f),'total':str(t),'approx':float(t),'under_diagnostic_budget':t<budget})
lo,hi=1,4001
while hi-lo>2:
    mid=(lo+hi)//2;mid-=1-mid%2
    if tail(mid)[2]<budget:hi=mid
    else:lo=mid
out['first_odd_under_diagnostic_budget']=hi
assert tail(hi)[2]<budget<=tail(hi-2)[2]
print(json.dumps(out,indent=2))
