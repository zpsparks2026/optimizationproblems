"""Exact fifth-degree exterior integrand lower polynomial; no external data."""
from fractions import Fraction as F
from math import comb, prod, factorial
import json

# Coefficients in increasing degree of x, and nonnegative quotient in s.
P = [F(252014375,4076863488), F(8067109375,110075314176),
     -F(21970703125,1486016741376), F(1237568359375,4458050224128),
     -F(29134521484375,80244904034304), F(2282342529296875,6499837226778624)]
Q = [974357682944,4857616062080,11792926181600,17697005337000,
     17608034221875,11733946237500,5064825531250,1285415312500,146069921875]
DEN = 6499837226778624

def mul(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): out[i+j]+=x*y
    return out

def power(a,n):
    p=[F(1)]
    for _ in range(n): p=mul(p,a)
    return p

def check_poly(p):
    # 1-(1+s)^4 P(1-s^2) = (5s-4)^6 Q(s)/DEN.
    z=[F(0)]*11
    for i,c in enumerate(p):
        for j,t in enumerate(power([1,0,-1],i)): z[j]+=c*t
    lhs=[-x for x in mul(power([1,1],4),z)]; lhs[0]+=1
    rhs=mul(power([-4,5],6),[F(v,DEN) for v in Q])
    return lhs==rhs and all(x>0 for x in Q)

assert check_poly(P)
mut=P.copy(); mut[0]+=F(1,10**15)
assert not check_poly(mut)
# At s=4/5 the mutated lower polynomial is strictly too high.
a=F(9,25); assert sum(c*a**i for i,c in enumerate(mut))>F(625,6561)

# Pinned crop ceiling and external provisional exact comparator from the parent public proof.
L=F(3655185507559476189842074227,1125899906842624000000000000)
C=F(953508762529962502477561014205553,1518750000000000000000000000000000)
PI_LO=F(314159265358979323846,10**20)
def atan_bracket(k,n=40):
    p=sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
    r=p+F((-1)**n,(2*n+1)*k**(2*n+1))
    return min(p,r),max(p,r)
p5,p239=atan_bracket(5),atan_bracket(239)
assert PI_LO < 16*p5[0]-4*p239[1]
assert 9*PI_LO**2/8>L

# Base and seven already-certified thresholds: omit E=1, not a new geometry assumption.
thresholds=[(F(0),None),(F(1,5),F(19,40)),(F(2,5),F(93,200)),
 (F(3,5),F(451,1000)),(F(4,5),F(87,200)),(F(23,25),F(211,500)),
 (F(26,25),F(407,1000)),(F(27,25),F(77,200))]

def compute(E,z):
    T=(40+E)/25
    D=[T-F(2*i,i+1) for i in range(4)]; delta=D[-1]
    b=[delta/d for d in D]; c=[b[0]]+[b[i]-b[i-1] for i in range(1,4)]
    assert all(v>0 for v in c) and sum(c)==1
    # Raw moments using nested tail sums of a uniform Dirichlet(1,1,1,1).
    m=[]; terms=0
    for p in range(6):
        total=F(0)
        for i in range(p+1):
            for j in range(p-i+1):
                for k in range(p-i-j+1):
                    l=p-i-j-k; terms+=1
                    total+=comb(p,i)*comb(p-i,j)*comb(p-i-j,k)*c[0]**l*c[1]**i*c[2]**j*c[3]**k*F(6,(2*k+1)*(2*j+2*k+2)*(2*i+2*j+2*k+3))
        m.append(total)
    floor=delta**4/prod(D)*sum(x*y for x,y in zip(P,m))
    eta=None
    if z is not None:
        # Recheck the exact threshold-specific pivot and concavity corner guards.
        def B(h):return F(2*(h-1),h)+E/h**2+E**2*F(2*h-4,h)/(4*h*h*(2-E/2))
        B3,B4=B(3),B(4)
        assert B3<F(3,2) and B4<F(8,5)
        lo=(F(3,2)-B3)/(T-B3); hi=(B4-F(4,3))/(T-F(4,3))
        assert 0<lo<=hi<1 and min(lo*(1-lo),hi*(1-hi))>z*z
        eta=z/(F(3,2)+2*z)
    return dict(T=T,z=z,eta=eta,m=m,F=floor,terms=terms)

rows=[compute(E,z) for E,z in thresholds]
assert all(0<x['F']<y['F'] for x,y in zip(rows,rows[1:]))
assert all(x['eta']>=y['eta'] for x,y in zip(rows[1:],rows[2:]))
q=rows[0]['F']+sum(y['eta']*(y['F']-x['F']) for x,y in zip(rows,rows[1:]))
upper=(PI_LO**2/2)*(1-q)/(9*PI_LO**2/8-L)
rounded=F(627824604292,10**12)
assert upper<rounded<C
# Removing any one of the seven share thresholds fails to beat C for this fixed polynomial.
for j in range(1,len(rows)):
    r=rows[:j]+rows[j+1:]
    qq=r[0]['F']+sum(y['eta']*(y['F']-x['F']) for x,y in zip(r,r[1:]))
    assert (PI_LO**2/2)*(1-qq)/(9*PI_LO**2/8-L)>C
out=dict(polynomial=P,quotient=Q,denominator=DEN,rows=rows,q=q,upper=upper,rounded=rounded,comparator=C,margin=C-rounded,terms=sum(r['terms'] for r in rows),controls=9)
print(json.dumps(out,default=str,indent=2))
