"""Exact direct polynomial certificate for QMC scalar inequality.
Requires the Hermite lower coefficients certified in the pinned prior coefficient proof.
No floating point decisions, numerical roots, or adaptive subdivision.
"""
from fractions import Fraction as Q
from math import comb, factorial, lcm
import json
U=[843775272478878,86648646257136,28270417865409,13214467566529]
T=[720495566241476,135591426336315,46948152385052,23959632099996]
R=[785398163397448,98174770424681,36815538909255,19174759848570]
A=Q(939882886791,10**12); B=Q(352136337233,10**12); L=Q(31,500)
ALPHA=Q(6257,10000)

def add(*ps):
    p=[Q(0)]*max(map(len,ps))
    for a in ps:
        for i,v in enumerate(a):p[i]+=v
    return p

def mul(p,q):
    a=[Q(0)]*(len(p)+len(q)-1)
    for i,v in enumerate(p):
        for j,w in enumerate(q):a[i+j]+=v*w
    return a

def scale(p,c):return [v*c for v in p]

def herm(cs,parity):
    # Direct binomial expansion x=(1+2t^2)/3.
    return add(*([Q(cs[j]*comb(n,i//2)*2**(i//2),10**15*3**n) if i%2==0 else Q(0)
                  for i in range(2*n+1)] for j in range(len(cs)) for n in [2*j+parity]))

def margin(alpha=ALPHA,k=4):
    assert 0<A<=sum(((-L)**j/Q(factorial(j)) for j in range(8)),Q(0))
    assert B>0 and B*B<=2*L
    # Sine^2/(2y) >= 1-y+2y^2/3-y^3/3 >= (1-y/2)^2 on 0<=y<=L.
    assert 0<L<1 and Q(5,12)-L/3>0
    c=scale([1,0,L,0,L*L/2,0,L**3/6],A)
    sine=scale([0,1,0,-L/2],B)
    u,v,w=herm(U[:k],1),herm(T[:k],0),herm(R[:k],1)
    return add([1-2*alpha,0,-2*alpha],mul(mul(c,c),u),mul(mul(c,sine),add(v,w)))

def bern_direct(p,a,b):
    # Taylor/power coefficients on [a,b], then Bernstein conversion.
    n=len(p)-1
    q=[sum((p[j]*comb(j,i)*a**(j-i)*(b-a)**i for j in range(i,n+1)),Q(0)) for i in range(n+1)]
    return [sum((q[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1)),Q(0)) for i in range(n+1)]

def bern_integer(p,a,b):
    # Independent integer expansion, a and b share a dyadic denominator.
    n=len(p)-1; D=lcm(*(v.denominator for v in p)); pc=[int(v*D) for v in p]
    m=lcm(a.denominator,b.denominator); A0=int(a*m); W=int((b-a)*m)
    q=[sum(pc[j]*comb(j,i)*A0**(j-i)*W**i*m**(n-j) for j in range(i,n+1)) for i in range(n+1)]
    C=lcm(*(comb(n,j) for j in range(n+1)))
    return [Q(sum(q[j]*comb(i,j)*(C//comb(n,j)) for j in range(i+1)),D*m**n*C) for i in range(n+1)]

def floor15(v):return (v*10**15).__floor__()

if __name__=='__main__':
    p=margin(); intervals=[(Q(0),Q(1,2)),(Q(1,2),Q(3,4)),(Q(3,4),Q(1))]
    assert intervals[0][0]==0 and intervals[-1][1]==1
    assert all(x[1]==y[0] for x,y in zip(intervals,intervals[1:]))
    rows=[]
    for a,b in intervals:
        u=bern_direct(p,a,b);v=bern_integer(p,a,b)
        assert u==v and min(u)>0
        rows.append({'a':str(a),'b':str(b),'n':len(u),'min_floor_1e15':floor15(min(u)),'argmin':u.index(min(u))})
    c2=A*A; pu=sum((Q(v,10**15)*Q(1,3)**(2*j+1) for j,v in enumerate(U)),Q(0))
    other=[1+c2*pu-2*ALPHA,(1+c2)/2-ALPHA,(1+c2)/2+c2*Q(U[0],10**15)/5-ALPHA*Q(8,5),c2-ALPHA,c2-Q(1,3),3*ALPHA-1-3*L/2]
    assert min(other)>0
    controls={'overshoot_0.62571_boundary':floor15(margin(Q(62571,100000))[0]),'three_coeff_boundary':floor15(margin(k=3)[0])}
    assert all(v<0 for v in controls.values())
    # Deliberately perturb one polynomial coefficient so both arithmetic routes see failure.
    bad=p[:];bad[0]-=Q(1,100000)
    assert bern_direct(bad,Q(0),Q(1,2))[0]<0 and bern_integer(bad,Q(0),Q(1,2))[0]<0
    print(json.dumps({'ideal':str(ALPHA),'candidate':'62569/100000','degree':len(p)-1,'cells':rows,'exact_coefficient_matches':sum(r['n'] for r in rows),'other_region_margin_floor_1e15':[floor15(v) for v in other],'negative_controls':controls,'perturbed_polynomial_rejected':True,'scope':'conditional on prior Hermite coefficient enclosures and conventional operator/algorithm proof; local exact arithmetic, not native or kernel'},indent=2))
