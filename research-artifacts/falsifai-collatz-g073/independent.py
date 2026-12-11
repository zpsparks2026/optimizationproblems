# Independently implemented local arithmetic check; same actor, no native receipt.
import json
from fractions import Fraction as F
from math import gcd,prod
from itertools import product
from functools import lru_cache

J=32768;D=1024;B=F(21,50);ETA=1-F(1,2**30)
# Separate exact normalized logarithm routine. ln3 directly (z=1/2).
def ln_pair(a,b,S):
    assert b<=a<=3*b
    if a==b:return 0,0
    v,w=a-b,a+b;v2,w2=v*v,w*w
    # update individual series terms via recurrence including odd denominator.
    l=2*S*v//w;h=(2*S*v+w-1)//w;i=1;L=U=0
    while h>2:
        L+=l;U+=h
        l=l*v2*i//(w2*(i+2));h=(h*v2*i+w2*(i+2)-1)//(w2*(i+2));i+=2
    # remaining exact term <=2 units and successive ratio <=1/4.
    return L,U+3

def log_up(v):
    q=F(v);a,b=q.numerator,q.denominator;k=a.bit_length()-b.bit_length()
    if q<F(2)**k:k-=1
    q/=F(2)**k;S=1<<160
    return F(k)+F(ln_pair(q.numerator,q.denominator,S)[1],ln_pair(2,1,S)[0])
# forbidden run recurrence and exhaustive control through length 15.
counts=[1,2,4,7] # overwritten independently by final-run composition
end=[[0]*69 for _ in range(2)]
for n in range(1,69):
    for s,maxrun in [(0,2),(1,3)]:
        end[s][n]=int(n<=maxrun)+sum(end[1-s][n-l] for l in range(1,min(n-1,maxrun)+1))
    if n<=15:
        assert end[0][n]+end[1][n]==sum('000' not in ''.join(w) and '1111' not in ''.join(w) for w in product('01',repeat=n))
C=end[0][68]+end[1][68];assert C==24589469950191200
# strict log upper check via independent term rounding.
eps=F(401*C,100*2**69);assert 1+log_up(F(401,300))+eps<F(71,50)
assert 2**71<3**50 and 3**12>2**19
# Verify Gibbs prices without huge rational sum: common integer denominator, exact integer polynomial.
ks=[F(1),F(2*D,D-1),F(4*D*D,(D-1)**2),F(6*D*D,(D-1)*(D-2))];h=[0,F(1),F(91,50),F(123,50),F(29,10)]
for r,n,a in [(2,3,87169),(3,7,93265),(4,13,96232)]:
    z=F(sum(a**(i*i)*100000**(n*n-i*i) for i in range(-n,n+1,2)),100000**(n*n))
    assert log_up(z)+sum(ks[:r])*log_up(F(100000,a))<h[r]
# check entire p-grid at all slab endpoints and kink, plus 20001 interior rational controls.
assert 3*D*128*J*2**30<2**J
assert 3*((F(31,6)*(J+1)+6)*12/19+2)<128*J
slabs=[(1,F(1),F(5,2)),(2,F(5,2),F(19,5)),(3,F(19,5),F(9,2)),(4,F(9,2),F(31,6))]
minimum=None;grid=0
for r,a,b in slabs:
    if r>1:assert (a-r)*J>2*r+1
    F0=prod(1+2**(s+6)*D**(s+1) for s in range(r-1))
    loss=r*(1+23)+(F0-1).bit_length()+(2*r+1 if r>1 else 0)
    points=set([a,b]+[F(r+1)]*(a<r+1<b));points.update(a+(b-a)*F(i,5000) for i in range(5001))
    for p in points:
        low=J*(1 if r==1 else min(r,p-1))-loss
        up=B/ETA*h[r]*((p*(J+1)+6)*12/19+1)
        v=low-up;assert v>0
        minimum=v if minimum is None else min(minimum,v);grid+=1
# Finite bridge using distinct exact integer CF endpoint and slightly different band schedule.
S=1<<(2*(J+160)+256);l2=ln_pair(2,1,S);l3=ln_pair(3,1,S)
assert l2[0]*100>69*S
A,D0,E,F0=103768467013,65470613321,217976794617,137528045312
assert E*D0-A*F0==1 and A*l2[1]<D0*l3[0] and E*l2[0]>F0*l3[1]
assert F0>2**32 and 100*F0*2**32<207*2**68
# integer Euclidean algorithm on upper ratio, exact checks for each selected pair.
A,Z=l3[1],l2[0];u0,u1,v0,v1=0,1,1,0
L0,L1=-l3[1],l2[0];H0,H1=-l3[0],l2[1]
prev=None;j=32;u=min(J,max(j+1,(11*j)//10));nb=0;ng=0;mingap=None
while Z and j<J:
    c,A,Z=A//Z,Z,A%Z
    p,q=c*u1+u0,c*v1+v0;u0,u1,v0,v1=u1,p,v1,q
    lo,hi=c*L1+L0,c*H1+H0;L0,L1,H0,H1=L1,lo,H1,hi
    assert lo>0 or hi<0;s=1 if lo>0 else -1
    if prev:
        pp,qq,ss=prev;assert s==-ss
        while j<J and qq>2**(u+1):
            assert q>qq and abs(pp*q-p*qq)==1
            assert (pp*l2[0]>qq*l3[1] if ss==1 else pp*l2[1]<qq*l3[0])
            assert (p*l2[0]>q*l3[1] if s==1 else p*l2[1]<q*l3[0])
            ell=(12*(u+qq.bit_length()+2)+18)//19
            gap=50*j-50*(3*(ell+1)).bit_length()-21*(ell+1)
            assert gap>0,(j,u,gap)
            mingap=gap if mingap is None else min(mingap,gap);nb+=1;j=u;u=min(J,max(j+1,11*j//10))
    prev=p,q,s;ng+=1
assert j==J
print(json.dumps({'word_count':C,'exhaustive_controls_through_length':15,'tail_grid':grid,'minimum_tail_bits_floor':minimum.numerator//minimum.denominator,'finite_bands':nb,'convergents':ng,'minimum_finite_gap_in_50ths':mingap},indent=2))
