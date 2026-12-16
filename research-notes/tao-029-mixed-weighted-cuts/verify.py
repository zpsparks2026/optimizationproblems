from sympy import Poly, Rational as R, symbols
from itertools import combinations_with_replacement, accumulate
from math import ceil
x=symbols('x')
P=[Poly(1,x,domain='QQ'),Poly(x,x,domain='QQ')]
for k in range(1,10):
    P.append((P[k]*Poly((2*k+3)*x,x)-k*P[k-1]).mul_ground(R(1,k+3)))
T=[-R(a,100) for a in [60,65,70,72,73]]
ends=[R(-1)]+sorted(T)+[R(1,2)]
certs=[
 (41,(0,0,1,1,1),9,[407300117,1368598595,4052645131,3416561345,4838690247,0,0,0,0,2205317062]),
 (41,(1,0,1,1,1),61,[423819496,981360247,3967036189,2546644064,4593930126,0,0,0,0,1773875374,161311527]),
 (41,(1,1,1,1,1),76,[529776870,1226700308,4958795236,3183305080,5742412657,0,0,0,0,2217344218,201639408]),
 (41,(0,0,1,2,0),9,[407300117,1368598595,4052645131,3416561345,4838690247,0,0,0,0,2205317062]),
 (43,(0,1,1,1,1),67,[472089432,1297947935,4557597783,3334663085,5331256170,0,0,0,0,2219911925]),
 (43,(1,0,1,1,1),82,[429009555,1008202624,4047854622,2641678739,4679131128,0,0,0,0,1794508290,65184640]),
 (43,(0,0,1,0,2),27,[407300510,1368627115,4052691455,3416676857,4838754695,0,0,0,0,2205078108]),
]
for N,w,B,c0 in certs:
    c=[R(a,10**9) for a in c0];assert min(c)>=0
    f=sum((p.mul_ground(a) for p,a in zip(P,c)),Poly(0,x,domain='QQ'))
    for a,b in zip(ends,ends[1:]):
        g=f-Poly(sum(v for t,v in zip(T,w) if (a+b)/2<t),x)
        assert g.eval(a)<0 and g.eval(b)<0 and g.count_roots(a,b)==0
    assert ceil(R(N,2)*(N*c[0]-sum(c)))==B
V=list(combinations_with_replacement(range(6),2)); idx={a:i+6 for i,a in enumerate(V)}
def D(j,k):return idx[tuple(sorted((j,k)))]
def h(w):return [0]+list(accumulate(w))
def row(i,j):
    N,w,B,_=certs[i];r=[0]*27
    if N==43:
        assert j is None;r[:6]=h(w);return r,B
    r[j]=-B
    for k,v in enumerate(h(w)):r[D(j,k)]+=v
    return r,0
terms=[(0,2,R(9,4)),(1,5,R(9,4)),(2,3,R(237,304)),(2,4,R(159,152)),(3,1,R(5,4)),(4,None,R(9)),(5,None,R(45,4)),(6,None,R(75,4))]
a=[R(0)]*27;b=R(0)
for i,j,m in terms:
    assert m>=0;r,s=row(i,j);a=[u+m*v for u,v in zip(a,r)];b+=m*s
u=h((0,0,2,1,0));v=h((2,1,0,0,0));obj=[0]*27
for j,k in V:obj[D(j,k)]=u[j]*v[k]+(u[k]*v[j] if j!=k else 0)
assert all(x<=y for x,y in zip(a,obj));assert b==R(8127,4) and ceil(b)==2032
print('7 rational polynomials, 42 continuous intervals, 27 dual coefficients; exact bound',b,'=>',ceil(b))
