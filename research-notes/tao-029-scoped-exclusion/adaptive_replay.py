from fractions import Fraction as F
from itertools import permutations, product, combinations
lo=F(2236067977499,10**12); hi=lo+F(1,10**12)
assert lo*lo<5<hi*hi
# Exact replay of published ternary cone, independent of its JS implementation.
for k in product((-1,0,1),repeat=5):
    N=sum(x*x for x in k); A=sum(k[i]*k[(i+1)%5] for i in range(5)); D=sum(k[i]*k[(i+2)%5] for i in range(5))
    assert min(3*N+A+D+lo*(D-A),3*N+A+D+hi*(D-A))>=F(N,4)
# Independent cut bound from the published fixed radius proof.
wa=F(1267,2000); wb=F(2941,2000)
for s in product((-1,1),repeat=5):
    assert sum(wa*(s[i]-s[(i+1)%5])**2+wb*(s[i]-s[(i+2)%5])**2 for i in range(5))<=4*(2*wa+4*wb)
# Exact baseline lower bound: unnormalized D5 roots, squared norms 2.
roots=[]
for i,j in combinations(range(5),2):
    for a,b in product((-1,1),repeat=2):
        v=[0]*5; v[i]=a; v[j]=b; roots.append(v)
assert len(roots)==40 and all(sum(x*x for x in v)==2 for v in roots)
assert all(sum(x*y for x,y in zip(u,v))<=1 for u,v in combinations(roots,2))
# Strict extension witness; G=(1-t)Q^T Q+tI; rank 5 by t>0.
k=[-11,687,3234,-2359,-697]; q=[((1-F(x,1000)**2)/(1+F(x,1000)**2),2*F(x,1000)/(1+F(x,1000)**2)) for x in k]; t=F(9,1000)
assert 0<t<1 and all(sum(x*x for x in v)==1 for v in q)
G=[[(1-t)*sum(x*y for x,y in zip(q[i],q[j]))+(t if i==j else 0) for j in range(5)] for i in range(5)]
assert all(G[i][i]==1 for i in range(5)) and all(G[i][j]<=F(1,2) for i,j in combinations(range(5),2))
E=sum(g**4-g*g/4 for row in G for g in row)-F(25,4); U=sum(g*g for row in G for g in row)
assert 0<E<F(1,500) and F(27,10)**2<U-5<9

def T(p,sg,r):
    a=(r-1)/4; b=-(r+1)/4
    return 5-F(2,5)*sum((1 if i==j else a if (i-j)%5 in (1,4) else b)*G[p[i]][p[j]]*sg[i]*sg[j] for i in range(5) for j in range(5))

def margin(s,T,W):
    A=20+19*s; D=20*(1+1/s); B=F(3,5)*(35-U)-F(21,5)*A*T-F(8,5)*D*E; C=F(3,5)*(W+A*T)
    return B-C*C/(F(8,3)*D)

best=None; n=0
for p in permutations(range(5)):
    for sg in product((-1,1),repeat=5):
        tl=min(T(p,sg,lo),T(p,sg,hi)); assert tl>=0
        z=margin(F(2),tl,F(27,10)); assert z<-F(9,100)
        best=z if best is None else max(best,z); n+=1
th=max(T(range(5),(1,)*5,lo),T(range(5),(1,)*5,hi))
new=margin(F(1,2),th,F(3)); assert new>F(13,2)
# Sharp scalar equality control: b=40/sqrt(19), w=sqrt(19), u=1, a=60.
b2=F(1600,19); e2=F(20); m=3600+b2
assert F(59,2)*b2+60*e2==m
assert (F(59,2)-F(1,100))*b2+60*e2<m
assert F(59,2)*b2+(60-F(1,100))*e2<m
print('ternary=243 cut=32 D5_pairs=780 signed_permutations='+str(n))
print('old best upper approx',float(best),'new lower approx',float(new),'exact strict thresholds -9/100 and 13/2')
print('sharp equality and two corrupted coefficients: passed')
