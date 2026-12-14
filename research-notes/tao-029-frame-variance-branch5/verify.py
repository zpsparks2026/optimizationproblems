from fractions import Fraction as F
from math import comb
C0=F('-2641199/25000000')
W=F('56222271/100000000')
C={1:F('9618947/20000000'),3:F('138513681/100000000'),4:F('14153067/12500000'),5:F('63045289/100000000'),9:F('3991219/25000000'),10:F('332079/100000000')}
def add(a,b):
 return [(a[i] if i<len(a) else F(0))+(b[i] if i<len(b) else F(0)) for i in range(max(len(a),len(b)))]
def scale(a,c):return [x*c for x in a]
P=[[F(1)],[F(0),F(1)]]
for k in range(1,10):P.append(scale(add([F(0)]+scale(P[-1],2*k+3),scale(P[-2],-k)),F(1,k+3)))
assert P[2]==[F(-1,4),F(0),F(5,4)] and all(sum(p)==1 for p in P)
def poly(w):
 p=add([C0-F(5,8)*w],scale(P[2],-1))
 for k,c in C.items():p=add(p,scale(P[k],-c))
 return p
def bern(p,l,u):
 n=len(p)-1
 a=[sum(p[k]*comb(k,j)*l**(k-j)*(u-l)**j for k in range(j,n+1)) for j in range(n+1)]
 return [sum(a[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def prove(p,l,u,d=0):
 b=bern(p,l,u)
 if min(b)>0:return [(l,u,min(b))]
 assert d<24
 m=(l+u)/2
 return prove(p,l,m,d+1)+prove(p,m,u,d+1)
assert all(x>=0 for x in C.values()) and W>=0
U=F(4,5)*43*(1+sum(C.values()))+F(8,5)*comb(43,2)*C0
assert U==F('381127963/31250000')
cover=prove(poly(W),F(-1),F(-99,100))+prove(poly(F(0)),F(-99,100),F(1,2))
assert cover[0][0]==-1 and cover[-1][1]==F(1,2) and all(a[1]==b[0] for a,b in zip(cover,cover[1:]))
cap=U-6*W
assert cap==F('2205689639/250000000')<9
# Mutation: increasing the bonus by 1/1000 is invalid at the included threshold.
t=F(-99,100);assert sum(x*t**i for i,x in enumerate(poly(W+F(1,1000))))<0
print('leaves',len(cover),'minimum Bernstein coefficient',min(x[2] for x in cover))
print('U',U,'Q cap at C>=6',cap,'strict gap',9-cap)
