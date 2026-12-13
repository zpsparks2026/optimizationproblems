"""Independent symbolic Taylor and homogeneous Dirichlet moment expansion."""
from fractions import Fraction as F
from math import factorial, prod
import sympy as s
import json
x,y=s.symbols('x y'); center=s.Rational(9,25)
f=(1+s.sqrt(1-x))**-4
P=s.Poly(s.expand(sum(s.diff(f,x,i).subs(x,center)/s.factorial(i)*(x-center)**i for i in range(6))),x)
qpoly=s.Poly(s.cancel((1-(1+y)**4*P.as_expr().subs(x,1-y*y))/(5*y-4)**6),y)
assert qpoly.degree()==8 and all(c>0 for c in qpoly.all_coeffs())
p=[F(str(P.nth(i))) for i in range(6)]
# Direct homogeneous monomial expansion in four barycentric coordinates.
E=[F(0),F(1,5),F(2,5),F(3,5),F(4,5),F(23,25),F(26,25),F(27,25)]
z=[F(19,40),F(93,200),F(451,1000),F(87,200),F(211,500),F(407,1000),F(77,200)]
eta=[a/(F(3,2)+2*a) for a in z]
rows=[]; operations=0
for e in E:
    t=(40+e)/25; d=[t-F(2*i,i+1) for i in range(4)]; delta=d[3]
    a={}
    for i in range(4):
        for j in range(4):
            key=tuple(int(k==i)+int(k==j) for k in range(4))
            a[key]=a.get(key,F(0))+delta/max(d[i],d[j])
    mon={(0,0,0,0):F(1)}; moments=[]
    for n in range(6):
        moments.append(sum(v*F(6*prod(factorial(k) for k in key),factorial(2*n+3)) for key,v in mon.items()))
        if n==5:break
        nxt={}
        for u,v in mon.items():
            for k,w in a.items():
                key=tuple(i+j for i,j in zip(u,k));nxt[key]=nxt.get(key,F(0))+v*w;operations+=1
        mon=nxt
    rows.append(dict(T=t,m=moments,F=delta**4/prod(d)*sum(a*b for a,b in zip(p,moments))))
q=rows[0]['F']+sum(h*(b['F']-a['F']) for h,a,b in zip(eta,rows,rows[1:]))
pi=F(314159265358979323846,10**20); L=F(3655185507559476189842074227,1125899906842624000000000000)
upper=(pi*pi/2)*(1-q)/(9*pi*pi/8-L)
assert upper<F(627824604292,10**12)<F(953508762529962502477561014205553,1518750000000000000000000000000000)
print(json.dumps(dict(polynomial=p,quotient=[F(str(qpoly.nth(i))) for i in range(9)],rows=rows,q=q,upper=upper,operations=operations),default=str,indent=2))
