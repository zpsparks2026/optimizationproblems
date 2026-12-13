# Independent S012 exact component checks. Python 3 + SymPy. No float inputs.
from fractions import Fraction as F
from math import comb
import sympy as s
import json
def bern_check(poly, var, lo, hi, max_depth=35):
    p=s.Poly(poly,var)
    n=p.degree()
    coeff=[F(p.nth(k)) for k in range(n+1)]
    a=[sum((coeff[k]*comb(k,j)*lo**(k-j)*(hi-lo)**j for k in range(j,n+1)),F(0)) for j in range(n+1)]
    b=[sum((a[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F(0)) for i in range(n+1)]
    stack=[(b,0,lo,hi)]
    leaves=0;depth=0;low=None
    while stack:
        b,k,l,h=stack.pop()
        if min(b)>0:
            leaves+=1;depth=max(depth,k)
            low=min(b) if low is None else min(low,min(b))
            continue
        if b[0]<=0 or b[-1]<=0 or k>=max_depth:
            return {'pass':False,'witness_interval':[str(l),str(h)],'endpoint_signs':[str(b[0]),str(b[-1])]}
        rows=[b]
        for _ in range(n):
            rows.append([(a+b)/2 for a,b in zip(rows[-1],rows[-1][1:])])
        left=[r[0] for r in rows]
        right=[r[-1] for r in rows[::-1]]
        mid=(l+h)/2
        stack.extend([(right,k+1,mid,h),(left,k+1,l,mid)])
    return {'pass':True,'leaves':leaves,'depth':depth,'min_bernstein':str(low)}
Q=s.Rational
x,y=s.symbols('x y')
c=Q('49.42288923')
R=Q('0.97745823')
num=Q(95,2)+Q(165,2)*y+45*y*y+Q(135,2)*y**3
def sixth(c):
    return s.expand(c*c*(1+Q(3,2)*y*y)**3-Q(27,50)*num**2)
m=2+x*x
n=6+9*x*x+c*x**3
D=m-1
V=s.expand(n-m*m)
def rho_polys(R):
    L=s.expand((R*R*m-1)*D-(1-R*R)*V)
    P=s.expand(L*L-4*(1-R*R)**2*V*D)
    return L,P
L,P=rho_polys(R)
res={}
for name,pol,var,end in [('sixth',sixth(c),y,F(1)),('V',V,x,F(31,4)),('L',L,x,F(31,4)),('gap',P,x,F(31,4))]:
    q=bern_check(pol,var,F(0),end)
    assert q['pass']
    pp=s.Poly(pol,var)
    roots=int(pp.count_roots(0,Q(end.numerator,end.denominator)))
    assert roots==0 and pp.eval(0)>0 and pp.eval(Q(end.numerator,end.denominator))>0
    q['sturm_roots']=roots
    res[name]=q
yp=Q(5042613,10000000)
xp=Q(142128,100000)
badc=sixth(Q('49.42288922')).subs(y,yp)
Lb,Pb=rho_polys(Q('0.97745822'))
badl=Lb.subs(x,xp);badp=Pb.subs(x,xp)
assert badc<0 and badl>0 and badp<0
m0=m.subs(x,xp);n0=n.subs(x,xp)
u0=(n0-m0)/(m0-1);v0=u0-m0
assert u0>0 and v0>0 and u0*u0-4*v0>0 and 1-u0+v0<0
res['controls']={'sixth_counterexample_y':str(yp),'sixth_gap':str(badc),'rho_counterexample_x':str(xp),'rho_gap':str(badp),'two_point_roots_positive_and_bracket_1':True}
a,d,Y=s.symbols('a d Y')
assert s.expand((Y*Y-a*Y+d)**2*(Y*Y+2*a*Y+a*a+d)-(Y**6+(-2*a*a+3*d)*Y**4+(a**4-a*a*d+3*d*d)*Y**2-2*a**3*d*Y+d*d*(a*a+d)))==0
u=a*a-2*d;v=d*d;mm=u-v;nn=u*mm-v
top=nn+(-2*a*a+3*d)*mm+(a**4-a*a*d+3*d*d)+d*d*(a*a+d)
assert s.factor(top-2*a*a*d*(1+d))==0
e0,de,ell,beta,B,t,C=s.symbols('e0 de ell beta B t C',real=True)
e=e0+de
old=t*t-2*(1+de)*ell*t+C+de*(1+ell*ell)-2*e0*(B-beta/e0)**2
new=(1-de)*t*t-2*ell*t+C+de-2*e0*(B-beta/e0)**2-4*de*B*B
assert s.factor(old-new-de*((t-ell)**2+4*B*B))==0
assert s.factor((-2*e0*(B-beta/e)**2)-(-2*e*(B-beta/e)**2)-2*de*(B-beta/e)**2)==0
a1,a2,b1,b2,w=s.symbols('a1 a2 b1 b2 w',real=True)
aa=(1-w)*a1+w*a2;bb=(1-w)*b1+w*b2
term=(1-w)*(-2*a1*B*B+4*b1*B)+w*(-2*a2*B*B+4*b2*B)
assert s.factor(term-(-2*aa*(B-bb/aa)**2+2*bb*bb/aa))==0
res['identities']='sextic expansion, sharp moment expression, old/new transfer differences, weighted square completion'
print(json.dumps(res,indent=2))
