import json
from math import factorial
import sympy as s

f,a,b,x,y,z,w=s.symbols('f a b x y z w')

def audit(e=27,split=True,t=309):
    E=s.Rational(e,25); D=12-3*f
    Da=(s.Rational(8,3)-f/9+a/3)*D-(a+f/3)**2
    Db=Da.subs(a,b)
    N=(s.Rational(2,3)+(a+b)/6-f/9)*D+(a+f/3)*(b+f/3)
    H=f+a+b
    lower=(s.Rational(2,3)-E/2+s.Rational(7,18)*H)*D-H**2/4
    P=s.expand(s.Rational(t,1000)**2*Da*Db-N**2)
    sub={f:E*x,a:E*(y+z/2) if split else E*y,b:E*z/2 if split else E*z}
    rows={}
    for name,expr in [('turn',P),('Da',Da),('Db',Db),('N',N),('dot_lower',lower)]:
        p=s.Poly(expr.subs(sub, simultaneous=True),x,y,z);n=p.total_degree()
        h=s.Poly(sum(c*x**i*y**j*z**k*(x+y+z+w)**(n-i-j-k) for (i,j,k),c in p.terms()),x,y,z,w)
        vals=[]
        for i in range(n+1):
            for j in range(n+1-i):
                for k in range(n+1-i-j):
                    l=n-i-j-k;idx=(i,j,k,l)
                    c=h.coeff_monomial(x**i*y**j*z**k*w**l)
                    vals.append((c*s.Rational(factorial(i)*factorial(j)*factorial(k)*factorial(l),factorial(n)),idx))
        v,idx=min(vals)
        rows[name]={'degree':n,'coefficients':len(vals),'min':f'{v.p}/{v.q}','at':list(idx),'nonpositive':sum(bool(q<=0) for q,_ in vals)}
    return rows

if __name__=='__main__':
    r=audit(); assert all(x['nonpositive']==0 for x in r.values())
    u=audit(split=False)['turn']; l=audit(t=308)['turn']; e=audit(e=28)['turn']
    assert u['nonpositive']==1 and s.Rational(l['min'])<0 and s.Rational(e['min'])<0
    print(json.dumps({'rows':r,'unsplitControl':u,'lowerThresholdControl':l,'expandedDomainControl':e},indent=2))
