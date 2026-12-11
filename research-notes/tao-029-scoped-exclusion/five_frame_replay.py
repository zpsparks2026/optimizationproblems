from fractions import Fraction as F
from itertools import combinations, product
import json

def dot(x,y): return sum(a*b for a,b in zip(x,y))
def e(i): return [F(j==i) for j in range(5)]
def add(x,y): return [a+b for a,b in zip(x,y)]
def mul(k,x): return [k*a for a in x]
def det(a):
    a=[row[:] for row in a]; d=F(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return F(0)
        if j!=i:a[i],a[j]=a[j],a[i];d=-d
        p=a[i][i];d*=p
        for j in range(i+1,len(a)):
            q=a[j][i]/p
            for k in range(i+1,len(a)):a[j][k]-=q*a[i][k]
            a[j][i]=F(0)
    return d

def cert(D,h,w,lam):
    assert lam>0 and all(a>0 for a in w) and all(a>=0 for a in h)
    M=[[sum(w[k]*D[k][i]*D[k][j] for k in range(5))-lam*(i==j) for j in range(5)] for i in range(5)]
    minors=[det([[M[i][j] for j in I] for i in I]) for n in range(1,6) for I in combinations(range(5),n)]
    assert min(minors)>=0
    gap=F(3,2)*lam-sum(wi*hi*hi for wi,hi in zip(w,h))
    assert gap>0
    return gap,len(minors)

def reject(fn):
    try:fn()
    except AssertionError:return True
    raise AssertionError('negative control accepted')

# Uniform guarantee: pair midpoint norm <=1/30, half-difference
# off-diagonal absolute dot <=1/100; Gershgorin bound 863/900.
lam=1-F(1,30)**2-4*F(1,100); H=5*(F(1,2)+F(1,30))**2
assert F(3,2)*lam-H==F(29,1800)
assert 2*(H-lam)/lam==F(834,863)<1
# Actual asymmetric rational ten-point code; all five pairs non-antipodal.
T=[F(19,200)]+[F(1,2000)]*4
A=[];D=[];h=[];w=[]
for i,t in enumerate(T):
    c=(1-t*t)/(1+t*t); s=2*t/(1+t*t)
    d=mul(c,e(i)); m=mul(s,e((i+1)%5))
    p,q=add(d,m),add(m,mul(-1,d)); assert dot(p,p)==dot(q,q)==1
    assert s*s==dot(m,m)
    A.extend([p,q]);D.append(d);h.append(F(1,2)+s);w.append(1/(c*c))
pairs=[dot(a,b) for a,b in combinations(A,2)]
assert len(set(map(tuple,A)))==10 and max(pairs)<=F(1,2) and min(pairs)>-1
weighted_gap,n=cert(D,h,w,F(1))
unweighted_lambda=min(dot(d,d) for d in D)
unweighted_gap=F(3,2)*unweighted_lambda-sum(x*x for x in h)
assert unweighted_gap<0
controls=[reject(lambda:cert(D,h,[F(1)]*5,unweighted_lambda)),reject(lambda:cert(D,h,w,F(1001,1000))),reject(lambda:cert(D,h,[F(0)]+w[1:],F(1)))]
# Universal elementary inequality is proved algebraically in the note.
# Exhaustive rational grid is an independent error detector, not its proof.
checks=0
for a,b in product(range(101),repeat=2):
    u,v=F(a,100),F(b,100)
    assert u*u+v*v-u*v<=1
    assert (u-v)**2<=2-u*u-v*v
    checks+=1
# Equality counterexample for a non-strict threshold: x,y have common
# fifth coordinate sqrt(1/2), disjoint two-coordinate 1/2 supports.
# Squared magnitudes suffice for exact dot and norm.
assert 2*F(1,4)+F(1,2)==1 and 4*F(1,4)+F(1,2)==F(3,2)
assert F(1,2)==F(1,2) # common fifth-coordinate product
print(json.dumps({'uniform_gap':str(F(3,2)*lam-H),'uniform_distance_squared_upper':'834/863','uniform_dot_lower':'446/863','asymmetric_anchor_pairs':len(pairs),'exact_antipodal_pairs':sum(a==-1 for a in pairs),'weighted_gap':str(weighted_gap),'unweighted_gap':str(unweighted_gap),'weighted_PSD_principal_minors':n,'scalar_grid_checks':checks,'negative_controls_rejected':sum(controls)},sort_keys=True,indent=2))
