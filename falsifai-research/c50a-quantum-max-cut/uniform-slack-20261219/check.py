from fractions import Fraction as F
from math import comb, factorial
import json

# Exact integer lower coefficients, source blob 3c0b78676eb884b600cf7275692d8cf0f5069299
U=[843775272478878,86648646257136,28270417865409,13214467566529,7407573464252,4638408355714,3129944890889,2229252923239,1654000195589,1267145331070,996142259750]
T=[720495566241476,135591426336315,46948152385052,23959632099996,14549249078194,9770807340983,7010824911703,5272620271026,4107411696986,3288489055610,2691171073891]
R=[785398163397448,98174770424681,36815538909255,19174759848570,11744540407249,7927564774893,5709734153345,4307790499622,3365461327830,2701717565952,2216636457520]
S=10**15
l=F(3081,50000); alpha=F(62579,100000); delta=F(1,10**6)
a=F(94024011015621,10**14); b=F(351055551159641,S)
def exp_lo(t): return sum(((-t)**j/factorial(j) for j in range(16)), F(0))
assert 0<l<F(1,16) and a<=exp_lo(l) and b*b<=2*l
assert 1-l/2-l**3/16>0
assert F(79,2880)-F(53,2880)*l-l*l/256>0
assert sum(U)<=S and sum(T)<=S and sum(R)<=S

def add(*ps):
    out=[F(0)]*max(map(len,ps))
    for p in ps:
        for i,c in enumerate(p): out[i]+=c
    return out

def scale(p,c): return [c*x for x in p]
def mul(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): out[i+j]+=x*y
    return out

def comp(p,q):
    out=[F(0)]
    for c in reversed(p): out=add(mul(out,q),[c])
    while len(out)>1 and not out[-1]:out.pop()
    return out

def evalp(p,x):
    v=F(0)
    for c in reversed(p):v=v*x+c
    return v

def parity(cs,odd):
    p=[F(0)]*(2*len(cs)-1+odd)
    for i,c in enumerate(cs):p[2*i+odd]=F(c,S)
    return p

u,t,r=parity(U,1),parity(T,0),parity(R,1)
y=[0,0,l];x=[F(1,3),0,F(2,3)]
c=scale(comp([F(1,factorial(j)) for j in range(6)],y),a)
d=scale(mul([0,1],comp([1,F(-1,2),F(5,24),F(-1,16)],y)),b)
p=add([1-2*alpha-delta,0,-2*alpha],mul(mul(c,c),comp(u,x)),mul(mul(c,d),add(comp(t,x),comp(r,x))))
while not p[-1]: p.pop()
n=len(p)-1
assert n==62
# Standard normalized Bernstein coordinates, then exact midpoint de Casteljau.
B=[sum((p[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F(0)) for i in range(n+1)]
def split(b):
    row=b[:]; L=[row[0]]; R=[row[-1]]
    while len(row)>1:
        row=[(v+w)/2 for v,w in zip(row,row[1:])]
        L.append(row[0]);R.append(row[-1])
    return L,R[::-1]
stack=[(F(0),F(1),B,0)]; leaves=[]; visits=0
while stack:
    x0,x1,v,k=stack.pop();visits+=1
    if min(v)>0:
        leaves.append((x0,x1,v));continue
    assert k<20
    lft,rgt=split(v);m=(x0+x1)/2
    stack.extend([(m,x1,rgt,k+1),(x0,m,lft,k+1)])
assert leaves[0][0]==0 and leaves[-1][1]==1
assert all(leaves[i][1]==leaves[i+1][0] for i in range(len(leaves)-1))
# For each accepted cell compare the de Casteljau representation to direct power evaluation.
checks=0
for x0,x1,v in leaves:
    for k in range(9):
        q=F(k,8)
        value=sum((v[i]*comb(n,i)*q**i*(1-q)**(n-i) for i in range(n+1)),F(0))
        assert value==evalp(p,x0+(x1-x0)*q);checks+=1
# Degree+1 sample checks are not used as the positivity argument; subdivision identity is algebraic.
# Full independent inverse coefficient match on every cell.
for x0,x1,v in leaves:
    for j in range(n+1):
        lhs=comb(n,j)*sum(((-1)**(j-i)*comb(j,i)*v[i] for i in range(j+1)),F(0))
        rhs=(x1-x0)**j*sum((p[i]*comb(i,j)*x0**(i-j) for i in range(j,n+1)),F(0))
        assert lhs==rhs
# Other regions: certify uniform additive numerator slack delta, not only positivity.
c2=exp_lo(2*l)
assert 1+3*l/2-3*alpha<0
margins={
 'middle_endpoint':1+c2*evalp(u,F(1,3))-2*alpha,
 'low_zero':(1+c2)/2-alpha,
 'low_one_fifth':(1+c2)/2+c2*u[1]/5-alpha*F(8,5),
 'positive_zero':c2-alpha,
 'positive_one_third':c2-F(1,3),
}
assert all(v>delta for v in margins.values())
assert evalp(p,F(0))>0 and evalp(p,F(0))-2*F(1,100000)<0
# The ideal per-edge normalized Hamiltonian h=(I-swap) has energy half the numerator.
# Normalize total weights to 1, and choose a smaller fixed rational precision.
epsilon=F(1,10**8)
assert delta/2>11*epsilon
floor=lambda v,s=10**15: v.numerator*s//v.denominator
print(json.dumps({'degree':n,'visits':visits,'leaves':[[str(x0),str(x1)] for x0,x1,_ in leaves], 'positive_coefficients':len(leaves)*(n+1),'inverse_identities':len(leaves)*(n+1),'direct_evaluations':checks,'minimum_normalized_bernstein_floor_1e15':floor(min(min(v) for _,_,v in leaves)), 'other_margin_floors_1e15':{k:floor(v) for k,v in margins.items()},'uniform_numerator_slack':str(delta),'normalized_energy_slack':str(delta/2),'epsilon':str(epsilon),'transfer_loss':str(11*epsilon),'remaining_slack':str(delta/2-11*epsilon),'scope':'author-side exact CPython arithmetic; coefficient and physical/algorithm proof dependencies inherited; no native/kernel or independent human verification'},indent=2))
