from fractions import Fraction as F
from math import comb, factorial, isqrt
import json
U=[843775272478878,86648646257136,28270417865409,13214467566529,7407573464252,4638408355714,3129944890889,2229252923239,1654000195589,1267145331070,996142259750]
T=[720495566241476,135591426336315,46948152385052,23959632099996,14549249078194,9770807340983,7010824911703,5272620271026,4107411696986,3288489055610,2691171073891]
R=[785398163397448,98174770424681,36815538909255,19174759848570,11744540407249,7927564774893,5709734153345,4307790499622,3365461327830,2701717565952,2216636457520]
S=10**15
l=F(614153,10**7); m=F(1,10000); L=l+m; alpha=F(62582,100000); delta=F(1,10**6)
def exp_lo(t): return sum(((-t)**j/factorial(j) for j in range(16)), F(0))
def floor(v): return v.numerator*S//v.denominator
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
def ev(p,x):
    v=F(0)
    for c in reversed(p):v=v*x+c
    return v
def parity(cs,odd):
    p=[F(0)]*(2*len(cs)-1+odd)
    for i,c in enumerate(cs):p[2*i+odd]=F(c,S)
    return p
u,t,r=parity(U,1),parity(T,0),parity(R,1)
assert 0<l<L<F(1,16) and l+2*m<F(1,16)
assert 1-L/2-L**3/16>0 and F(79,2880)-F(53,2880)*L-L*L/256>0
assert all(sum(v)<=S and min(v)>0 for v in (U,T,R))
def poly(high,ratio=alpha):
    k=L if high else l
    z=[-m/l,0,k/l] if high else [0,0,1]
    x=scale(add([1],scale(z,2)),F(1,3))
    y=[0,0,k]; q=scale(z,l)
    a=F(floor(exp_lo(l if high else L)),S)
    b=F(isqrt((2*k*S*S).numerator//(2*k*S*S).denominator),S)
    assert a>0 and b*b<=2*k
    c=scale(comp([F(1,factorial(j)) for j in range(6)],q),a)
    d=scale(mul([0,1],comp([1,F(-1,2),F(5,24),F(-1,16)],y)),b)
    p=add([1-delta],scale(add([1],scale(x,3)),-ratio),mul(mul(c,c),comp(u,x)),mul(mul(c,d),add(comp(t,x),comp(r,x))))
    while not p[-1]: p.pop()
    return p,z,q

def certify(high):
    p,z,q=poly(high); n=len(p)-1
    a,b=(F(707,1000),F(1)) if high else (F(0),F(707107,1000000))
    assert (a*a< (l/2+m)/L if high else b*b>F(1,2))
    assert ev(z,a)>=0 and ev(z,b)<=1 and ev(q,a)>=0
    shifted=comp(p,[a,b-a]); B=[sum((shifted[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F(0)) for i in range(n+1)]
    stack=[(a,b,B,0)]; leaves=[]
    while stack:
        lo,hi,v,depth=stack.pop()
        if min(v)>0: leaves.append((lo,hi,v)); continue
        assert depth<20
        row=v[:]; left=[row[0]]; right=[row[-1]]
        while len(row)>1:
            row=[(v+w)/2 for v,w in zip(row,row[1:])];left.append(row[0]);right.append(row[-1])
        mid=(lo+hi)/2; stack.extend([(mid,hi,right[::-1],depth+1),(lo,mid,left,depth+1)])
    assert leaves[0][0]==a and leaves[-1][1]==b and all(leaves[i][1]==leaves[i+1][0] for i in range(len(leaves)-1))
    for lo,hi,v in leaves:
        for j in range(n+1):
            assert comb(n,j)*sum(((-1)**(j-i)*comb(j,i)*v[i] for i in range(j+1)),F(0))==(hi-lo)**j*sum((p[i]*comb(i,j)*lo**(i-j) for i in range(j,n+1)),F(0))
    return dict(degree=n,leaves=[[str(lo),str(hi)] for lo,hi,_ in leaves],coefficients=len(leaves)*(n+1),min_floor=floor(min(min(v) for _,_,v in leaves)))
c2=exp_lo(2*L)
assert 1+3*(l+2*m)/2-3*alpha<0
margins=[1+c2*ev(u,F(1,3))-2*alpha,(1+c2)/2-alpha,(1+c2)/2+c2*u[1]/5-alpha*F(8,5),c2-alpha,c2-F(1,3)]
assert min(margins)>delta
assert ev(poly(False,F(62583,100000))[0],F(0))<0
# Counterexample to a claimed at-most-one bonus when threshold is inclusive: z1=z2=1/2.
assert F(1,2)+F(1,2)==1 and 2*m>m
assert delta/2>11*F(1,10**8)
print(json.dumps(dict(alpha=str(alpha),lambda_base=str(l),bonus=str(m),low=certify(False),high=certify(True),other_floors=list(map(floor,margins)),slack=str(delta),finite_residual=str(delta/2-11*F(1,10**8)),negative_controls=2),indent=2))
