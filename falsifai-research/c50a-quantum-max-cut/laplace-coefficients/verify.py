from fractions import Fraction as Q
from math import factorial as F, prod, comb
from functools import lru_cache
import json

N=128
D=10**15
U=[843775272478878,86648646257136,28270417865409,13214467566529]
R=[785398163397448,98174770424681,36815538909255,19174759848570]
T=[720495566241476,135591426336315,46948152385052,23959632099996]

def atan(q,n):
    lo=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),Q(0))
    hi=lo+Q((-1)**n,(2*n+1)*q**(2*n+1))
    return min(lo,hi),max(lo,hi)
a,b=atan(5,64); c,d=atan(239,24)
pi=(16*a-4*d,16*b-4*c)
assert 3<pi[0]<pi[1]<4

def parts(B,k):
    if k==1:
        yield (B,)
    else:
        for j in range(B+1):
            for p in parts(B-j,k-1):yield (j,)+p

@lru_cache(None)
def integral(B,beta,eta):
    assert B>=0 and beta>0 and 0<=eta<1
    term=Q(1);lo=Q(0)
    for j in range(N):
        a=Q(B+j)+Q(1,2)
        lo+=term/(a*(a+1))
        term*=eta*(beta+j)/(j+1)
    ratio=eta*max(Q(1),(beta+N)/(N+1))
    assert ratio<1
    a=Q(B+N)+Q(1,2)
    hi=lo+term/(a*(a+1))/(1-ratio)
    return lo,hi

def u_coeff(B,kappa=Q(7,10)):
    axes=(Q(1),Q(1),kappa);eta=1-kappa*kappa
    lo=hi=Q(0);count=0
    for i in range(3):
        for b in parts(B,3):
            a=tuple(2*b[j]+int(i==j) for j in range(3))
            beta=Q(b[2]+int(i==2))+Q(1,2)
            j0,j1=integral(B,beta,eta)
            w=Q(prod(F(k) for k in a),2)*axes[i]**2*prod((axes[j]**2/2)**b[j]/F(b[j]) for j in range(3))**2
            lo+=w*j0*j0;hi+=w*j1*j1;count+=1
    return lo/pi[1],hi/pi[0],count

def phi_coeff(B):
    # Beta(B+1/2,3/2)/pi, with a 2D Gaussian shift.
    K=Q(F(2*B),2*4**B*F(B)*F(B+1))
    v=Q(0);count=0
    for i in range(2):
        for b in parts(B,2):
            a=tuple(2*b[j]+int(i==j) for j in range(2))
            w=Q(prod(F(k) for k in a),2)*prod(Q(1,2**k*F(k)) for k in b)**2
            v+=w*K*K;count+=1
    return v*pi[0],v*pi[1],count

@lru_cache(None)
def arcsin_beta(a,b):
    return Q(F(2*a)*F(2*b),4**(a+b)*F(a)*F(b)*F(a+b))

@lru_cache(None)
def oblate_beta(a,b,beta,eta):
    term=Q(1);lo=Q(0)
    for j in range(N):
        lo+=term*arcsin_beta(a+j,b)
        term*=eta*(beta+j)/(j+1)
    ratio=eta*max(Q(1),(beta+N)/(N+1))
    assert ratio<1
    hi=lo+term*arcsin_beta(a+N,b)/(1-ratio)
    return lo,hi

@lru_cache(None)
def theta_integral(m,r,v,bz,beta,eta):
    lo=hi=Q(0)
    for j in range(m+1):
        w=comb(m,j)*arcsin_beta(j,m-j+r)
        l,h=oblate_beta(m-j+bz,v,beta,eta)
        lo+=w*l;hi+=w*h
    return lo,hi

def square_interval(lo,hi):
    return (Q(0) if lo<=0<=hi else min(lo*lo,hi*hi)),max(lo*lo,hi*hi)

def theta_coeff(d,kappa=Q(7,10)):
    eta=1-kappa*kappa;lo=hi=Q(0);count=0
    if d>=1:
        B=d-1
        for i in range(2):
            for b in parts(B,3):
                a=tuple(2*b[j]+int(i==j)+int(j==2) for j in range(3))
                m=b[0]+b[1];bz=b[2]
                l,h=theta_integral(m,1,2,bz,Q(bz)+Q(3,2),eta)
                w=Q(prod(F(k) for k in a),1)*(kappa*kappa**(2*bz)/Q(2**(B+1)*prod(F(k) for k in b)))**2
                lo+=w*l*l;hi+=w*h*h;count+=1
    B=d
    for b in parts(B,3):
        a=tuple(2*k for k in b);m=b[0]+b[1];bz=b[2]
        beta=Q(bz)+Q(1,2)
        l,h=theta_integral(m,1,1,bz,beta,eta)
        if m:
            l2,h2=theta_integral(m-1,2,2,bz,beta,eta)
            l,h=l-m*h2,h-m*l2
        l,h=square_interval(l,h)
        w=Q(prod(F(k) for k in a),1)*(kappa**(2*bz)/Q(2**B*prod(F(k) for k in b)))**2
        lo+=w*l;hi+=w*h;count+=1
    return lo*pi[0]**2,hi*pi[1]**2,count

def floor(x):return x.numerator//x.denominator

def ceil(x):return -floor(-x)

if __name__=='__main__':
    rows=[];counts=0
    for kind,fn,targets in [('u',u_coeff,U),('phi',phi_coeff,R),('theta',theta_coeff,T)]:
        for B,target in enumerate(targets):
            lo,hi,n=fn(B);counts+=n
            assert Q(target,D)<=lo<=hi
            assert hi<Q(target+2,D)
            rows.append(dict(kind=kind,degree=2*B+int(kind!='theta'),prior_lower=target,lower_floor_1e15=floor(lo*D),upper_ceil_1e15=ceil(hi*D),moment_terms=n,slack_floor_1e20=floor((lo-Q(target,D))*10**20)))
    lo,hi,_=u_coeff(0,Q(1))
    assert lo==Q(8,3)/pi[1] and hi==Q(8,3)/pi[0]
    lo,hi,_=phi_coeff(0)
    assert (lo,hi)==(pi[0]/4,pi[1]/4)
    lo,hi,_=theta_coeff(0,Q(1))
    assert (lo,hi)==(pi[0]**2/16,pi[1]**2/16)
    for fn,targets in [(u_coeff,U),(phi_coeff,R),(theta_coeff,T)]:
        for B,target in enumerate(targets):
            assert fn(B)[1]<Q(target+2,D)
    print(json.dumps(dict(verified=12,moment_terms=counts,binomial_terms=N,rows=rows,controls={'isotropic_3D_first':True,'planar_first':True,'isotropic_theta_zero':True,'overshoot_two_units_rejected':12},scope='exact coefficient bounds by shifted Gaussian Laplace transform; full operator/algorithm proof remains a dependency'),indent=2))
