from fractions import Fraction as Q
from math import comb, factorial as fac, prod
from functools import lru_cache
import json

eta=Q(51,100); kap=Q(7,10); Z=(Q(0),)*4
# Coordinates are (constant, I0, C0, C1); Cj are normalized by pi.
def vec(*xs): return tuple(Q(x) for x in xs)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def scale(a,s): return tuple(s*x for x in a)
def isum(a,b): return a[0]+b[0],a[1]+b[1]
def imul(a,b):
    t=[x*y for x in a for y in b];return min(t),max(t)
def iscale(a,s):return imul(a,(s,s))
def sq(a): return (Q(0) if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2),max(a[0]**2,a[1]**2))
@lru_cache(None)
def I(k):
    if not k:return vec(0,1,0,0)
    return scale(add(scale(I(k-1),2*k-1),vec(-kap,0,0,0)),1/(2*k*eta))
@lru_cache(None)
def C(k):
    if k==0:return vec(0,0,1,0)
    if k==1:return vec(0,0,0,1)
    j=k-1
    return scale(add(scale(C(j),2*j*(1+eta)),scale(C(j-1),-(2*j-1))),1/((2*j+1)*eta))
def central(j):return Q(comb(2*j,j),4**j)
@lru_cache(None)
def J(c,h):
    # integral v^(2c) (1-v^2)^(h/2) dv, divided by pi if h is odd
    b=h//2
    if h%2==0:return Q(2**b*fac(b),prod(range(2*c+1,2*c+2*b+2,2)))
    return Q(fac(2*c)*fac(2*b+2),2*4**(c+b+1)*fac(c)*fac(b+1)*fac(c+b+1))
@lru_cache(None)
def ang(c,h,oblate):
    if not oblate:return vec(J(c,h),0,0,0)
    a=Z
    for l in range(h//2+1):
        k=c+l
        t=I(k) if h%2==0 else add(C(k),scale(C(k+1),-1))
        a=add(a,scale(t,(-1)**l*comb(h//2,l)))
    return a

def base(N):
    # Every term is nonnegative and <= eta^l (incl. normalized C_j).
    tail=eta**N/(1-eta)
    a=sum((central(l)*eta**l/Q(2*l+1) for l in range(N)),Q(0))
    bs=[sum((central(l)*eta**l*central(j+l)/2 for l in range(N)),Q(0)) for j in [0,1]]
    return [(Q(1),Q(1))]+[(v,v+tail) for v in [a]+bs]
def evaluate(v,box):
    a=(Q(0),Q(0))
    for x,b in zip(v,box):a=isum(a,iscale(b,x))
    return a

def atan(q,N):
    a=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(N)),Q(0));b=a+Q((-1)**N,(2*N+1)*q**(2*N+1));return min(a,b),max(a,b)
pi=isum(iscale(atan(5,20),16),iscale(atan(239,10),-4))
factor={'u':(2/pi[1],2/pi[0]),'t':sq(pi),'p':iscale(pi,2)}
entries={'u':[(1,0,0,1,Q(1),True),(0,1,0,1,Q(1),True),(0,0,1,0,kap,True)],'t':[(1,0,1,0,kap,True),(0,1,1,0,kap,True),(0,0,0,1,Q(-1),True)],'p':[(0,1,0,0,Q(-1),False),(1,0,0,0,Q(1),False)]}
def df(n):return prod(range(n,0,-2))
@lru_cache(None)
def moment(f,i,p,q,r):
    a,b,c,h,k,o=entries[f][i];a+=p;b+=q;c+=r;h+=p+q
    if a%2 or b%2 or c%2:return Z
    assert h%2==int(f!='u') and (p+q+r)%2==int(f!='t')
    return scale(ang(c//2,h,o),k*Q(df(a-1)*df(b-1)*df(p+q+r+1),df(a+b)))
def herm(n):return [(n-2*j,Q((-1)**j*fac(n),2**j*fac(j)*fac(n-2*j))) for j in range(n//2+1)]
@lru_cache(None)
def forms(f,n):
    out=[]
    for a in range(n+1):
        for b in range(n-a+1):
            c=n-a-b
            for i in range(len(entries[f])):
                m=Z
                for p,A in herm(a):
                    for q,B in herm(b):
                        for r,D in herm(c):m=add(m,scale(moment(f,i,p,q,r),A*B*D))
                if m!=Z:out.append((m,Q(1,fac(a)*fac(b)*fac(c))))
    return out

def coeff(f,n,box):
    v=(Q(0),Q(0))
    for m,w in forms(f,n):v=isum(v,iscale(sq(evaluate(m,box)),w))
    return imul(v,factor[f])
rows=[('u',1,84377),('u',3,8664),('u',5,2827),('u',7,1321),('t',0,72049),('t',2,13559),('t',4,4694),('t',6,2395),('p',1,78539),('p',3,9817),('p',5,3681),('p',7,1917)]

def direct(c,h,N):
    # Independent positive term sum, with the same conservative uniform tail.
    a=sum((central(l)*eta**l*J(c+l,h) for l in range(N)),Q(0))
    return a,a+eta**N/(1-eta)

def overlap(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def floor12(x):return int((x*10**12).__floor__())
if __name__=='__main__':
    report=[]
    for N in [12,16,20,24,28,32,36,40,48,64]:
        box=base(N);v=[]
        for f,n,q in rows:
            lo,hi=coeff(f,n,box);v.append({'kind':f,'degree':n,'floor':q,'slack_floor_1e12':floor12(lo-Q(q,100000)),'upper_gap_floor_1e12':floor12(Q(q+1,100000)-hi),'lower_ok':lo>=Q(q,100000),'upper_ok':hi<Q(q+1,100000),'nonzero_forms':len(forms(f,n))})
        report.append({'terms_per_base':N,'lower_pass':sum(x['lower_ok'] for x in v),'upper_pass':sum(x['upper_ok'] for x in v),'rows':v})
        if report[-1]['lower_pass']==report[-1]['upper_pass']==12:break
    assert report[-1]['lower_pass']==report[-1]['upper_pass']==12
    box=base(64);checks=0
    # Verify recurrence-generated angular moments against a different direct series.
    for c in range(8):
        for h in range(12):
            assert overlap(evaluate(ang(c,h,True),box),direct(c,h,64)),(c,h)
            checks+=1
    # Wrong endpoint sign in I1 and wrong C2 coefficient must not overlap the direct integral.
    wrong_I1=scale(add(I(0),vec(kap,0,0,0)),1/(2*eta))
    wrong_C2=scale(add(scale(C(1),2*(1+eta)),scale(C(0),1)),1/(3*eta))
    assert not overlap(evaluate(wrong_I1,box),direct(1,0,64))
    # C2 = normalized integral with (1-v^2)^(-1/2); direct C2 base from central moment.
    a=sum((central(l)*eta**l*central(l+2)/2 for l in range(64)),Q(0))
    assert not overlap(evaluate(wrong_C2,box),(a,a+eta**64/(1-eta)))
    # Collapse the sum of squared linear forms to a three-term quadratic
    # (one rational term for phi), and compare at exact rational test points.
    aggregates=[]; ac=0
    for f,n,q in rows:
        d={}
        for m,w in forms(f,n):
            for i,a in enumerate(m):
                for j,b in enumerate(m):
                    if a and b:
                        k=tuple(sorted((i,j)));d[k]=d.get(k,Q(0))+a*b*w
        for x in [vec(1,0,0,0),vec(1,1,1,1),vec(1,Q(7,9),Q(2,3),Q(1,4))]:
            assert sum((v*x[i]*x[j] for (i,j),v in d.items()),Q(0))==sum((w*sum(a*b for a,b in zip(m,x))**2 for m,w in forms(f,n)),Q(0));ac+=1
        aggregates.append({'kind':f,'degree':n,'quadratic':[[i,j,str(v)] for (i,j),v in sorted(d.items())]})
    print(json.dumps({'base_integrals':3,'recurrence_vs_direct_checks':checks,'wrong_recurrences_rejected':2,'quadratic_checks':ac,'quadratics':aggregates,'tested':[[r['terms_per_base'],r['lower_pass'],r['upper_pass']] for r in report],'first_complete':report[-1]},separators=(',',':')))
