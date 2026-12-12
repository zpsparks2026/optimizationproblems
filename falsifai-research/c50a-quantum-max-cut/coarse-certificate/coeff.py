# Coarse independent enclosure using the Cartesian angular recurrences in original
# PROOF.md and short-fallback/verify.py, pinned archive aa55de27443cece02055c1c319b74a828cb6213d.
from fractions import Fraction as Q
from math import comb, factorial as fac, prod
from functools import lru_cache
import json

def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def scale(a,s):return mul(a,(s,s))
def square(a):return (0 if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2),max(a[0]**2,a[1]**2))
def atan(q,N):
    a=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(N)),Q(0));b=a+Q((-1)**N,(2*N+1)*q**(2*N+1));return min(a,b),max(a,b)
pi=add(scale(atan(5,12),16),scale(atan(239,6),-4));eta=Q(51,100)
@lru_cache(None)
def J(c,h):
    b=h//2
    if h%2==0:return Q(2**b*fac(b),prod(range(2*c+1,2*c+2*b+2,2)))
    return Q(fac(2*c)*fac(2*b+2),2*4**(c+b+1)*fac(c)*fac(b+1)*fac(c+b+1))
@lru_cache(None)
def angular(c,h,o,N):
    if not o:return (J(c,h),)*2
    a=sum((Q(comb(2*j,j),4**j)*eta**j*J(c+j,h) for j in range(N)),Q(0));return a,a+eta**N/(1-eta)
def df(n):return prod(range(n,0,-2))
entries={'u':[(1,0,0,1,Q(1),True),(0,1,0,1,Q(1),True),(0,0,1,0,Q(7,10),True)],'t':[(1,0,1,0,Q(7,10),True),(0,1,1,0,Q(7,10),True),(0,0,0,1,Q(-1),True)],'p':[(0,1,0,0,Q(-1),False),(1,0,0,0,Q(1),False)]}
@lru_cache(None)
def moment(f,i,p,q,r,N):
    a,b,c,h,k,o=entries[f][i];a+=p;b+=q;c+=r;h+=p+q
    if a%2 or b%2 or c%2:return Q(0),Q(0)
    assert h%2==int(f!='u') and (p+q+r)%2==int(f!='t')
    return scale(angular(c//2,h,o,N),k*Q(df(a-1)*df(b-1)*df(p+q+r+1),df(a+b)))
def herm(n):return [(n-2*j,Q((-1)**j*fac(n),2**j*fac(j)*fac(n-2*j))) for j in range(n//2+1)]
factor={'u':(2/pi[1],2/pi[0]),'t':square(pi),'p':scale(pi,2)}
def coeff(f,n,N):
    s=(Q(0),Q(0))
    for a in range(n+1):
        for b in range(n-a+1):
            c=n-a-b
            for i in range(len(entries[f])):
                m=(Q(0),Q(0))
                for p,A in herm(a):
                    for q,B in herm(b):
                        for r,C in herm(c):m=add(m,scale(moment(f,i,p,q,r,N),A*B*C))
                s=add(s,scale(square(m),Q(1,fac(a)*fac(b)*fac(c))))
    return mul(s,factor[f])
rows=[('u',1,84377),('u',3,8664),('u',5,2827),('u',7,1321),('t',0,72049),('t',2,13559),('t',4,4694),('t',6,2395),('p',1,78539),('p',3,9817),('p',5,3681),('p',7,1917)]
def floor(v):return (v*10**12).__floor__()
if __name__=='__main__':
    result=[]
    for N in [12,16,20,24,28,32]:
        data=[]
        for f,n,v in rows:
            lo,hi=coeff(f,n,N);data.append({'kind':f,'degree':n,'lower':v,'slack_floor_1e12':floor(lo-Q(v,100000)),'upper_rejects_plus_one_unit':hi<Q(v+1,100000)})
        result.append({'terms':N,'passed':sum(x['slack_floor_1e12']>=0 for x in data),'overshoot_rejected':sum(x['upper_rejects_plus_one_unit'] for x in data),'rows':data})
        if result[-1]['passed']==12 and result[-1]['overshoot_rejected']==12:break
    assert result[-1]['passed']==12 and result[-1]['overshoot_rejected']==12
    print(json.dumps(result,indent=2))
