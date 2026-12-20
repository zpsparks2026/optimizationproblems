"""Exact KMS neutral mixed moment recursion for C030; no finite matrix approximation."""
import itertools as it
import math, sys
from functools import lru_cache
import sympy as s
F=s.QQ.algebraic_field(s.sqrt(5)); q=F.convert; zero=q(0); one=q(1); t=q((s.sqrt(5)-1)/2)
def nonneg(z):
    e=F.to_sympy(z); a=e.coeff(s.sqrt(5),0); b=e.coeff(s.sqrt(5));
    if a>=0 and b>=0: return True
    if a<0 and b<0: return False
    if a>=0: return a*a>=5*b*b
    return 5*b*b>=a*a

def run(n):
    if n<3 or n%2==0: raise ValueError("first-wrap formula requires odd n>=3")
    a={i:q(s.Rational(1,2)+s.Rational(i,4*n)) for i in range(1,n+1)}
    c={i:1-a[i+1] for i in range(1,n)}; c[n]=zero
    d=q(s.Rational(1,4096*n*n)); k=(n-1)//2
    stats=[0,0,0]
    @lru_cache(None)
    def terminal(m):
        if m==0:return one
        def g(j):return t*a[n]**j+t**2*c[n-1]**j
        return sum(q(math.comb(m,j)*n**(m-j))*g(j)*terminal(j) for j in range(m))/(1-g(m))
    def expand(xs,w):
        # move first letter left through all x's, then apply KMS
        out={}
        def add(ys,z,coeff):
            if coeff==zero:return
            assert sum(n-i for i in ys)==sum(z)
            key=(ys,z);out[key]=out.get(key,zero)+coeff
        def cross(pre,j,post,coeff):
            if coeff==zero:return
            if not pre:
                add(post,w[1:]+(j,),coeff*t**j);return
            i=pre[-1]; pre=pre[:-1]
            if i==n:cross(pre,j,post,coeff*n) # scalar source nI
            if j==1: # v
                cross(pre,1,(i,)+post,coeff*a[i])
                if i>2:cross(pre,2,(i-1,)+post,coeff*a[i-1])
                if i<n:
                    add(pre+(i+1,)+post,w[1:],coeff*d*i*a[i+1])
                    add(pre+(i+1,n)+post,w[1:],-coeff*d*c[i]*a[n])
            else: # u
                if i<n:cross(pre,1,(i+1,)+post,coeff*c[i])
                cross(pre,2,(i,)+post,coeff*c[i-1])
                if i+2<=n:add(pre+(i+2,)+post,w[1:],coeff*d*i*c[i+1])
        cross(xs,w[0],(),one)
        return {z:v for z,v in out.items() if v!=zero}
    @lru_cache(None)
    def group(m,l):
        if l==0:return {((n,)*m,()):terminal(m)}
        # Only neutral words; product count remains finite.
        def comps(total,parts):
            if parts==0:
                if total==0:yield ()
                return
            for j in range(min(total,n-2)+1):
                for rest in comps(total-j,parts-1):yield (j,)+rest
        states=[(tuple(n-j for j in ds),w) for w in it.product((1,2),repeat=l) for ds in comps(sum(w),m)]
        idx={z:i for i,z in enumerate(states)}; size=len(states)
        if not size:return {}
        aug=[]
        for z in states:
            row=[zero]*(size+1);row[idx[z]]=one;lin=zero
            for (ys,w),v in expand(*z).items():
                if (len(ys),len(w))==(m,l):
                    assert nonneg(v);lin+=v;row[idx[(ys,w)]]-=v
                else:
                    assert (len(w),len(ys))<(l,m)
                    row[-1]+=v*group(len(ys),len(w))[(ys,w)]
            assert nonneg(q(s.Rational(3,4))-lin)
            aug.append(row)
        old=[row[:] for row in aug]
        for j in range(size):
            p=next(i for i in range(j,size) if aug[i][j]!=zero)
            aug[j],aug[p]=aug[p],aug[j]; dv=aug[j][j]; aug[j]=[v/dv for v in aug[j]]
            for i in range(j+1,size):
                dv=aug[i][j]
                if dv!=zero:aug[i]=[u-dv*v for u,v in zip(aug[i],aug[j])]
        ans=[zero]*size
        for i in reversed(range(size)):ans[i]=aug[i][-1]-sum((aug[i][j]*ans[j] for j in range(i+1,size)),zero)
        assert all(sum(v*x for v,x in zip(row[:-1],ans))==row[-1] for row in old)
        stats[0]+=1;stats[1]+=size;stats[2]=max(stats[2],size)
        return dict(zip(states,ans))
    def moment(xs,w):return group(len(xs),len(w))[(xs,w)]
    w1=t**(n-1)/sum(t**j for j in range(n))
    K=w1*(-t*c[1]*moment((2,),(2,)*(k-1)+(1,))-d*c[2]*moment((3,),(2,)*(k-1)))/d**k
    print('n',n,'systems, rows, maxdim',stats,flush=True)
    print('K exact',F.to_sympy(K),flush=True);print('K numeric',F.to_sympy(K).evalf(20),flush=True)
    if n==3:assert K==q(-(7797+19167*s.sqrt(5))/136004)
    if n==5:assert K==q(s.Rational(1707445131534738645,11088957525767281324)-s.Rational(24611117181575045205,121978532783440094564)*s.sqrt(5))
    # Baseline trace via normal ordering (Stirling numbers of the second kind).
    m=k+1
    st=[one]
    for j in range(1,m+1):
        st=[zero]+[q(i)*(st[i] if i<len(st) else zero)+st[i-1] for i in range(1,j+1)]
    baseline=sum((st[i]*q(math.factorial(i))/(t-1)**i for i in range(1,m+1)),zero)
    S=sum((q(m-h)/t**h for h in range(1,m)),zero)
    G=sum((one/t**j for j in range(m)),zero)
    assert S+G/(t-1)==q(m)/(t-1)
    raw=baseline+q(m)*K/(t-1)
    print('tau_XD^m',F.to_sympy(raw).evalf(20),flush=True)
    print('moment_root',abs(F.to_sympy(raw)).evalf(30)**s.Rational(1,m),flush=True)
    bounds={3:(3611,3612),5:(4058,4059),7:(4903,4904),9:(5690,5691)}
    if n in bounds:
        assert nonneg(-K) and K!=zero
        lo,hi=bounds[n]; z=raw if m%2==0 else -raw
        assert nonneg(z-q(s.Rational(lo,1000)**m)) and z!=q(s.Rational(lo,1000)**m)
        assert nonneg(q(s.Rational(hi,1000)**m)-z) and z!=q(s.Rational(hi,1000)**m)
    return K
if __name__=='__main__':
    for n in map(int,sys.argv[1:] or ['3','5','7','9']):run(n)
