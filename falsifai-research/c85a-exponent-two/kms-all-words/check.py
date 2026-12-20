"""Exact all-balanced-first-wrap tests; uses the hash-pinned sibling C030 recursion."""
from pathlib import Path
from hashlib import sha1
import sys, math, itertools
from functools import lru_cache
source = Path(__file__).resolve().parent.parent / 'kms-general-wrap' / 'check.py'
data = source.read_bytes()
assert sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest() == '40abd76f893b073551a5945c4ad2848ab74a7225'
import importlib.util
spec=importlib.util.spec_from_file_location("pinned_c030",source)
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
F,q,zero,one,t,nonneg,run=(mod.F,mod.q,mod.zero,mod.one,mod.t,mod.nonneg,mod.run)
b=one-t

def pos(x): return nonneg(x) and x!=zero
def le(x,y): return nonneg(y-x)
def ab(x): return x if nonneg(x) else -x

def balanced(m):
    for X in itertools.combinations(range(2*m),m):
        xs=set(X)
        yield ''.join('X' if j in xs else 'D' for j in range(2*m))

def degree(w):return w.count('D')-w.count('X')

@lru_cache(None)
def geom(j):
    # E[J^j] for P(J=h)=(1-t)t^h; falling factorial moments.
    st=[1]
    for k in range(1,j+1):
        st=[0]+[i*(st[i] if i<len(st) else 0)+st[i-1] for i in range(1,k+1)]
    return sum((q(s*math.factorial(i))*(t/b)**i for i,s in enumerate(st)),zero)

@lru_cache(None)
def baseline(w):
    # Fock path, right to left, D raises, X lowers. Each down-edge factor J+h.
    h=0; poly=[1]
    for z in reversed(w):
        if z=='D': h+=1
        else:
            p=[0]*(len(poly)+1)
            for i,c in enumerate(poly):p[i]+=c*h;p[i+1]+=c
            poly=p;h-=1
    assert h==0
    return sum((q(c)*geom(i) for i,c in enumerate(poly)),zero)

@lru_cache(None)
def coeff(w):
    d=x=0;z=zero
    for a in w:
        if a=='D':d+=1
        else:x+=1;z+=t**(d+1-x)
    return -z/b

def H(m):return q(math.factorial(m))/b**m

def trace(w,K):return (-1)**(len(w)//2)*baseline(w)+coeff(w)*K

stats=dict(words=0,cyclic=0,swap=0,sharp=0,actual_max=0,negative=0,robust=0)
results=[]
for m in range(2,7):
    w0='X'*m+'D'*m;wr='D'*m+'X'*m
    mx=H(m);mn=t**m*mx;threshold=t**(m-1)*H(m-1);sgn=(-1)**m
    assert baseline(w0)==mx and baseline(wr)==mn
    assert coeff(wr)==t**m*coeff(w0)
    K=run(2*m-1) if m<=5 else None
    if K is not None: assert le(sgn*K,threshold)
    kc=sgn*threshold
    for w in balanced(m):
        assert le(mn,baseline(w)) and le(baseline(w),mx)
        stats['words']+=1
        rot=w[1:]+w[0];g=degree(w[0])
        assert baseline(w)==t**g*baseline(rot) and coeff(w)==t**g*coeff(rot)
        stats['cyclic']+=1
        for j in range(len(w)-1):
            if w[j:j+2]!='DX':continue
            p=w[:j];s=w[j+2:];v=p+'XD'+s;g=degree(p)
            assert baseline(v)-baseline(w)==baseline(p+s)
            assert coeff(v)-coeff(w)==-t**g
            assert baseline(p+s)==t**g*baseline(s+p)
            assert le(threshold,baseline(s+p))
            assert nonneg(sgn*(trace(v,kc)-trace(w,kc)))
            if K is not None:assert nonneg(sgn*(trace(v,K)-trace(w,K)))
            stats['swap']+=1
        if K is not None:
            assert le(ab(trace(w,K)),ab(trace(w0,K)))
            stats['actual_max']+=1
    w='DX'+'D'*(m-1)+'X'*(m-1);v='XD'+w[2:]
    assert trace(v,kc)==trace(w,kc)
    assert pos(-sgn*(trace(v,kc+sgn*one)-trace(w,kc+sgn*one)))
    stats['sharp']+=1;stats['negative']+=1
    if K is not None:
        # Exact strict rational root brackets, not approximate decimal comparisons.
        val=ab(trace(w0,K));lo=0;hi=20000
        while hi-lo>1:
            mid=(hi+lo)//2
            if le(q(mid)**m/q(1000)**m,val):lo=mid
            else:hi=mid
        assert pos(val-q(lo)**m/q(1000)**m) and pos(q(hi)**m/q(1000)**m-val)
        assert le(ab(trace('XD'*m,K)),val)
        results.append((2*m-1,lo,hi))
    for r in range(1,m):
        w='X'*(m-r)+'DX'*r+'D'*(m-r)
        theta=t**r*(one-t**(m-r)+q(r)*b)/(one-t**m)
        assert coeff(w)==theta*coeff(w0)
        assert le(mx-q(r*(r+1)//2)*H(m-1),baseline(w))
        # Defect-independent bound from two-word cancellation, for arbitrary real K.
        lower=(one-b*q(r*(r+1))/(q(2*m))-theta)/(one+theta)*mx
        for test in (zero,kc,kc+sgn*one,-sgn*mx/(-coeff(w0))):
            assert le(lower,ab(trace(w,test))) or le(lower,ab(trace(w0,test)))
        stats['robust']+=1
print('sorted root brackets (thousandths):',results)
print('exact controls:',stats)
