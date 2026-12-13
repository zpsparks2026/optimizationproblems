"""Elementary synthetic check of the projected fourth-power degree bound; no production inputs."""
from itertools import product
from math import isqrt
from random import Random

def ceildiv(a,b): return (a+b-1)//b

def conv(a,b,D):
    return [sum(a[r]*b[t-r] for r in range(t+1)) for t in range(D+1)]

def norm(x):
    s=sum(t*t for t in x); r=isqrt(s); return r+(r*r<s)

def bounds(a,h,c,k,B,N,Q,kappa):
    D=N//B
    def overlap(x,y):
        return [ceildiv(norm(x[b*B:(b+1)*B])*norm(y[b*B:(b+1)*B]),Q) for b in range(D+1)]
    u,w=overlap(a,h),overlap(c,k)
    s=[ceildiv(x,Q) for x in conv(w,w,D)]
    f=[ceildiv(x,Q) for x in conv(s,s,D)]
    return ceildiv(sum(f[t]*sum(u[:D-t+1]) for t in range(kappa,D+1)),Q)

def exact(a,h,c,k,N,Q,L):
    total=0
    for ls in product(range(N+1),repeat=4):
        d=sum(ls)
        if not L<d<=N: continue
        p=1
        for l in ls:p*=abs(c[l]*k[l])
        total+=p*sum(abs(a[j]*h[j]) for j in range(N-d+1))
    # five paired factors, each scaled by Q^2; output scaled by Q
    return ceildiv(total,Q**9)

if __name__=='__main__':
    rng=Random(161); count=0
    for _ in range(120):
        N=rng.randrange(5,10); B=rng.randrange(1,4); Q=32
        a,h,c,k=[[rng.randrange(-Q,Q+1) for _ in range(N+1)] for _ in range(4)]
        for kap in range(1,N//B+2):
            L=(kap+3)*B-4
            assert exact(a,h,c,k,N,Q,L)<=bounds(a,h,c,k,B,N,Q,kap)
            count+=1
    print(f'{count} exact synthetic degree-tail inequalities passed; no production bound asserted')
