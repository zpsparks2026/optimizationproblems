from fractions import Fraction as F
from math import gcd,isqrt
from itertools import product
import json
# Independent finite-field check of residual simple poles. No external dependencies.
ps=[p for p in range(11,102) if all(p%d for d in range(2,isqrt(p)+1))]
def coef(roots,degree,p):
    c=[1]
    for a,e in roots:
        for _ in range(e):
            d=[0]*min(len(c)+1,degree+1)
            for k,v in enumerate(c):
                d[k]=(d[k]-a*v)%p
                if k+1<len(d):d[k+1]=(d[k+1]+v)%p
            c=d
    return c[degree] if degree<len(c) else 0
positive=negative=0; first_bad=None
for n,p in product(range(1,81),ps):
    a,c,e=(26*n)%p,(14*n)%p,(27*n)%p
    deletion=(a+4*c+4<=2*e if a%2 else a+4*c+4<=2*e-p)
    for j in range(3):
        r=coef([(35,a+2*j),(28,c),(30,c),(40,c),(42,c),(70,p-e-1)],e,p)
        if deletion:
            assert r==0;positive+=1
        elif r:
            negative+=1
            if first_bad is None:first_bad=[n,p,j,r]
assert first_bad is not None
# Dirichlet returns for every primitive cyclic clock up to 80 and every Q<m.
# All tests exact, verify circular adjacency including wrap.
returns=shifted=0; extreme=None
for m in range(2,81):
    for s in range(1,m):
        if gcd(m,s)!=1:continue
        for Q in range(1,m):
            residues=sorted((t*s%m,t) for t in range(Q+1))
            h,q=min(((residues[(i+1)%(Q+1)][0]-a)%m,residues[(i+1)%(Q+1)][1]-t) for i,(a,t) in enumerate(residues))
            assert 1<=h and h*(Q+1)<=m and 1<=abs(q)<=Q and (q*s)%m==h
            returns+=1
            if h==1 and Q<m//2:extreme=[m,s,Q,h,q]
            # Exact rational surrogate for the Lipschitz algebra (not a Collatz cycle).
            if Q==isqrt(m) or Q==m-1:
                a0=1-F(1,2*m);inv=pow(s,-1,m)
                z=[F(1,2)*min((inv*i)%m,m-(inv*i)%m) for i in range(m)]
                ep=[a0**i*z[i] for i in range(m)]
                for i in range(m-h):
                    assert abs(z[i+h]-z[i])<=F(2,3)*abs(q)
                    assert ep[i+h]-ep[i]==(a0**h-1)*ep[i]+a0**(i+h)*(z[i+h]-z[i])
                    assert abs(ep[i+h]-ep[i])<=F(h,2)+F(2,3)*abs(q)
                    shifted+=1
assert extreme is not None
print(json.dumps({'modular_residue_zero_controls':positive,'nondeletion_nonzero_controls':negative,'first_bad_unconditional_deletion':first_bad,'primitive_return_checks':returns,'rational_surrogate_shift_checks':shifted,'tiny_gap_control':extreme,'native':False},indent=2))
