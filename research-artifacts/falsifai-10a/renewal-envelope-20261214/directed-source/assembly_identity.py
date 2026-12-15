#!/usr/bin/env python3
"""Independent exact finite algebra oracle; does NOT replay physical frequency pairs."""
from itertools import product
from random import Random
from fractions import Fraction as Q
import json


def mul(a,b,N):
    c=[Q(0)]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:N+1-i]):
                if y: c[i+j]+=x*y
    return c


def sq_source(a,N,drop_diag=False):
    c=[Q(0)]*(N+1)
    for d in range(N+1):
        c[d]=2*sum((a[i]*a[d-i] for i in range((d-1)//2+1)),Q(0))
        if not d%2 and not drop_diag: c[d]+=a[d//2]**2
    return c


def pows(P,N):
    pp=[[Q(1)]+[Q(0)]*N]
    for _ in range(N):pp.append(mul(pp[-1],P,N))
    return pp


def direct(F,V,Z,T,P,delta,N):
    # Enumerate every ordered four-variable Hermite multiindex, square the
    # physical normalized coefficient first, then compose in the signed P.
    # Zero frequency terms occur only on the two disjoint types below.
    A=[Q(0)]*(N+1); pp=pows(P,N)
    for m in product(range(N+1),repeat=4):
        r=sum(m)
        if r>N:continue
        for j in range(N-r+1):
            if (j+r)%2==0:continue
            q=2*delta*sum((V[u][j]*F[u][m[0]]*F[u][m[1]]*F[u][m[2]]*F[u][m[3]] for u in range(len(F))),Q(0))
            if r==0:q+=Z[j]
            if j==0 and sum(k!=0 for k in m)==1:q+=T[r]
            q=q*q*((-1)**r)
            for d in range(N-r+1):A[d+r]+=q*pp[j][d]
    return A


def source(F,V,Z,T,P,delta,N,defect=None):
    # Transcribe the source's triangular sum, K^4, truncated composition, and
    # primary/auxiliary zero-frequency corrections, in exact Fraction arithmetic.
    S=[[Q(0)]*(N+1-j) for j in range(N+1)]
    for u in range(len(F)):
        for v in range(u,len(F)):
            mult=1 if u==v else (1 if defect=='drop_frequency_double' else 2)
            K=[F[u][k]*F[v][k]*((-1)**k if defect!='wrong_Q' else 1) for k in range(N+1)]
            K2=sq_source(K,N,defect=='drop_square_diag');K4=sq_source(K2,N,defect=='drop_square_diag')
            for j in range(N+1):
                W=mult*V[u][j]*V[v][j]
                for r in range((j&1)^1,N-j+1,2):S[j][r]+=W*K4[r]
    A=[Q(0)]*(N+1); pp=pows(P,N)
    for j in range(N+1):
        for r in range((j&1)^1,N-j+1,2):
            for d in range(j,N-r+1,2):A[d+r]+=4*delta**2*pp[j][d]*S[j][r]
    for k in range(1,N+1,2):
        aa=2*delta*sum((V[u][k]*F[u][0]**4 for u in range(len(F))),Q(0))
        bb=2*delta*sum((V[u][0]*F[u][k]*F[u][0]**3 for u in range(len(F))),Q(0))
        prim=2*aa*Z[k]+Z[k]**2
        aux=(-1 if defect=='drop_aux_four' else -4)*(2*bb*T[k]+T[k]**2)
        if defect=='wrong_aux_sign':aux=-aux
        if defect=='drop_cross':prim=Z[k]**2
        A[k]+=aux
        for d in range(k,N+1,2):A[d]+=pp[k][d]*prim
    return A


def main():
    rng=Random(0x10A); cases=0; coeffs=0; controls={k:0 for k in ('drop_frequency_double','wrong_Q','drop_square_diag','drop_aux_four','wrong_aux_sign','drop_cross')}
    for N in (1,3,5,7,9):
        for it in range(12):
            nF=2+it%3
            val=lambda:Q(rng.randint(-7,7),rng.randint(1,7))
            F=[[val() for _ in range(N+1)] for _ in range(nF)]
            V=[[val() for _ in range(N+1)] for _ in range(nF)]
            Z=[val() if k%2 else Q(0) for k in range(N+1)]
            T=[val() if k%2 else Q(0) for k in range(N+1)]
            P=[val() if k%2 else Q(0) for k in range(N+1)]
            delta=Q(3,17)
            a=direct(F,V,Z,T,P,delta,N); b=source(F,V,Z,T,P,delta,N)
            assert a==b, (N,it,a,b)
            assert not any(a[::2]); cases+=1; coeffs+=N+1
            for k in controls:
                if a!=source(F,V,Z,T,P,delta,N,k):controls[k]+=1
    assert all(controls.values())
    N=1603;F=1408;cells=0;offdiag=0;diag=0;power_cells=0
    for d in range(N+1):
        a=[0]*(d+1)
        for i in range((d-1)//2+1):a[i]+=1;a[d-i]+=1;offdiag+=1
        if d%2==0:a[d//2]+=1;diag+=1
        assert a==[1]*(d+1)
    for j in range(N+1):
        for r in range((j&1)^1,N-j+1,2):
            assert (j+r)%2==1 and j+r<=N;cells+=1
        power_cells+=len(range(j,N+1,2))
    assert cells==sum(d+1 for d in range(1,N+1,2))==644006
    print(json.dumps(dict(synthetic_cases=cases,exact_output_coefficients=coeffs,mutated_cases_rejected=controls,N=N,F=F,actual_index_cells=cells,frequency_pairs=F*(F+1)//2,offdiagonal_products_per_square=offdiag,diagonal_products_per_square=diag,power_cells=power_cells),indent=2))

if __name__=='__main__':main()
