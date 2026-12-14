"""Direct joint-test exact rational-grid matrix certificate for the frozen A/B rounds.
The only rounding is per row, all products and sums are exact integers thereafter.
The supplied rates are the printed lower floors in Lu Table 2; physical transfer
remains a cited theorem, not a result of this numerical checker.
"""
from fractions import Fraction as F
from itertools import product
from count_joint import ROWS, REAL7, bit, atom, exact_joint
import json, sys
S=10**9; f=F('2.2292'); t=F('1.00001'); n=28; dim=994
layout=(0,)*14+(1,)*14; holes=((14,2),(27,5))
ETA=F(313436531305,10**12)
B={144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROUNDS=[
 ('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),
 ('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884')]
def prices(seed,params):
 z=F(seed);s,v,p,q=map(F,params); beta=z/3
 D=12+44*s; N=48+2*D*v; x=(4+4*z)/N; y=F(1,16)
 U=beta*ETA*(3*x+180*y); R=beta*F(B[183],10**12)/U
 cases=[(252,F(251,22),s**251),(641,640/D,v**640),(144,137*x+6*y,p**137*q**6),(182,3*R+178*y,p**9*q**718/U**3)]
 ok=[h>0 and u>0 and h*(h-beta*ETA*u)<beta**2*ETA*F(B[b],10**12) for b,u,h in cases]
 return N*p,128*q,ok

def rowgrid(X,Y,upper):
    A=X/f**7; C=(64+Y)/f**7
    table={}
    for p in range(n):
        omit=2 if p==14 else 5 if p==27 else -1
        bits=[j for j in REAL7 if j!=omit]
        for r in ROWS:
            m=sum(bit(r,j) for j in bits)
            val=S*A**m*C**(len(bits)-m)*F(2-bit(r,4))/f
            w=(val.numerator+(val.denominator-1 if upper else 0))//val.denominator
            assert (w-1<val<=w if upper else w<=val<w+1)
            assert w>=0
            table[p,r]=w
    return table

def unrestricted(table,s,t,reverse=False):
    # Ignore both score tests, retain closedness and two hole restrictions.
    mat=[[1,0],[0,1]]
    for p in (range(n-1,-1,-1) if reverse else range(n)):
        M=[[0,0],[0,0]]
        for r in ROWS:
            if p==14 and bit(r,2)!=s or p==27 and 1-bit(r,5)!=t:continue
            a,c,*_=atom(r,layout[p]);
            if reverse:a,c=c,a
            M[a][c]+=table[p,r]
        mat=[[sum(mat[i][k]*M[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    return mat[0][0]+mat[1][1]

def compare(M,target):
    a,b,c,d=M; h=(F(target)/f)**dim*S**n
    if h<=max(a,d):return 1 if h<max(a,d) or b*c>0 else 0
    delta=(h-a)*(h-d)-b*c
    return 1 if delta<0 else -1 if delta>0 else 0

def main():
    assert F(ROUNDS[1][0])<F(ROUNDS[0][2]); out=[]; controls=0
    for seed,params,target in ROUNDS:
        X,Y,ok=prices(seed,params); assert all(ok)
        for k in range(4):
            ps=list(map(F,params));ps[k]*=F(1001,1000)
            assert not all(prices(seed,ps)[2]);controls+=1
        Lgrid=rowgrid(X,Y,False); Ugrid=rowgrid(X*t**-718,Y*t**9,True); Vgrid=rowgrid(X*t**6,Y*t**-137,True)
        L=[]; Lold=[]; U=[]; V=[]; inter=[]; diagnostics=[]
        for s,t0 in product((0,1),repeat=2):
            a,m=exact_joint(layout,s,t0,holes,lambda p,r:Lgrid[p,r]);b,k=exact_joint(layout,s,t0,holes,lambda p,r:Lgrid[p,r],True)
            assert a==b
            assert a[0]==unrestricted(Lgrid,s,t0)==unrestricted(Lgrid,s,t0,True)
            L.append(a[4]); Lold.append(a[0]-a[1]-a[2]);inter.append(a[3]);diagnostics.append([m,k])
            u=unrestricted(Ugrid,s,t0);v=unrestricted(Vgrid,s,t0)
            assert u==unrestricted(Ugrid,s,t0,True) and v==unrestricted(Vgrid,s,t0,True)
            U.append(u); V.append(v)
        assert min(L+U+V)>0 and all(a==b+c for a,b,c in zip(L,Lold,inter))
        assert (compare(L,target),compare(U,target),compare(V,target))==(1,-1,-1)
        assert compare(L,'2.22970')!=1 and compare(U,'2.228')!=-1 and compare(V,'2.228')!=-1;controls+=3
        # Check the actual strict gain over the same-row-grid subtraction method.
        assert min(inter)>0
        out.append(dict(seed=seed,target=target,params=params,lower=L,tail1=U,tail2=V,bonferroni_lower=Lold,intersection=inter,peak_states=diagnostics,price_tests=ok,signs=[1,-1,-1]))
        print('PASS',seed,target,'exact joint count; forward/reverse; all tails; strict gain over subtraction',flush=True)
    json.dump(dict(scope='exact row-grid joint-test certificate; conditional on cited physical filling theorem, no native receipt',scale=S,macro_denominator=S**n,dimension=dim,rounds=out,negative_controls=controls),open(sys.argv[1] if len(sys.argv)>1 else 'weighted_joint.json','w'),indent=2)
if __name__=='__main__':main()
