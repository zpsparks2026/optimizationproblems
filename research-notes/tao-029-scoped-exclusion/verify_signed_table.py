from fractions import Fraction as F
from hashlib import sha256
from math import sqrt
from random import Random
import json
V=F(9649499849332599,800000000000000)
S2=F(9,20); Sp=F(671,1000); D=100000
assert Sp*Sp>S2 and F(12,5)**2>S2*V
def A(x): return F(15,8)*x**3-F(3,4)*x
def R(x): return 1-F(5,4)*x*x
def larger(k,t):
    x=F(k,D)
    if x*x>=F(4,5): return True
    if x*x<F(1,20): return False
    p=A(x)-t
    return p>0 and 3*p*p>R(x)**3
def endpoint(t):
    if t>=0 and t*t>=S2:
        assert F(89442,D)**2<F(4,5)<F(89443,D)**2
        return F(89443,D)
    assert t*t<=S2
    lo,hi=0,D
    while hi-lo>1:
        mid=(lo+hi)//2
        if larger(mid,t): hi=mid
        else: lo=mid
    assert larger(hi,t) and not larger(hi-1,t)
    return F(hi,D)
def fs(x): return f'{x.numerator}/{x.denominator}'
rows=[]; empty=[]
for i,(L,U,l0,u) in enumerate([(F(0),F(1),F(0),F(1)),(F(1),F(4),F(1),F(2)),(F(4),F(9),F(2),F(3)),(F(9),V,F(3),F(34731,10000))]):
    assert l0*l0<=L and u*u>=U
    for j in range(12):
        r0,r1=F(j,5),F(j+1,5)
        if r0*r0>S2*U:
            empty.append((i,j)); continue
        l=max(l0,r0/Sp)
        assert l<=u
        s0,s1=r0/u,(r1/l if l else Sp)
        a,b=endpoint(-s0),endpoint(s1)
        assert 0<a<=b
        A0,B0=a*u,b*u
        delta=gamma=None
        if l:
            delta=(b*b-a*a)/(a/l+b/u)
            gamma=a*a+delta*a/l
            assert gamma==b*b-delta*b/u and a*a<=gamma<b*b
        rows.append((i,j,L,U,r0,r1,l,u,a,b,A0,B0,delta,gamma))
assert len(rows)==34 and len(empty)==14
canonical='\n'.join('|'.join([str(i),str(j),fs(l),fs(u),fs(a),fs(b),fs(A0),fs(B0),fs(delta) if delta is not None else 'null',fs(gamma) if gamma is not None else 'null']) for i,j,L,U,r0,r1,l,u,a,b,A0,B0,delta,gamma in rows)+'\n'
print('canonical_rows_sha256',sha256(canonical.encode()).hexdigest())
# Construct an actual rational five-spectrum for every rectangle not eliminated by the global skew cap.
# Floating approximation locates a witness only; membership and all inequalities are checked exactly.
def spectrum(t): return [1+3*t,F(-1),-t,-t,-t]
def skew_float(t):
    w=[1+3*t,-1,-t,-t,-t]; return sum(x**3 for x in w)/sum(x*x for x in w)**1.5
witnesses=[]
for i,j,L,U,r0,r1,l,u,a,b,A0,B0,delta,gamma in rows:
    qtarget=(max(L,r0*r0/S2)+U)/2
    assert qtarget>0 and qtarget<U
    rt=(float(r0)+min(float(r1),sqrt(float(S2*qtarget))))/2
    st=rt/sqrt(float(qtarget)); lo,hi=0.,1.
    for _ in range(60):
        mid=(lo+hi)/2
        if skew_float(mid)>st: hi=mid
        else: lo=mid
    found=None
    for den in [10**6,10**8,10**10,10**12]:
        t=F(round((lo+hi)/2*den),den)
        x=spectrum(t)
        k=F(round(sqrt(float(qtarget/sum(y*y for y in x)))*den),den)
        x=[k*y for y in x]
        q2=sum(y*y for y in x); q3=sum(y**3 for y in x)
        if q2>0 and L<=q2<=U and r0*q2<=q3<=r1*q2:
            found=x; break
    assert found is not None,(i,j)
    for z in found:
        assert z*z<=b*b*q2
        assert z*z<=(B0-A0)*z+A0*B0
        if delta is not None: assert z*z<=delta*z+gamma*q2
    witnesses.append({'i':i,'j':j,'spectrum':[fs(y) for y in found],'q2':fs(q2),'q3':fs(q3)})
print('all_rectangles_have_exact_rational_spectrum_controls',len(witnesses))
print(json.dumps(witnesses,separators=(',',':')))
# Independent real-frame controls: a code subset consists of integer roots divided by sqrt(2).
roots=[]
for i in range(5):
 for j in range(i+1,5):
  for a in [-1,1]:
   for b in [-1,1]:
    x=[0]*5; x[i]=a; x[j]=b; roots.append(x)
rng=Random(291)
frame_count=pair_count=weighted_pair_count=0
for n in range(200):
    vs=rng.sample(roots,rng.randrange(20,40)); N=len(vs)
    H=[[5*sum(v[i]*v[j] for v in vs)-2*N*(i==j) for j in range(5)] for i in range(5)] # 10H
    H2=[[sum(H[i][k]*H[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
    q2=F(sum(H2[i][i] for i in range(5)),100); q3=F(sum(H2[i][j]*H[j][i] for i in range(5) for j in range(5)),1000)
    if not (0<q2<=V): continue
    rr=abs(q3)/q2; sign=-1 if q3<0 else 1
    eligible=[row for row in rows if row[2]<=q2<=row[3] and row[4]<=rr<=row[5]]
    assert eligible
    frame_count+=1
    for i,j,L,U,r0,r1,l,u,a,b,A0,B0,delta,gamma in eligible:
        # Use true-q2 operator, and absolute secant operator, in 100-scaled coordinates.
        matrices=[[[100*A0*B0*(k==m)+10*(B0-A0)*sign*H[k][m]-H2[k][m] for m in range(5)] for k in range(5)]]
        if delta is not None:
            matrices.append([[100*gamma*q2*(k==m)+10*delta*sign*H[k][m]-H2[k][m] for m in range(5)] for k in range(5)])
        for mi,M in enumerate(matrices):
            def bil(v,w): return sum(v[k]*M[k][m]*w[m] for k in range(5) for m in range(5))
            for v,w in zip(vs,vs[1:]+vs[:1]):
                vv,ww,vw=bil(v,v),bil(w,w),bil(v,w)
                assert vv>=0 and ww>=0 and vv*ww>=vw*vw
                if mi==0: pair_count+=1
                else: weighted_pair_count+=1
print(json.dumps({'frame_controls':frame_count,'absolute_pair_PSD':pair_count,'true_q2_pair_PSD':weighted_pair_count,'branch_witnesses':len(witnesses)},sort_keys=True))
