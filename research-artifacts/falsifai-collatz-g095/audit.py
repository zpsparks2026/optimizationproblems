from fractions import Fraction as Q
from math import gcd
from random import Random
import json

A=Q(65,48)**2
B=Q(65,64)**2*Q(7,3)**2
C=Q(65,64)**2*Q(1,3)**2
assert 65**19*3 > 64**19*4
assert 19**4 < 2**17
assert 3**100 < 2**159 and 3**125 > 2**198
assert 14000*(32768+2) < 2**32768
assert Q(109,250)*Q(159,100)+Q(52,125)*Q(17,8) < Q(1583,1000)-Q(1,200)
assert Q(109,250)-Q(83,200) < Q(83,200)/19
assert 2*Q(83,200)>Q(109,250)
for q in range(1,8):
    for p in range(q//2+1):
        assert (q-2*p)*A+p*B<19
for q,p in [(8,2),(9,1),(10,0)]:
    assert (q-2*p)*A+p*B<19
# Negative controls: the extra equal-sign alias at these boundaries is not certified.
for q,p in [(8,3),(9,2),(10,1)]:
    assert (q-2*p)*A+p*B>=19

def det(M):
    M=[list(r) for r in M]; n=len(M); s=1; last=1
    for k in range(n-1):
        if not M[k][k]:
            p=next((i for i in range(k+1,n) if M[i][k]),None)
            if p is None:return 0
            M[k],M[p]=M[p],M[k];s=-s
        v=M[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                x=M[i][j]*v-M[i][k]*M[k][j]
                q,r=divmod(x,last); assert not r
                M[i][j]=q
            M[i][k]=0
        last=v
    return s*M[-1][-1] if n else 1

def sylvester(f,a):
    d=len(f)-1;b=[-4]+[0]*(a-1)+[3]; n=d+a
    M=[]
    for g,count in ((f,a),(b,d)):
        for i in range(count):M.append([0]*i+g+[0]*(n-i-len(g)))
    return abs(det(M))

def folded(f,a):
    f=f+[0]*(2*a-len(f)); return [3*f[i]+4*f[i+a] for i in range(a)]

def quotient_det(f,a):
    # Matrix of multiplication by 9F in Q[X]/(X^a-4/3).
    # Degree <2a, hence at most two wraps, all integral after scale 9.
    M=[[0]*a for _ in range(a)]
    for j in range(a):
        for i,c in enumerate(f):
            q,r=divmod(i+j,a);M[r][j]+=c*4**q*3**(2-q)
    return abs(det(M))

def bound(f,a):
    d=len(f)-1; h=folded(f,a)
    # Exact rational energy upper enclosure, not the actual algebraic energy.
    return sum(Q(c*c,9)*(Q(65,64)**2 if i<=d-a else Q(16,9)) for i,c in enumerate(h))

def ev(f,w,R):
    z=0
    for c in reversed(f):z=(z*w+c)%R
    return z

def verify(f,a,clock=None):
    d=len(f)-1; assert f[-1] and abs(f[0])==1 and d<2*a and 19*max(0,d-a)<=a
    res=sylvester(f,a); assert res
    assert res*9**a==3**d*quotient_det(f,a)
    S=bound(f,a)
    assert res*res<=3**(2*d)*S**a
    # Independent exact algebraic Parseval identity: pair-products whose
    # exponent difference is 0 mod a, grouping by residue before weights.
    cross=[Q(0) for _ in range(a)]
    for i,x in enumerate(f):
        for j,y in enumerate(f):
            if x and y and (i-j)%a==0:
                cross[i%a]+=x*y*Q(4,3)**(i//a+j//a)
    assert cross==[Q(c*c,9) for c in folded(f,a)]
    if clock:
        m,k=clock;R=2**k-3**m
        u=pow(m,-1,k);v=(1-u*m)//k
        w=pow(2,u,R)*pow(3,v,R)%R
        assert pow(w,m,R)==2%R and pow(w,k,R)==3%R and (3*pow(w,a,R)-4)%R==0
        assert res%gcd(R,ev(f,w,R))==0
    return S

rng=Random(9513); count=0; alias_same=alias_opposite=0; gcd_controls=0
for a in [3,5,7,9,19,20,23]:
    for z in range(22):
        d=rng.randrange(1,a+a//19+1);f=[rng.choice([-1,0,1]) for _ in range(d+1)]; f[0]=1;f[-1]=rng.choice([-1,1]); verify(f,a);count+=1
    if a>=19:
        for x in [-1,1]:
            for y in [-1,1]:
                f=[1,x]+[0]*(a-2)+[y,1];verify(f,a);count+=1
                alias_same+=int(y==1)+int(x==1);alias_opposite+=int(y==-1)+int(x==-1)

# Physical rational cycles: compute rank-zero numerator directly along time;
# compare the distinguished root identity and exact common denominator.
physical=transitions=0
for m,k in [(5,8),(7,12),(9,16),(11,18),(13,21),(15,26),(17,27),(19,31),(23,37),(29,46)]:
    R=2**k-3**m
    if R<=1 or gcd(m,k)!=1:continue
    a=2*m-k
    if not 1<=a:continue
    u=pow(m,-1,k);v=(1-u*m)//k;w=pow(2,u,R)*pow(3,v,R)%R
    for z in range(12):
        # Enforce d<=a+floor(a/19) on this toy clock, not large theorem slope.
        limit=min(k-m-1,a+a//19-1)
        if limit<1:continue
        e=[0]*m
        for i in range(1,limit+1):e[i]=rng.randrange(2)
        P=[1]+[e[i-1]-e[i] for i in range(1,m)]+[e[-1]]
        while len(P)>1 and P[-1]==0:P.pop()
        S=verify(P,a,(m,k));count+=1;gcd_controls+=1
        rank=0;clock=0;U=0
        for t in range(m):
            U+=3**(m-1-t)*2**clock*(1+e[rank]); nxt=(rank+2*m-k)%m; di=(k+nxt-rank)//m;clock+=di;rank=nxt
        assert rank==0 and clock==k
        y=Q(U,R);delta=y.denominator;assert delta==R//gcd(R,ev(P,w,R));physical+=1
        for t in range(m):
            nxt=(rank+2*m-k)%m;di=(k+nxt-rank)//m;Y=(3*y+1+e[rank])/2**di;x=y/2**e[rank];X=Y/2**e[nxt];val=di+e[nxt]-e[rank]
            assert val>=1 and x.numerator%2 and X.numerator%2 and X.denominator==delta and X*2**val==3*x+1
            y=Y;rank=nxt;transitions+=1
        assert y==Q(U,R)
# Unit coefficient matters: F=B is common-root countercontrol.
for a in [2,3,7]:assert sylvester([-4]+[0]*(a-1)+[3],a)==0
# Opposite alias signs must be preserved rather than replaced by a signed sum.
assert B>C and Q(65,64)**2*Q(1,3)**2==C
print(json.dumps(dict(resultant_parseval_controls=count,alias_same_controls=alias_same,alias_opposite_controls=alias_opposite,physical_cycle_controls=physical,physical_transitions=transitions,composite_gcd_controls=gcd_controls,shared_root_negative_controls=3,scalar_guards='PASS',weights=[str(A),str(B),str(C)],scope='local exact controls; not native or large-clock proof'),indent=2))
# Independent B2: 2 X^b - 3, no alias for degree strictly below b.
assert Q(109,250)<Q(3,4)*Q(73,125)
assert Q(15,8)**2>Q(3,2)**3
assert Q(113,8)**6<2**23
assert Q(109,250)+Q(117,200)*Q(23,12)<Q(1583,1000)-Q(1,50)
assert 10**3<2**10
assert Q(117,200)*Q(8,3)<Q(1583,1000)-Q(1,50)

def generic_sylvester(f,a,b,c):
    d=len(f)-1;g=[-c]+[0]*(a-1)+[b];n=d+a
    return abs(det([[0]*i+h+[0]*(n-i-len(h)) for h,cnt in ((f,a),(g,d)) for i in range(cnt)]))

def generic_norm(f,a,b,c):
    # d<a -> at most one wrap in multiplication matrix; scale by b.
    M=[[0]*a for _ in range(a)]
    for j in range(a):
        for i,x in enumerate(f):
            q,r=divmod(i+j,a);M[r][j]+=x*c**q*b**(1-q)
    return abs(det(M))

b2=0
for b in [3,4,7,9,13,17,23]:
    for z in range(24):
        d=rng.randrange(1,b);f=[rng.choice([-1,0,1]) for _ in range(d+1)];f[0]=1;f[-1]=rng.choice([-1,1]);res=generic_sylvester(f,b,2,3)
        assert res and res*2**b==2**d*generic_norm(f,b,2,3)
        S=1+(sum(x*x for x in f)-1)*Q(9,4)
        assert res*res<=2**(2*d)*S**b
        if 4*d<=3*b:
            S2=1+(sum(x*x for x in f)-1)*Q(15,8)
            assert res*res<=2**(2*d)*S2**b
        b2+=1
# Two-window folding compression, with unit constant after folding.
assert Q(21,1000)*37+Q(13,19)<Q(1583,1000)-Q(1,10)
assert 7*2**10<2**13
folded_controls=0
for a in [5,7,11,13,19]:
    for h in range(1,min(5,a)):
        for z in range(12):
            lo=[1]+[rng.randrange(-1,2) for _ in range(h)]
            hi=[-1]+[rng.randrange(-1,2) for _ in range(h)]
            F=lo+[0]*(a-h-1)+hi
            G=[3*x+4*y for x,y in zip(lo,hi)];assert abs(G[0])==1
            while len(G)>1 and G[-1]==0:G.pop()
            # Multiplication by 3 is a unit in odd clock denominators; exact
            # identity in the quotient, checked coefficient-by-coefficient.
            assert folded(F,a)==G+[0]*(a-len(G))
            for w in [1,2,3,4,7,11]:
                R=abs(3*w**a-4)
                if R>1 and gcd(3,R)==1:assert gcd(R,ev(F,w,R))==gcd(R,ev(G,w,R))
            folded_controls+=1
print(json.dumps(dict(B2_resultant_controls=b2,two_window_fold_controls=folded_controls,extra_scalar_guards='PASS'),indent=2))
