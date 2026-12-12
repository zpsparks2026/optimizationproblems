from math import comb
from collections import defaultdict
from fractions import Fraction as F
N=101; J=90; S=10**45
T=[{} for _ in range(N+1)]
# P = product over already known rooted types of (1-x)^-c.
# Q = same multiset generating product, with sign by number of children.
P=[defaultdict(int) for _ in range(N)];Q=[defaultdict(int) for _ in range(N)]
P[0][0]=Q[0][0]=1
for n in range(1,N+1,2):
    if n==1:T[n]={0:1}
    else:
        pair=defaultdict(int)
        for k in range(1,n-1,2):
            l=n-1-k
            if k>l: continue
            for a,c in T[k].items():
                for b,d in T[l].items():
                    if k==l and a>b:continue
                    pair[a+b]+=comb(c+1,2) if k==l and a==b else c*d
        for i,p in P[n-1].items():
            q=Q[n-1].get(i,0)
            assert (p+q)%2==0
            c=(p+q)//2-pair[i]
            assert c>=0
            if c:T[n][i+1]=c
    for i,c in T[n].items():
        # descending sizes preserve old polynomial rows
        for j in range(N-1,n-1,-1):
            for k in range(1,j//n+1):
                v=comb(c+k-1,k)
                for a,b in P[j-k*n].items():P[j][a+k*i]+=v*b
                for a,b in Q[j-k*n].items():Q[j][a+k*i]+=(-1)**k*v*b
print('counts',sum(len(t) for t in T),'control',T[9],flush=True)
# directed fixed-point interval arithmetic for scalar positive functions
C=lambda a,b=1: (a*S//b,-(-a*S//b))
D=lambda s: C(F(s).numerator,F(s).denominator)
add=lambda x,y:(x[0]+y[0],x[1]+y[1])
sub=lambda x,y:(x[0]-y[1],x[1]-y[0])
ceil=lambda a,b:-(-a//b)
def mul(x,y):
    a=[i*j for i in x for j in y];return min(a)//S,ceil(max(a),S)
def div(x,y):
    assert y[0]>0
    a=[F(i*S,j) for i in x for j in y];return int(min(a)//1),ceil(max(a).numerator,max(a).denominator)
def power(x,k):
    r=C(1)
    while k:
        if k%2:r=mul(r,x)
        x=mul(x,x);k//=2
    return r
def ex(x):
    assert 0<=x[0]<=x[1]<=4*S
    t=r=C(1)
    for j in range(1,101):t=div(mul(t,x),C(j));r=add(r,t)
    return r[0],r[1]+2*div(mul(t,x),C(101))[1]
def evalT(z,A):
    return sumI([mul(mul(power(z,n-4*i),power(mul(power(z,4),A),i)),C(c)) for n,t in enumerate(T) for i,c in t.items()])
def sumI(l):return sum(x[0] for x in l),sum(x[1] for x in l)
def verify(g,z,a):
    G=D(g);Z=D(z);A=D(a);y=D('1.2390251');r=D('.69');one=C(1)
    q=sub(one,div(one,ex(div(one,G))))
    amin=div(one,mul(G,q));assert Z[0]>q[1] and A[0]>amin[1]
    assert mul(power(Z,4),A)[1]<power(r,4)[0]
    terms={}
    for j in range(2,J+1):
        x=evalT(power(Z,j),power(A,j));terms[j]=(x[0],add(x,mul(y,power(r,(j-1)*(N+2))))[1])
    def tail(k):return div(mul(terms[2],power(r,k-2)),mul(C(k),sub(one,power(r,2))))[1]
    E=add(sumI([div(terms[j],C(j)) for j in range(2,J+1,2)]),(0,tail(J+2)))
    O=add(sumI([div(terms[j],C(j)) for j in range(3,J+1,2)]),(0,tail(J+1)))
    e=ex(add(y,O));cosh=div(add(e,div(one,e)),C(2));psi=sub(sub(mul(ex(E),cosh),one),div(add(power(y,2),terms[2]),C(2)))
    m=sub(y,mul(Z,add(one,mul(A,psi))))
    print('margin',m, 'scale',S,'PASS',m[0]>0,flush=True)
verify('1.0477660839','0.614961326929781285297807452349','1.551986211833792603350480625940')
