from fractions import Fraction as F
from itertools import combinations,product
from math import prod

def det(A):
    if not A: return F(1)
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]]) for j,x in enumerate(A[0]))

def inv(A):
    n=len(A); d=det(A)
    return [[(-1)**(i+j)*det([[A[k][l] for l in range(n) if l!=i] for k in range(n) if k!=j])/d for j in range(n)] for i in range(n)]

def dot(x,y): return sum(a*b for a,b in zip(x,y))
def matvec(A,x): return [dot(r,x) for r in A]
G=[[F(1),-F(7,8),-F(1,4)],[-F(7,8),F(1),F(1,8)],[-F(1,4),F(1,8),F(1)]]
J=inv(G); L=max(sum(map(abs,r)) for r in J); e=F(1,11000); delta=2*e*L; h=F(9,20); wmax=F(1,2)-h
A=[[G[i][j] for j in (0,2)] for i in (0,2)]; ai=inv(A); beta=matvec(ai,[G[0][1],G[2][1]]); s=1-dot(beta,[G[0][1],G[2][1]])
base=2*h*h/(1+G[0][2]); lin=h/(1+G[0][2]); losses=[-wmax*b/s for b in beta]; coeff=[lin-loss for loss in losses]
assert det(G)==F(27,128) and L==F(28,3) and beta==[-F(9,10),-F(1,10)] and s==F(9,40)
assert base==F(27,50) and coeff==[F(2,5),F(26,45)] and base-delta>F(1,2)
# Exact bilinear polynomial lower bound: verify coefficients on full interval box by
# multiaffine vertex enumeration (including unphysical coordinate pairs, so stronger).
verts=list(product((-F(1),-h),(h,F(1,2)),(-F(1),-h)))
mins=min(dot(t,matvec(J,u)) for t,u in product(verts,repeat=2));assert mins==base
# Check eight corners for each vector, perturbed H via all eight off-diagonal extremes,
# exact inverse; each cross remains above .5 even without physical norm restrictions.
worst=F(100); n=0
for signs in product((-1,1),repeat=3):
    H=[r[:] for r in G]
    for (i,j),v in zip(combinations(range(3),2),signs): H[i][j]=H[j][i]=G[i][j]+e*v
    assert all(det([r[:k] for r in H[:k]])>0 for k in (1,2,3))
    hi=inv(H)
    for t,u in product(verts,repeat=2):
        v=dot(t,matvec(hi,u)); worst=min(worst,v); n+=1
assert worst>F(1,2)
# Sharpness: exact 6-point Gram, rank 5; all nontrivial offdiagonals <= 1/2.
t=[-h,h,-h]; q=dot(t,matvec(J,t)); assert q==base
W=[G[i]+[t[i]]*3 for i in range(3)]+[t+[F(1) if i==j else F(31,100) for j in range(3)] for i in range(3)]
counts={}; neg=[]
for k in range(1,7):
    ds=[det([[W[i][j] for j in ids] for i in ids]) for ids in combinations(range(6),k)];counts[k]=(len(ds),str(min(ds)),str(max(ds)));assert min(ds)>=0
assert det(W)==0 and any(det([[W[i][j] for j in ids] for i in ids])>0 for ids in combinations(range(6),5))
assert max(W[i][j] for i,j in combinations(range(6),2))<=F(1,2)
# 4-point residual simplex requires rank 3 in addition to rank 3 of anchors.
W4=[G[i]+[t[i]]*4 for i in range(3)]+[t+[F(1) if i==j else q-(1-q)/3 for j in range(4)] for i in range(4)]
assert max(W4[i][j] for i,j in combinations(range(7),2))<=F(1,2)
assert det(W4)==0 and any(det([[W4[i][j] for j in ids] for i in ids])>0 for ids in combinations(range(7),6))
# weaker threshold h=.4 fails at center with t=(-h,h,-h)
assert dot([-F(2,5),F(2,5),-F(2,5)],matvec(J,[-F(2,5),F(2,5),-F(2,5)]))==F(32,75)<F(1,2)
print('L',L,'delta',delta,'base',base,'robust lower',base-delta,'margin',base-delta-F(1,2),'coeff',coeff)
print('center vertex pairs',len(verts)**2,'min',mins,'perturbed corner tests',n,'min',worst)
print('sharpness Gram principal minors',counts,'rank5, seven-point control rank6')
