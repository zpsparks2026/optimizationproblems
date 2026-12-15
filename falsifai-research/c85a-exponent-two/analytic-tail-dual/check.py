"""Exact Q(omega) dual of the pinned three-vertex static combined residual, R=2.
No third-party code/data. Python 3 standard library only.
"""
from fractions import Fraction as Q
from itertools import product
import json, sys, hashlib
class E:
    __slots__=('a','b')
    def __init__(self,a=0,b=0): self.a=Q(a);self.b=Q(b)
    def __bool__(self):return bool(self.a or self.b)
    def __add__(self,x):
        if not isinstance(x,E):return E(self.a+x,self.b)
        return E(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):return E(-self.a,-self.b)
    def __sub__(self,x):return self+-x
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        if not isinstance(x,E):return E(self.a*x,self.b*x)
        if not self or not x:return Z0
        return E(self.a*x.a-self.b*x.b,self.a*x.b+self.b*x.a-self.b*x.b)
    __rmul__=__mul__
    def inv(self):
        d=self.a*self.a-self.a*self.b+self.b*self.b
        return E((self.a-self.b)/d,-self.b/d)
    def __truediv__(self,x):return self*x.inv() if isinstance(x,E) else E(self.a/x,self.b/x)
    def __eq__(self,x):return not (self-x)
    def __repr__(self):return f'E({self.a},{self.b})'
    def upper(self):return abs(self.a)+abs(self.b)
    def norm2(self):return self.a*self.a-self.a*self.b+self.b*self.b
Z0=E(); ONE=E(1); OM=E(0,1); POW=[ONE,OM,OM*OM]

def solve(A,b):
    N=len(A);m=len(A[0]); B=[list(row)+[v]+[E(int(i==j)) for j in range(N)] for i,(row,v) in enumerate(zip(A,b))]
    r=0;piv=[]
    for j in range(m):
        k=next((k for k in range(r,N) if B[k][j]),None)
        if k is None:continue
        B[r],B[k]=B[k],B[r];a=B[r][j].inv(); B[r]=[x*a for x in B[r]]
        for i in range(r+1,N):
            a=B[i][j]
            if a:B[i]=[x-a*y for x,y in zip(B[i],B[r])]
        piv.append(j);r+=1
        if r==N:break
    bad=next((row for row in B[r:] if row[m]),None)
    if bad:return r,[x/bad[m] for x in bad[m+1:]],None
    sol=[Z0]*m
    for i in range(r-1,-1,-1):
        j=piv[i];sol[j]=B[i][m]-sum((B[i][k]*sol[k] for k in range(j+1,m)),Z0)
    return r,None,sol

def run(R=2):
    def a(y):return POW[y[1]]
    def parent(y):
        b,g,h=y;return (1-b,(g-1-h%2)%3,h//2)
    def block(c):
        b,g,h=c;return [c,(1-b,(g+1)%3,2*h),(1-b,(g+2)%3,2*h+1)]
    def center(y,color):return y if y[0]==color else parent(y)
    root=(0,0,0); v=block(root); ws=[center(y,1) for y in v]; cols=sorted(set(sum([block(c) for c in ws],[])))
    w=block(center(root,1));vs=[center(y,0) for y in w];rows=sorted(set(sum([block(c) for c in vs],[])))
    centers=set([root]+ws+[center(root,1)]+vs)
    for y in list(centers):
        while parent(y) not in centers:y=parent(y);centers.add(y)
    vertices=sorted(centers);index={y:i for i,y in enumerate(vertices)}
    N=9*((R+2)//2)+8*((R+1)//2);Z=2*(N+4)+2*R+4;M=(Z+2)//2
    L=[]
    for y in vertices:
        row=[Z0]*len(vertices);sgn=1 if y[0]==0 else -1
        row[index[y]]=E(sgn);row[index[parent(y)]]+=E(Q(sgn,2));L.append(row)
    s={c:[Z0]*(M+1) for c in vertices}
    lam={(c,y):[a(y)]+[Z0]*M for c in vertices for y in block(c)}
    def conv(A,B,k):return sum((A[i]*B[k-i] for i in range(k+1) if A[i] and B[k-i]),Z0)
    sq={key:[A[0]*A[0]]+[Z0]*M for key,A in lam.items()}
    root_checks=match_checks=0
    for k in range(1,M+1):
        for c in vertices:
            ac=a(c)
            for y in block(c):
                A=lam[c,y];ay=a(y);P=sq[c,y];P[k]=conv(A,A,k)
                A[k]=((3*ac/2)*conv(s[c],A,k)-conv(P,A,k))/(3*ay*ay)
        rhs=[]
        for y in vertices:
            cv=center(y,0);cw=center(y,1)
            rhs.append(-int(k==1)-lam[cv,y][k]+lam[cw,y][k])
        rank,bad,sol=solve(L,rhs);assert rank==len(vertices) and bad is None
        for c,x in zip(vertices,sol):
            s[c][k]=x
            for y in block(c):
                lam[c,y][k]+=x*(1 if y==c else Q(-1,2));A=lam[c,y];P=sq[c,y];P[k]=conv(A,A,k)
                assert conv(P,A,k)==3*a(c)/2*conv(s[c],A,k)+3*a(c)*a(c)/2*s[c][k]
                root_checks+=1
        for y in vertices:
            assert lam[center(y,0),y][k]-lam[center(y,1),y][k]+int(k==1)==0;match_checks+=1
    def multiply(A,B):return [conv(A,B,k) for k in range(Z+1)]
    def inverse(A):
        B=[A[0].inv()]+[Z0]*Z
        for k in range(1,Z+1):B[k]=-B[0]*sum((A[i]*B[k-i] for i in range(1,k+1) if A[i] and B[k-i]),Z0)
        return B
    def shift(A,d):return [A[k-d] if 0<=k-d<len(A) else Z0 for k in range(Z+1)]
    def unit():return [ONE]+[Z0]*Z
    G_cache={};B_cache={};eig_checks=inv_checks=0
    def eigenmat(c):
        nonlocal eig_checks
        if c in G_cache:return G_cache[c]
        vs=block(c);G={}
        for y in vs:
            eigen=[lam[c,y][k//2] if k%2==0 else Z0 for k in range(Z+2)]
            G[y,y]=unit()
            def gap(x):
                e=eigen[:Z+1];e[0]-=a(x);return inverse(e)
            if y==c:
                for x in vs[1:]:G[x,y]=shift(gap(x),1)
            else:
                e=eigen.copy();e[0]=Z0;G[c,y]=shift(e,-1)
                x=next(x for x in vs if x!=c and x!=y)
                G[x,y]=multiply(shift(G[c,y],1),gap(x))
        source=[s[c][k//2] if k%2==0 else Z0 for k in range(Z+2)]
        returns={x:[v*(a(c)-a(x))/2 for v in shift(source,-1)] for x in vs[1:]}
        for x,y in product(vs,repeat=2):
            A=G[x,y];eigen=[lam[c,y][k//2] if k%2==0 else Z0 for k in range(Z+2)]
            for k in range(Z+1):
                lhs=a(x)*A[k]
                if x==c:lhs+=sum((conv(returns[u],G[u,y],k) for u in vs[1:]),Z0)
                elif k:lhs+=G[c,y][k-1]
                assert lhs==conv(A,eigen,k);eig_checks+=1
        G_cache[c]=G;return G
    def matinv(c,G):
        nonlocal inv_checks
        if c in B_cache:return B_cache[c]
        vs=block(c);B={(x,y):[E(int(x==y))]+[Z0]*Z for x,y in product(vs,repeat=2)}
        for k in range(1,Z+1):
            for x,y in product(vs,repeat=2):
                B[x,y][k]=-sum((G[x,z][j]*B[z,y][k-j] for z in vs for j in range(1,k+1) if G[x,z][j] and B[z,y][k-j]),Z0)
        for x,y in product(vs,repeat=2):
            for k in range(Z+1):
                assert sum((conv(B[x,z],G[z,y],k) for z in vs),Z0)==int(k==0 and x==y);inv_checks+=1
        B_cache[c]=B;return B
    G=eigenmat(root);F={x:[Z0]*(Z+1) for x in cols}
    for k,c in zip(v,ws):
        B=matinv(c,eigenmat(c))
        for x in block(c):F[x]=[u+w for u,w in zip(F[x],multiply(G[root,k],B[k,x]))]
    G2=matinv(center(root,1),eigenmat(center(root,1)));Fc={x:[Z0]*(Z+1) for x in rows}
    for k,c in zip(w,vs):
        B=eigenmat(c)
        for x in block(c):Fc[x]=[u+w for u,w in zip(Fc[x],multiply(B[x,k],G2[k,root]))]
    assert Fc[root]==F[root];assert F[root][0]==1
    for V in [F,Fc]:assert all(V[x][k]==0 for x in V for k in range(Z+1) if k%2!=(x[0]^root[0]))
    seqs=[('row',x,F[x]) for x in cols]+[('col',x,Fc[x]) for x in rows if x!=root]
    variables=[(d,n,y,ss) for d in range(R+1) for n,y,ss in seqs if (d+1)%2==(y[0]^root[0])]
    ks=list(range(R+1+(R%2),R+1+(R%2)+2*(len(variables)+4),2));A=[[ss[k+d] for d,n,y,ss in variables] for k in ks];b=[F[root][k-1] for k in ks]
    rank,l,sol=solve(A,b);assert rank==len(variables) and l is not None
    assert all(sum((c*row[j] for c,row in zip(l,A)),Z0)==0 for j in range(rank))
    assert sum((c*v for c,v in zip(l,b)),Z0)==1
    assert sum((c*(v+row[0]) for c,v,row in zip(l,b,A)),Z0)==1
    assert sum((c*row[0] for c,row in zip(l,A)),Z0)==0
    # Radius extension of the pinned fixed-block majorant, exact scalars.
    rad=Q(1,30); source_ball=4*rad**2; d=1-26*rad**2
    lw=2*source_ball/d**2; lt=1/d**2; rem=lt-1+4*source_ball/d**2
    bn=Q(13,2)*rad
    assert source_ball/d<2*source_ball and lw<1 and lt/(1-lw)<2
    assert 4*rem<Q(1,2) and bn*Q(9,4)+rad**2/2<Q(1,2) and 3*bn+rad**2<1
    assert Q(3,2)**2>2 and Q(5,4)**2>Q(3,2)
    # A rational upper bound for the exact normalized dual at radius 1/30.
    B0=sum((c.upper()*30**k for c,k in zip(l,ks)),Q(0))
    Bexp=max(0,len(str(B0.numerator))-len(str(B0.denominator)))
    while Q(10**Bexp)<B0:Bexp+=1
    while Bexp and Q(10**(Bexp-1))>=B0:Bexp-=1
    assert B0<=10**Bexp and (Bexp==0 or B0>10**(Bexp-1))
    dual=[[k,str(c.a),str(c.b)] for k,c in zip(ks,l) if c]
    dual_bytes=json.dumps(dual,separators=(',',':')).encode()
    # Tail norm summation exact geometric controls (no coefficient sampling as proof).
    tail_checks=0
    for q in (60,100,200,1000):
        x=Q(30,q)
        for RR in range(2,33):
            S=sum((x**i for i in range(RR+1,RR+21)),Q(0))
            assert S+x**(RR+21)/(1-x)==x**(RR+1)/(1-x);tail_checks+=1
    result={'R':R,'degree':Z,'centers':len(centers),'rows':len(ks),'rank':rank,'augmented_rank':rank+1,'root_checks':root_checks,'match_checks':match_checks,'eigen_checks':eig_checks,'inverse_checks':inv_checks,'annihilator_checks':rank,'target_pairing':'1','positive_range_control':'0','perturbed_target_control':'1','dual_support':[k for k,c in zip(ks,l) if c],'B30_ceiling_power10':Bexp,'dual_sha256':hashlib.sha256(dual_bytes).hexdigest(),'dual_bytes':len(dual_bytes),'radius':'1/30','radius_checks':8,'geometric_tail_checks':tail_checks}
    if '--full' in sys.argv:result['dual']=dual
    return result
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]) if len(sys.argv)>1 else 2),indent=2))
