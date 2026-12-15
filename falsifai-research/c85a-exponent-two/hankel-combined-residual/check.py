# Direct combined-residual Hankel range test. Arithmetic modulo p, with omega^2+omega+1=0.
# Full-column-rank augmented minor implies inconsistency over Q(omega), hence C.
import sys,json
from itertools import product

def run(p, maxR=6):
    inv=lambda a: pow(a%p,-1,p)
    omega=next(a for a in range(2,p) if (a*a+a+1)%p==0)
    a=lambda y: pow(omega,y[1],p)
    root=(0,0,0)
    def parent(y):
        b,g,h=y;return (1-b,(g-1-h%2)%3,h//2)
    def block(c):
        b,g,h=c;return [c,(1-b,(g+1)%3,2*h),(1-b,(g+2)%3,2*h+1)]
    def center(y, color):return y if y[0]==color else parent(y)
    v=block(root);ws=[center(y,1) for y in v]; cols=sorted(set(sum([block(c) for c in ws],[])))
    w=block(center(root,1));vs=[center(y,0) for y in w];rows=sorted(set(sum([block(c) for c in vs],[])))
    centers=set([root]+ws+[center(root,1)]+vs)
    for y in list(centers):
        while parent(y) not in centers:
            y=parent(y);centers.add(y)
    vertices=sorted(centers); index={y:i for i,y in enumerate(vertices)}
    assert all(parent(y) in centers for y in vertices)
    # max degree: enough odd rows for all variables, plus remainder controls.
    Nmax=9*((maxR+2)//2)+8*((maxR+1)//2); Z=2*(Nmax+4)+2*maxR+4; M=(Z+2)//2
    def solve(A,B):
        A=[[(x%p) for x in row]+[y%p] for row,y in zip(A,B)]
        N=len(A);m=len(A[0])-1
        piv=[];r=0
        for j in range(m):
            k=next((i for i in range(r,N) if A[i][j]),None)
            if k is None:continue
            A[k],A[r]=A[r],A[k];s=inv(A[r][j]);A[r]=[s*x%p for x in A[r]]
            for i in range(N):
                if i!=r and A[i][j]:
                    s=A[i][j];A[i]=[(x-s*y)%p for x,y in zip(A[i],A[r])]
            piv.append(j);r+=1
            if r==N:break
        bad=any(not any(row[:-1]) and row[-1] for row in A)
        sol=[0]*m
        if not bad:
            for i,j in enumerate(piv):sol[j]=A[i][-1]
        return r,bad,sol
    L=[]
    for y in vertices:
        row=[0]*len(vertices);sgn=1 if y[0]==0 else -1
        row[index[y]]=sgn;row[index[parent(y)]]+=sgn*inv(2);L.append(row)
    s={c:[0]*(M+1) for c in vertices}
    lam={(c,y):[a(y)]+[0]*M for c in vertices for y in block(c)}
    def conv(A,B,k):return sum(A[i]*B[k-i] for i in range(k+1))%p
    sq={key:[A[0]**2%p]+[0]*M for key,A in lam.items()}
    root_checks=match_checks=0
    for k in range(1,M+1):
        # zero current source coefficient, compute root perturbation
        for c in vertices:
            ac=a(c)
            for y in block(c):
                A=lam[c,y];ay=a(y)
                Q=sq[c,y];Q[k]=conv(A,A,k)
                A[k]=((3*ac*inv(2)*conv(s[c],A,k)-conv(Q,A,k))*inv(3*ay*ay))%p
        rhs=[]
        for y in vertices:
            cv=center(y,0);cw=center(y,1)
            rhs.append((-int(k==1)-lam[cv,y][k]+lam[cw,y][k])%p)
        rank,bad,sol=solve(L,rhs);assert rank==len(vertices) and not bad
        for c,x in zip(vertices,sol):
            s[c][k]=x
            for y in block(c):
                lam[c,y][k]=(lam[c,y][k]+x*(1 if y==c else -inv(2)))%p
                A=lam[c,y]
                Q=sq[c,y];Q[k]=conv(A,A,k)
                assert (conv(Q,A,k)-3*a(c)*inv(2)*(conv(s[c],A,k)+a(c)*s[c][k]))%p==0
                root_checks+=1
        for y in vertices:
            assert (lam[center(y,0),y][k]-lam[center(y,1),y][k]+int(k==1))%p==0
            match_checks+=1
    # Normalized eigenvector coefficient matrices, as formal series in z.
    def multiply(A,B,N=Z):
        return [sum(A[i]*B[k-i] for i in range(k+1))%p for k in range(N+1)]
    def inverse(A):
        B=[inv(A[0])]+[0]*Z
        for k in range(1,Z+1):B[k]=(-B[0]*sum(A[i]*B[k-i] for i in range(1,k+1)))%p
        return B
    def shift(A,d):
        return [(A[k-d] if 0<=k-d<len(A) else 0)%p for k in range(Z+1)]
    def unit():return [1]+[0]*Z
    eigen_checks=inverse_checks=0
    G_cache={};B_cache={}
    def eigenmat(c):
        nonlocal eigen_checks
        if c in G_cache:return G_cache[c]
        vs=block(c);G={}
        for y in vs:
            eigen=[lam[c,y][k//2] if k%2==0 else 0 for k in range(Z+2)]
            G[y,y]=unit()
            def gap(x):
                e=eigen[:Z+1];e[0]=(e[0]-a(x))%p;return inverse(e)
            if y==c:
                for x in vs[1:]:G[x,y]=shift(gap(x),1)
            else:
                e=eigen.copy();e[0]=0
                G[c,y]=shift(e,-1)
                x=next(x for x in vs if x!=c and x!=y)
                G[x,y]=multiply(shift(G[c,y],1),gap(x))
        source=[s[c][k//2] if k%2==0 else 0 for k in range(Z+2)]
        returns={x:[v*(a(c)-a(x))*inv(2)%p for v in shift(source,-1)] for x in vs[1:]}
        for x,y in product(vs,repeat=2):
            A=G[x,y];eigen=[lam[c,y][k//2] if k%2==0 else 0 for k in range(Z+2)]
            for k in range(Z+1):
                lhs=a(x)*A[k]
                if x==c:lhs+=sum(conv(returns[u],G[u,y],k) for u in vs[1:])
                elif k:lhs+=G[c,y][k-1]
                assert (lhs-conv(A,eigen,k))%p==0
                eigen_checks+=1
        G_cache[c]=G
        return G
    def matinv(c,G):
        nonlocal inverse_checks
        if c in B_cache:return B_cache[c]
        vs=block(c);B={(x,y):[int(x==y)]+[0]*Z for x in vs for y in vs}
        for k in range(1,Z+1):
            for x,y in product(vs,repeat=2):
                B[x,y][k]=-sum(G[x,z][j]*B[z,y][k-j] for z in vs for j in range(1,k+1))%p
        for x,y in product(vs,repeat=2):
            for k in range(Z+1):
                assert (sum(conv(B[x,z],G[z,y],k) for z in vs)-int(k==0 and x==y))%p==0
                inverse_checks+=1
        B_cache[c]=B
        return B
    G=eigenmat(root); F={x:[0]*(Z+1) for x in cols}
    for k,c in zip(v,ws):
        B=matinv(c,eigenmat(c))
        for x in block(c):
            term=multiply(G[root,k],B[k,x]);F[x]=[(u+w)%p for u,w in zip(F[x],term)]
    assert F[root][0]==1 and all(F[x][0]==int(x==root) for x in cols)
    assert all(F[x][k]==0 for x in cols for k in range(Z+1) if k%2!=(x[0]^root[0]))
    G2=matinv(center(root,1),eigenmat(center(root,1))); Fc={x:[0]*(Z+1) for x in rows}
    for k,c in zip(w,vs):
        B=eigenmat(c)
        for x in block(c):
            term=multiply(B[x,k],G2[k,root]);Fc[x]=[(u+w)%p for u,w in zip(Fc[x],term)]
    assert Fc[root]==F[root]
    assert all(Fc[x][k]==0 for x in rows for k in range(Z+1) if k%2!=(x[0]^root[0]))
    # For k>R, combined residual is in the sum of forward-shift spaces of the row and column of F.
    # The fixed linear pencil terms also are in that space, so F_(k-1)(root,root) must be in the span.
    seqs=[("row",x,F[x]) for x in cols]+[("col",x,Fc[x]) for x in rows if x!=root]
    out=[]
    for R in sorted(set([2,4,8,12,16,maxR]) & set(range(2,maxR+1))):
        variables=[(d,n,y,ss) for d in range(R+1) for n,y,ss in seqs if (d+1)%2==(y[0]^root[0])]
        N=len(variables);ks=list(range(R+1+(R%2),R+1+(R%2)+2*(N+4),2)) # odd k>R
        A=[[ss[k+d] for d,n,y,ss in variables] for k in ks];B=[F[root][k-1] for k in ks]
        rank,bad,_=solve(A,B)
        good_rank,good_bad,_=solve(A,[sum(x*(j+1) for j,x in enumerate(row))%p for row in A])
        assert rank==N and bad and good_rank==N and not good_bad
        out.append(dict(R=R,columns=N,rank=rank,augmented_rank=rank+int(bad),inconsistent=bad,full_rank=rank==N,positive_control=True))
    return dict(p=p,omega=omega,centers=len(centers),row_support=len(cols),col_support=len(rows),degree=Z,results=out,root_t2=s[root][1],root_t4=s[root][2],root_checks=root_checks,match_checks=match_checks,eigen_checks=eigen_checks,inverse_checks=inverse_checks)
if __name__=='__main__':
    maxR=int(sys.argv[1]) if len(sys.argv)>1 else 32
    print(json.dumps([run(p,maxR) for p in (1009,1093)],indent=2))
