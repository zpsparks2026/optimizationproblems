"""Exact formal trace identities; not a bounded-operator witness or native run."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial

def words(m):
    for pos in combinations(range(2*m), m):
        s=['D']*(2*m)
        for j in pos:s[j]='X'
        yield ''.join(s)
def degree(w):return w.count('D')-w.count('X')
@lru_cache(None)
def rook(w, reverse=False):
    """Ordinary normal order: coefficient indexed by number of identity contractions."""
    pairs=[i for i in range(len(w)-1) if w[i:i+2]=='DX']
    if not pairs:return (1,)
    i=pairs[-1] if reverse else pairs[0]
    a=rook(w[:i]+'XD'+w[i+2:],reverse);b=rook(w[:i]+w[i+2:],reverse)
    out=[0]*max(len(a),len(b)+1)
    for j,c in enumerate(a):out[j]+=c
    for j,c in enumerate(b):out[j+1]+=c
    return tuple(out)

def model(n,t,K,reverse=False,mutate=False):
    k=(n//2) # ceil((n-1)/2)
    @lru_cache(None)
    def defect(w):
        assert degree(w)==0
        j=len(w)//2
        assert j<n
        return sum(c*K.get(j-h,Q(0)) for h,c in enumerate(rook(w,reverse)))
    H=[Q(1)]
    for m in range(1,n+1):
        f=sum(t**(-i)*sum(comb(m-1,h)*comb(i,h)*factorial(h)*K.get(m-1-h,Q(0)) for h in range(i+1)) for i in range(m))
        H.append((m*H[-1]+f)/(t-1))
    @lru_cache(None)
    def trace(w):
        assert degree(w)==0
        pairs=[i for i in range(len(w)-1) if w[i:i+2]=='DX']
        if not pairs:return H[len(w)//2]
        i=pairs[-1] if reverse else pairs[0]; p,q=w[:i],w[i+2:]
        fac=t**((-1 if mutate else 1)*degree(p))
        return trace(p+'XD'+q)+trace(p+q)+fac*defect(q+p)
    # alternative direct identity for sorted recurrence via rook coefficients
    for m in range(1,n+1):
        f=sum(t**(-i)*defect('X'*(m-1-i)+'D'*(m-1)+'X'*i) for i in range(m))
        assert (t-1)*H[m]==m*H[m-1]+f
    return trace,H,defect

def main():
    counts=dict(normal_order=0,word_values=0,cyclic=0,swaps=0,sorted_recurrence=0,recovered_K=0,two_defect_paths=0,two_defect_rotations=0,negative=0)
    for n in range(3,8):
        k=n//2
        for t in [Q(2,3),Q(3,5)]:
            K={j:Q((-1)**j*(j+2),j+1) for j in range(k,n)}
            a,H,defect=model(n,t,K); b,Hb,_=model(n,t,K,True)
            assert H==Hb;counts['sorted_recurrence']+=n
            # Recover every K_j from H_0,...,H_n using the nonzero diagonal.
            recovered={}
            for m in range(1,n+1):
                f=sum(t**(-i)*sum(comb(m-1,h)*comb(i,h)*factorial(h)*recovered.get(m-1-h,Q(0)) for h in range(1,i+1)) for i in range(m))
                recovered[m-1]=((t-1)*H[m]-m*H[m-1]-f)/sum(t**(-i) for i in range(m))
                assert recovered[m-1]==K.get(m-1,0);counts['recovered_K']+=1
            for m in range(1,n+1):
                for w in words(m):
                    assert rook(w)==rook(w,True);counts['normal_order']+=1
                    v=a(w);assert v==b(w);counts['word_values']+=1
                    assert v==t**degree(w[0])*a(w[1:]+w[0]);counts['cyclic']+=1
                    for i in range(2*m-1):
                        if w[i:i+2]=='DX':
                            p,q=w[:i],w[i+2:]
                            assert v-a(p+'XD'+q)==a(p+q)+t**degree(p)*defect(q+p);counts['swaps']+=1
            bad,_,_=model(n,t,K,mutate=True)
            assert any(bad(w)!=a(w) for w in words(k+1));counts['negative']+=1
        # Enumerate first two-defect gap lengths and possible D counts.
        # Every ordinary factor advances by at most one, hence only all-lower paths can close.
        N=n-1
        for length in range(2*N+1):
            for ell in range(length+1):
                feasible=ell>=N and length-ell>=N
                assert feasible==(length==2*N and ell==N);counts['two_defect_paths']+=1
        t=Q(2,3);T={}
        for p in range(N//2+1):
            T[p]=Q(p+1,p+2);T[N-p]=t**(N-2*p)*T[p]
        for p in range(N+1):
            assert T[p]==t**(2*p-N)*T[N-p];counts['two_defect_rotations']+=1
        assert T[0]!=T[N];counts['negative']+=1
    print(counts)
if __name__=='__main__':main()
