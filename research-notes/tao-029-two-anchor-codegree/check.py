from fractions import Fraction as F
from itertools import product, combinations
import json
H=F(3,5); HALF=F(1,2); S=F(1,26)

def ip(t,a,b):
    return (a[0]*b[0]+a[1]*b[1]-t*(a[0]*b[1]+a[1]*b[0]))/(1-t*t)

def cap(h,t,strict=False):
    if t==-1: return 0
    c=2*h*h/(1+t)
    ok=lambda a,b: a<b if strict else a<=b
    if ok(c,HALF): return 6
    return max((k for k in range(1,5) if ok(c,F(k+1,2*k))),default=0)

def psd_rank(G):
    G=[list(map(F,row)) for row in G]; rank=0
    while G:
        if any(G[i][i]<0 for i in range(len(G))): return False,rank
        i=next((i for i in range(len(G)) if G[i][i]>0),None)
        if i is None: return all(not x for row in G for x in row),rank
        idx=[j for j in range(len(G)) if j!=i]; p=G[i][i]
        G=[[G[j][k]-G[j][i]*G[i][k]/p for k in idx] for j in idx];rank+=1
    return True,rank

def witness(h,t,k,kind=None):
    c=2*h*h/(1+t)
    if (k==6 and kind!='simplex') or kind=='cross':
        R=[[F(1 if i==j else -1 if i//2==j//2 else 0) for j in range(k)] for i in range(k)]
    else:
        R=[[F(1) if i==j else -F(1,k-1) for j in range(k)] for i in range(k)]
    G=[[F(1),t]+[-h]*k,[t,F(1)]+[-h]*k]+[[-h,-h]+[c+(1-c)*R[i][j] for j in range(k)] for i in range(k)]
    return G

def valid(G): return all(G[i][i]==1 for i in range(len(G))) and all(G[i][j]<=HALF for i,j in combinations(range(len(G)),2))

counts=dict(heights=0,physical_pairs=0,positive_numerator=0,monotonic_derivatives=0,sharp_witnesses=0,strict_witnesses=0,boundary_witness_controls=0,higher_rank_controls=0,dense_positive_numerator=0,dense_derivative_checks=0,weighted_graph_checks=0,integer_transfer_checks=0,geometric_graph_checks=0)
assert F(625,1152)+F(1,400)<F(3,5)
assert -F(11,40)*F(2,5)+F(1,50)*F(13,20)==-F(97,1000)
assert 2*(1-S)/(F(1,3)-S)==F(150,23)<7
for t0 in range(-45,26):
    t=F(t0,50)
    A=[a for a in product([F(i,20) for i in range(12,21)],repeat=2) if ip(t,a,a)<=1]
    for a,b in product(A,repeat=2):
        aa=ip(t,a,a);bb=ip(t,b,b);p=ip(t,a,b)
        counts['heights']+=1
        assert p>=2*H*H/(1+t)
        assert p>=H*sum(a)/(1+t) and p>=H*sum(b)/(1+t)
        if p>HALF and (p-HALF)**2>(1-aa)*(1-bb):continue
        counts['physical_pairs']+=1
        assert aa<1 and bb<1
        if p<=HALF:
            counts['positive_numerator']+=1
            assert t>=F(11,25) and max(a+b)<=F(13,20) and min(a+b)>=H
            assert aa<F(3,5) and bb<F(3,5)
            assert (HALF-p)**2<=S*S*(1-aa)*(1-bb)
            for x,y,xx in [(a,b,aa),(b,a,bb)]:
                for i in range(2):
                    d=-(y[i]-t*y[1-i])*(1-xx)+(HALF-p)*(x[i]-t*x[1-i])
                    assert d<=-F(97,1000)
                    counts['monotonic_derivatives']+=1
# Refine the narrow positive-numerator region instead of relying on a coarse grid.
for t0 in range(88,101):
    t=F(t0,200)
    A=[a for a in product([F(i,200) for i in range(120,131)],repeat=2) if sum(a)<=F(5,4)]
    for a,b in product(A,repeat=2):
        aa=ip(t,a,a);bb=ip(t,b,b);p=ip(t,a,b)
        if p>HALF:continue
        counts['dense_positive_numerator']+=1
        assert aa<F(3,5) and bb<F(3,5)
        assert (HALF-p)**2<=S*S*(1-aa)*(1-bb)
        for x,y,xx in [(a,b,aa),(b,a,bb)]:
            for i in range(2):
                d=-(y[i]-t*y[1-i])*(1-xx)+(HALF-p)*(x[i]-t*x[1-i])
                assert d<=-F(97,1000)
                counts['dense_derivative_checks']+=1

def geometric_check(G,h):
    N=len(G);pairs=list(combinations(range(N),2));quads=list(combinations(range(N),4))
    E=lambda u,v:G[u][v]<-h
    for u,v in pairs:
        c=sum(E(u,z) and E(v,z) for z in range(N) if z not in (u,v))
        m=cap(h,G[u][v],True)
        assert c<=m
        counts['geometric_graph_checks']+=1

for h0,t0 in product(range(60,91),range(-90,51,5)):
    h=F(h0,100);t=F(t0,100);k=cap(h,t)
    if k:
        G=witness(h,t,k);p,r=psd_rank(G);assert p and r<=5 and valid(G)
        counts['sharp_witnesses']+=1
        geometric_check(G,h)
    k=cap(h,t,True)
    if k:
        hp=h+F(1,1000000)
        # A sufficiently small rational increment, if needed, exists by strict inequalities.
        while cap(hp,t)<k:hp=(hp+h)/2
        G=witness(hp,t,k);p,r=psd_rank(G);assert p and r<=5 and valid(G)
        assert all(G[i][j]<-h for i in range(2) for j in range(2,len(G)))
        counts['strict_witnesses']+=1
        geometric_check(G,h)
for h,t,k,kind in [(F(3,5),HALF,6,None),(F(13,20),HALF,4,None),(F(7,10),HALF,3,None)]:
    G=witness(h,t,k,kind);p,r=psd_rank(G);assert p and r<=5 and valid(G) and k==cap(h,t);counts['boundary_witness_controls']+=1
G=witness(F(13,20),HALF,5,'simplex');p,r=psd_rank(G);assert p and r==6 and valid(G);counts['higher_rank_controls']+=1
G=witness(F(3,5),HALF,7,'cross');p,r=psd_rank(G);assert p and r==6 and valid(G);counts['higher_rank_controls']+=1
# Exact local graph transfer: arbitrary integer caps 0..6 and possible c.
for m in range(7):
    for c in range(m+1):
        assert (m-1)*c>=c*(c-1);counts['integer_transfer_checks']+=1
# Test the lifted identity for all graphs on 5 vertices, with deterministic per-pair weights and valid caps.
N=5;pairs=list(combinations(range(N),2));quads=list(combinations(range(N),4))
for mask in range(1<<len(pairs)):
    E={p for j,p in enumerate(pairs) if mask>>j&1}
    edge=lambda u,v:tuple(sorted((u,v))) in E
    c={p:sum(edge(p[0],z) and edge(p[1],z) for z in range(N) if z not in p) for p in pairs}
    weights={p:1+(i%3) for i,p in enumerate(pairs)}
    M={p:c[p]+(i%2) for i,p in enumerate(pairs)}
    lhs=sum(weights[p]*((M[p]-1)*c[p]-c[p]*(c[p]-1)) for p in pairs)
    lift=0
    for q in quads:
        for p in combinations(q,2):
            x,y=[z for z in q if z not in p]
            a=int(edge(p[0],x) and edge(p[1],x));b=int(edge(p[0],y) and edge(p[1],y))
            lift+=weights[p]*((M[p]-1)*(a+b)-2*(N-3)*a*b)
    assert lift==(N-3)*lhs>=0;counts['weighted_graph_checks']+=1
print(json.dumps(counts,sort_keys=True))
