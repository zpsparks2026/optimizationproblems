#!/usr/bin/env python3
"""Exact integer/rational verifier for D5 nine-deletion orbit 67.
Convention: squared norm 2, pairwise inner product <= 1.
Requires Python 3.9+ and NumPy (int64 arithmetic only in graph). Exploratory floating-point results not used.
"""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
from math import gcd, lcm
import hashlib, json

N=5
ROOTS=tuple(tuple(a if k==i else b if k==j else 0 for k in range(N))
            for i,j in combinations(range(N),2) for a,b in product((-1,1),repeat=2))
D=((1,1,0,0,0),(1,0,1,0,0),(1,0,0,1,0),(1,0,0,0,1),
   (1,-1,0,0,0),(0,1,0,0,1),(0,-1,0,0,1),(0,0,1,0,1),(0,0,0,1,1))
RSET=set(ROOTS); assert len(RSET)==40 and len(set(D))==9 and set(D)<=RSET
ROWS=tuple((r,1) for r in ROOTS if r not in D)
E=tuple(tuple(int(k==i) for k in range(N)) for i in range(N))
CAPS=((1,0,0,1,1),(1,0,1,0,1),(1,-1,0,0,1),(1,1,0,0,1))

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def norm(n,d=1):
    assert d
    if d<0:n,d=neg(n),-d
    g=gcd(d,*n)
    return tuple(x//g for x in n),d//g

def row(c,d):
    c=tuple(map(F,c));d=F(d)
    m=lcm(*(x.denominator for x in (*c,d)))
    n=tuple(int(x*m) for x in c);z=int(d*m);g=gcd(z,*n)
    return (tuple(x//g for x in n),z//g) if g else (n,z)

@lru_cache(maxsize=65536)
def rank4(rows):
    a=[list(r) for r in rows];k=0
    if len(a)<4:return False
    for j in range(N):
        i=next((i for i in range(k,len(a)) if a[i][j]),None)
        if i is None:continue
        a[i],a[k]=a[k],a[i]
        for l in range(k+1,len(a)):
            if a[l][j]:
                x,y=a[k][j],a[l][j]
                a[l]=[x*z-y*w for z,w in zip(a[l],a[k])]
                g=gcd(*a[l]);a[l]=[z//g for z in a[l]] if g else a[l]
        k+=1
        if k==4:return True
    return False

stats={'clips':0,'sphere_secants':0,'empty_or_nonspherical':0,'splits':0}
def clip(cell,c):
    """Clip convex hull by c*x<=rhs; retain endpoints and crossing edges.
    Active-row rank>=4 includes every genuine edge of an ambient R^5
    polyhedron, including in lower-dimensional faces. Extra intersections
    are harmless since they are feasible convex combinations.
    """
    v,rows=cell; a,b=c
    if not v:return cell
    stats['clips']+=1
    s=[b*d-dot(a,n) for n,d in v]
    if min(s)>=0:return cell
    if max(s)<0:return (),rows+(c,)
    active=[frozenset(i for i,(r,h) in enumerate(rows) if dot(r,n)==h*d) for n,d in v]
    out=set(u for u,z in zip(v,s) if z>=0)
    for i in range(len(v)):
        if s[i]<=0:continue
        ni,di=v[i]
        for j in range(len(v)):
            if s[j]>=0:continue
            common=active[i]&active[j]
            if len(common)<4 or not rank4(tuple(sorted(set(rows[k][0] for k in common)))):continue
            nj,dj=v[j];p,q=s[i],-s[j]
            u=norm(tuple(q*x+p*y for x,y in zip(ni,nj)),q*di+p*dj)
            # The signed slacks are numerators of rational slacks; formula
            # uses unnormalised numerator vectors and denominators.
            assert dot(a,u[0])==b*u[1]
            out.add(u)
    newrows=rows+(c,);v=tuple(sorted(out))
    assert all(dot(r,n)<=h*d for n,d in v for r,h in newrows)
    return v,newrows

def qnum(u):return dot(u[0],u[0])
def isroot(u):return u[1]==1 and u[0] in RSET

def possible(v):
    # Strict convexity: if all vertices have norm<=sqrt(2), then a
    # norm-sqrt(2) point must itself be an equal-norm vertex.
    return any(qnum(u)>2*u[1]**2 or qnum(u)==2*u[1]**2 and not isroot(u) for u in v)

def bounds(v):
    return tuple((min(F(n[i],d) for n,d in v),max(F(n[i],d) for n,d in v)) for i in range(N))

def tighten(cell):
    v,rows=cell
    if not possible(v):stats['empty_or_nonspherical']+=1;return None
    for _ in range(2):
        lu=bounds(v);L=[(l*128).__floor__() for l,u in lu];U=[(u*128).__ceil__() for l,u in lu]
        # x_i^2 <= (l_i+u_i)x_i-l_i u_i. Exact outer dyadic bounds.
        c=row(tuple(-128*(l+u) for l,u in zip(L,U)),-2*128**2-dot(L,U))
        v,rows=clip((v,rows),c);stats['sphere_secants']+=1
        if not possible(v):stats['empty_or_nonspherical']+=1;return None
    return v,rows

def dist_ge2(u,v):
    n,d=u;m,e=v
    # ||n/d-m/e||² >= 2, exact integer arithmetic.
    return (qnum(u)*e*e+qnum(v)*d*d-2*dot(n,m)*d*e)>=2*d*d*e*e

def maxdist_lt2(v,w):return not any(dist_ge2(x,y) for x in v for y in w)

def initial():
    # Any actual norm-sqrt(2) point lies in [-2,2]^5.
    v=tuple((p,1) for p in product((-2,2),repeat=5))
    rows=tuple((s,2) for e in E for s in (e,neg(e)))
    cell=v,rows
    for c in ROWS:cell=clip(cell,c)
    return cell

def partition(cell):
    # Exhaustiveness verified directly: all points outside six closed
    # regions lie strictly inside these six upper inequalities.
    uncovered=cell
    for c in [(E[0],1),(E[4],1)]+[(cap,2) for cap in CAPS]:uncovered=clip(uncovered,c)
    v=uncovered[0]
    assert all(qnum(u)<=2*u[1]**2 for u in v), 'uncovered region has norm>sqrt2 vertex'
    eq=[u for u in v if qnum(u)==2*u[1]**2]
    assert all(isroot(u) or dot(E[0],u[0])==u[1] or dot(E[4],u[0])==u[1] or any(dot(c,u[0])==2*u[1] for c in CAPS) for u in eq)
    print('uncovered_closed_polytope',len(v),'norm2_vertices',len(eq),'all forbidden or on covered boundary',flush=True)
    cells=[]
    for i in range(6):
        if i<4:
            cs=[(E[0],1),(E[4],1),(neg(CAPS[i]),-2)]
            cs.extend((tuple(x-y for x,y in zip(CAPS[j],CAPS[i])),0) for j in range(4) if i!=j)
        elif i==4:cs=[(neg(E[0]),-1)]
        else:cs=[(neg(E[4]),-1),(E[0],1)]
        p=cell
        for c in cs:p=clip(p,c)
        p=tighten(p)
        if p:cells.append((i,p))
    return cells

def split(cell,force):
    i,(v,rows)=cell
    if not force and maxdist_lt2(v,v):return [cell]
    lu=bounds(v);j=max(range(N),key=lambda j:lu[j][1]-lu[j][0]);l,u=lu[j]
    if l==u:return [cell]
    mid=F(round((u+l)*8),16)
    if not l<mid<u:mid=(l+u)/2
    out=[];stats['splits']+=1
    for s in (-1,1):
        z=tighten(clip((v,rows),row(tuple(s*x for x in E[j]),s*mid)))
        if z:out.append((i,z))
    return out

def graph(cells):
    # Exact outward fixed-point interval distance bound. Deliberately
    # over-approximates the compatibility graph, never deletes an edge
    # needed by an actual kissing pair. Integer operations only.
    import numpy as np
    scale=2**20
    lo=[];hi=[];offsets=[0]
    for _,(v,_) in cells:
        assert maxdist_lt2(v,v)
        for n,d in v:
            lo.append(tuple(x*scale//d for x in n))
            hi.append(tuple(-((-x*scale)//d) for x in n))
        offsets.append(len(lo))
    L=np.array(lo,dtype=np.int64); U=np.array(hi,dtype=np.int64)
    assert np.all(L<=U) and np.all(U-L<=1)
    # Every coordinate of every vertex is within the starting [-2,2] box.
    # All differences <=4*scale, sum of five squares <2^63.
    assert np.all(L>=-2*scale) and np.all(U<=2*scale)
    assert 5*(4*scale)**2<2**63
    n=len(cells);adj=[0]*n
    for i in range(n):
        end=offsets[i+1]
        dl=np.abs(L[offsets[i]:end,None,:]-U[None,:end,:]);du=np.abs(U[offsets[i]:end,None,:]-L[None,:end,:])
        maxima=np.maximum(dl,du)
        q=np.max(np.sum(maxima*maxima,axis=2),axis=0)
        cell_max=np.maximum.reduceat(q,offsets[:i+1])
        assert cell_max[i]<2*scale*scale
        for j in np.flatnonzero(cell_max[:i]>=2*scale*scale):
            j=int(j);adj[i]|=1<<j;adj[j]|=1<<i
    return adj

def color(P,adj):
    ordered=[];colors=[];k=0
    while P:
        k+=1;Q=P;independent=0
        while Q:
            x=Q&-Q;i=x.bit_length()-1
            assert not adj[i]&independent
            independent|=x;P^=x;Q^=x;Q&=~adj[i]
            ordered.append(i);colors.append(k)
    return ordered,colors

def no_clique(adj,target):
    calls=0;prunes=0;maxdepth=0
    def rec(P,k):
        nonlocal calls,prunes,maxdepth
        calls+=1;maxdepth=max(maxdepth,k)
        if k>=target:return False
        order,colors=color(P,adj)
        for v,c in zip(reversed(order),reversed(colors)):
            if k+c<target:prunes+=1;return True
            assert P>>v&1
            if not rec(P&adj[v],k+1):return False
            P&=~(1<<v)
        return True
    result=rec((1<<len(adj))-1,0)
    return result,{'calls':calls,'color_prunes':prunes,'max_search_depth':maxdepth}

def independent_no_clique(adj,target):
    # Separate branch rule, with an independently constructed greedy
    # coloring upper bound. Order vertices by induced degree.
    calls=0
    @lru_cache(maxsize=200000)
    def rec(P,k):
        nonlocal calls
        calls+=1
        if k==0:return False
        if P.bit_count()<k:return True
        verts=[i for i in range(len(adj)) if P>>i&1]
        verts.sort(key=lambda i:(P&adj[i]).bit_count(),reverse=True)
        classes=[]
        for i in verts:
            for j,S in enumerate(classes):
                if not S&adj[i]:classes[j]|=1<<i;break
            else:classes.append(1<<i)
        for S in classes:
            assert all(not (adj[i]&S) for i in verts if S>>i&1)
        if len(classes)<k:return True
        # Branch on a vertex in the smallest color class: every k-clique
        # either includes it or is entirely in P without it.
        S=min(classes,key=int.bit_count);v=(S&-S).bit_length()-1
        return rec(P&adj[v],k-1) and rec(P&~(1<<v),k)
    result=rec((1<<len(adj))-1,target)
    return result,calls

def main():
    initial_cell=initial();print('initial_vertices',len(initial_cell[0]),flush=True)
    cells=partition(initial_cell)
    history=[]
    for it in range(8):
        cells=[z for cell in cells for z in split(cell,it>4)]
        bad=sum(not maxdist_lt2(z[0],z[0]) for _,z in cells)
        history.append({'iteration':it,'cells':len(cells),'large_diameter_cells':bad})
        print(history[-1],flush=True)
    print('exact cells prepared',flush=True);adj=graph(cells);n=len(adj);edges=sum(a.bit_count() for a in adj)//2
    for i,a in enumerate(adj):
        assert not (a>>i&1)
        assert all(bool(a>>j&1)==bool(adj[j]>>i&1) for j in range(n))
    result,search=no_clique(adj,12)
    print('exact graph',n,edges,'no 12 clique',result,search,flush=True)
    assert result, 'graph does not prove target'
    open('GRAPH.json','w').write(json.dumps(adj,separators=(',',':'))+'\n'); independent,calls=independent_no_clique(adj,12)
    assert independent
    print('independent search',independent,calls,flush=True)
    # Negative control: K12 must not be certified 12-clique-free.
    K12=[((1<<12)-1)^(1<<i) for i in range(12)]
    assert not no_clique(K12,12)[0] and not independent_no_clique(K12,12)[0]
    # K11 is 12-clique-free; checks target off-by-one.
    K11=[((1<<11)-1)^(1<<i) for i in range(11)]
    assert no_clique(K11,12)[0] and independent_no_clique(K11,12)[0]
    assert dist_ge2(((1,1,0,0,0),1),((1,0,1,0,0),1))
    assert not dist_ge2(((1,1,0,0,0),1),((1,1,0,0,0),1))
    data={'root_count':len(ROOTS),'retained_count':len(ROWS),'initial_vertices':len(initial_cell[0]),'history':history,'graph_vertices':n,'graph_edges':edges,'graph_sha256':hashlib.sha256(json.dumps(adj,separators=(',',':')).encode()).hexdigest(),'search':search,'independent_calls':calls,'stats':stats,'controls_passed':4,'conclusion':'no 12 nonroot additions for mask 67'}
    print(json.dumps(data,indent=2));open('OBSERVED.json','w').write(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
