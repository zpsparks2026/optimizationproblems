"""Exact triangle screening of original Cartesian containing boxes, no optimizer."""
import sys, itertools as it, math, json, bisect
from functools import lru_cache
from collections import Counter
import verify as v
Q=v.Q
@lru_cache(None)
def path_grid(a,b):
    lo,hi=v.path(a,b,Q)
    def fl(z):
        p,s,r=z;t=math.isqrt(r)
        return (p+t if s==1 else p-t-(t*t!=r) if s==-1 else p)//Q
    return -fl((-lo[0],-lo[1],lo[2])),fl(hi)
def tri(a,b,c):
    l,u=path_grid(a,b)
    return c[1]>=l and c[0]<=u

def leaf_count(A,B,C):
    ls=sorted(a for a,b in C);us=sorted(b for a,b in C)
    n=0
    for a in A:
        for b in B:
            l,u=path_grid(a,b)
            # If l > u no integer singleton is feasible, but an interval can span both.
            n+=len(C)-bisect.bisect_left(us,l)-(len(C)-bisect.bisect_right(ls,u))
    return n

def main():
    counts=Counter();base=Counter();one=Counter();leaf=Counter(); details=[]
    for m in v.masks():
        active=[(e,v.canon(v.flags(m,*e))) for e in v.EDGES if not m[v.I[e]] and any(a*b for a,b in v.flags(m,*e))]
        k=len(active); b=v.box(m);opts={e:list(v.options(f).values()) for e,f in active};n=math.prod(map(len,opts.values()));base[k]+=n
        tris=[tuple(it.combinations(t,2)) for t in it.combinations(range(4),3)]
        alive=True; joint=[]
        for tr in tris:
            a=[e for e in tr if e in opts];f=[e for e in tr if e not in opts]
            if not a:alive &= tri(*(b[e] for e in tr))
            elif len(a)==1:opts[a[0]]=[z for z in opts[a[0]] if tri(b[f[0]],b[f[1]],z)]
            else:joint.append(tr)
        nn=math.prod(map(len,opts.values())) if alive else 0;one[k]+=nn
        if not nn:final=0
        elif not joint:final=nn
        else:
            assert len(joint)==1 and len(joint[0])==3 and set(joint[0])==set(opts)
            final=leaf_count(*(opts[e] for e in joint[0]))
        assert 0<=final<=nn<=n
        counts[k]+=final;leaf[k]+=nn-final
        details.append([list(m),n,nn,final])
    # independent exact radical test for random and boundary cases
    import random
    rng=random.Random(29); checks=0
    for i in range(10000):
        A,B,C=[tuple(sorted((rng.randint(-Q,Q),rng.randint(-Q,Q)))) for _ in range(3)]
        l,u=v.path(A,B,Q);expected=v.cmp(l,(C[1]*Q,0,0))<=0 and v.cmp((C[0]*Q,0,0),u)<=0
        assert tri(A,B,C)==expected;checks+=1
    for i in range(100):
        A,B,C=[[tuple(sorted((rng.randint(-Q,Q),rng.randint(-Q,Q)))) for j in range(6)] for k in range(3)]
        assert leaf_count(A,B,C)==sum(tri(a,b,c)for a,b,c in it.product(A,B,C));checks+=216
    assert tri((0,0),(0,0),(-Q,Q)) and not tri((-Q,-Q),(-Q,-Q),(-Q,Q//2))
    result={'base':dict(base),'after_fixed_and_single':dict(one),'after_all_triangles':dict(counts),'leaf_exclusions':dict(leaf),'controls':checks,'details':details}
    print({k:x for k,x in result.items()if k!='details'});open('TRIANGLE_RESULT.json','w').write(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
