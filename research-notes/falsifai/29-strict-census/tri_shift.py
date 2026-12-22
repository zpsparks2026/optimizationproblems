import verify as v, math,itertools as it,bisect,functools
from closed_oracle import path,cmp
Q=20000
@functools.lru_cache(None)
def span(a,b):
    l,h=path(a,b,Q)
    def fl(t):
        p,s,r=t; z=math.isqrt(r);return (p+s*z-int(s==-1 and z*z!=r))//Q
    return -fl((-l[0],-l[1],l[2])),fl(h)
def shrink(t):
    l,u=t;return (2*l+1,2*u-1) if l<u else (2*l,2*u)

def main():
    failed=0; checks=0; masks=0; maxfails=[]; fail_masks=[]
    with open('BOXES.txt','w') as out:
      for m in v.masks():
        b=v.box(m); O={e:tuple(v.options(v.canon(v.flags(m,*e))).values()) for e in v.EDGES if not m[v.I[e]] and any(a*b for a,b in v.flags(m,*e))}; opts=[O.get(e,(b[e],)) for e in v.EDGES];n=math.prod(map(len,opts));
        print(len(O),*m,*(len(A) for A in opts),file=out)
        for A in opts:print(*(x for t in A for x in t),file=out)
        for T in it.combinations(range(4),3):
            E=list(it.combinations(T,2)); A,B,C=sorted((tuple(map(shrink,O.get(e,(b[e],)))) for e in E),key=len);lo=sorted(t[0] for t in C);hi=sorted(t[1] for t in C);bad=0
            for a,c in it.product(A,B):
                l,h=span(a,c); checks+=1
                if l>h:
                    # path can be narrower than an integer unit, but disjoint rejection sets might overlap for singleton at fractional? l=h+1; impossible overlap since endpoints integer.
                    assert l==h+1
                bad+=bisect.bisect_left(hi,l)+len(lo)-bisect.bisect_right(lo,h)
            if bad:
                fail_masks.append((m,T,bad,n));failed+=bad;maxfails.append(bad)
        masks+=1
    print('triangle failed local combinations',failed,'checks',checks,'masks',masks,'failure cases',len(fail_masks));print(fail_masks[:20]);
if __name__=='__main__':main()
