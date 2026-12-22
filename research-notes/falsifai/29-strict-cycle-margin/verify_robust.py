"""Uniform strict-boundary cycle screen for the pinned all-mask boxes.
Run with assertions: python verify_robust.py TABLES.json
The previous verify.py and TABLES.json supply the exact source boxes.
"""
import itertools as it, math, json
from functools import lru_cache
from pathlib import Path
import verify as v
from closed_oracle import cycle_test

D=2*v.Q
S=10**6  # directed integer enclosure scale for radicals, not a tolerance

def shrink(t):
    l,u=t
    assert l<=u
    return (2*l,2*u) if l==u else (2*l+1,2*u-1)

@lru_cache(None)
def endpoint_intervals(A,B):
    # Return conservative upper bound for lower endpoint and lower bound for upper endpoint.
    a,b=A;c,d=B
    assert -D<=a<=b<=D and -D<=c<=d<=D
    def root_lower(x,y):return math.isqrt((D*D-x*x)*(D*D-y*y)*S*S)
    lo=-D*D*S if a+c<=0<=b+d else (a*c*S-root_lower(a,c) if a+c>0 else b*d*S-root_lower(b,d))
    hi=D*D*S if max(a,c)<=min(b,d) else (b*c*S+root_lower(b,c) if b<c else a*d*S+root_lower(a,d))
    return lo,hi

def edges(x,y,z):return [tuple(sorted((x,y))),tuple(sorted((y,z)))]

def bound(b,options,cycle):
    a,c,f,g=cycle
    # Choose either diagonal so that each length-two path depends on at most one active variable.
    P,R=edges(a,c,f),edges(a,g,f)
    if any(sum(e in options for e in T)>1 for T in (P,R)):
        P,R=edges(c,f,g),edges(c,a,g)
    def ranges(T):
        A=[e for e in T if e in options]
        assert len(A)<=1
        return [endpoint_intervals(*x) for x in it.product(*(options.get(e,(b[e],)) for e in T))]
    p,r=ranges(P),ranges(R)
    return min(min(y for x,y in r)-max(x for x,y in p),min(y for x,y in p)-max(x for x,y in r)),len(p)+len(r)

def main():
    masks=v.masks();assert len(masks)==462
    counts=[0]*4; tests=[0]*4; total_paths=0;minimum=[None]*4; min_case=[None]*4; singleton=0;width1=0
    for m in masks:
        b={e:shrink(t) for e,t in v.box(m).items()}
        O={e:tuple(shrink(t) for t in v.options(v.canon(v.flags(m,*e))).values()) for e in v.EDGES if not m[v.I[e]] and any(a*b for a,b in v.flags(m,*e))}
        k=len(O);counts[k]+=math.prod(map(len,O.values()));tests[k]+=1
        singleton+=sum(l==u for e in O for l,u in v.options(v.canon(v.flags(m,*e))).values())
        width1+=sum(u-l==1 for e in O for l,u in v.options(v.canon(v.flags(m,*e))).values())
        for cyc in v.CYCLES:
            margin,n=bound(b,O,cyc);total_paths+=n
            assert 4*margin>3*D*D*S,(m,cyc,margin)
            if minimum[k] is None or margin<minimum[k]:minimum[k]=margin;min_case[k]=[m,cyc]
    assert counts==[28,1501,2920292,30849379] and tests==[28,21,357,56]
    # Negative controls: two incompatible paths, and opening a singleton is not allowed.
    neg={(0,1):(-D,D//2),(2,3):(-D,D//2),(0,2):(-16000,-16000),(0,3):(-16000,-16000),(1,2):(-16000,-16000),(1,3):(D//2,D//2)}
    assert min(bound(neg,{},c)[0] for c in v.CYCLES)<0 and not cycle_test(neg,D)
    assert shrink((0,0))==(0,0) and shrink((0,1))==(1,1)
    assert singleton==0 and width1==1114
    # Fixed-upper star gluing fails after inward shifts; this is not a cycle counterexample.
    f=v.canon(((1125,1125),(0,0)))
    assert (-11249,-7343) in tuple(map(shrink,v.options(f).values()))
    assert 2*11251**2-D**2-(-7343*D)==30002
    result=dict(mask_counts=tests,tuple_counts=counts,path_enclosures=total_paths,margin_numerators=minimum,margin_denominator=D*D*S,min_cases=min_case,active_singleton_options=singleton,active_width_one_options=width1,negative_controls=3,fixed_star_failure_numerator=30002)
    print(json.dumps(result,indent=2));Path('ROBUST_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
