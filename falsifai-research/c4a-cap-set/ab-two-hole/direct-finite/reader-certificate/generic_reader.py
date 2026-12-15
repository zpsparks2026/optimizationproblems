#!/usr/bin/env python3
"""Exhaustive local endpoint choice certificate in F2 and F2^2.
No third-party source data. Python 3, no external packages.
"""
from itertools import combinations, chain
import json

def spaces(w):
    return [frozenset(s) for k in range(1,2**w+1) for s in combinations(range(2**w),k)
            if 0 in s and all(a^b in s for a in s for b in s)]

def small_groups(items):
    return chain.from_iterable(combinations(items,k) for k in (1,2))

def dot(f,v): return (f&v).bit_count()%2

def audit():
    res={}
    for w in (1,2):
        S=spaces(w); up=down=uv=lf=0; uh={}; dh={}
        for A in S:
            pred=[B for B in S if B<A and len(A)==2*len(B)]
            succ=[B for B in S if A<B and len(B)==2*len(A)]
            for P in small_groups(pred):
                choices=[v for v in A if all(v not in B for B in P)]
                assert choices,(w,A,P)
                up+=1; uv+=len(P)
                uh[str(len(choices))]=uh.get(str(len(choices)),0)+1
            for Q in small_groups(succ):
                choices=[f for f in range(2**w) if all(dot(f,v)==0 for v in A)
                         and all(all(dot(f,v)==1 for v in B-A) for B in Q)]
                assert choices,(w,A,Q)
                down+=1; lf+=len(Q)
                dh[str(len(choices))]=dh.get(str(len(choices)),0)+1
        res[str(w)]={"subspaces":len(S),"upper_systems":up,"lower_systems":down,
                     "upper_candidate_constraints":uv,"lower_candidate_constraints":lf,
                     "upper_choice_histogram":uh,"lower_choice_histogram":dh}
    S=spaces(2); lines=[A for A in S if len(A)==2]
    assert len(lines)==3
    assert not any(all(v not in A for A in lines) for v in range(4))
    assert not any(all(all(dot(f,v)==1 for v in A-{0}) for A in lines) for f in range(4))
    res['controls']={'three_lines_no_common_vector':True,'three_lines_no_common_functional':True}
    return res
if __name__=='__main__': print(json.dumps(audit(),sort_keys=True,indent=2))
