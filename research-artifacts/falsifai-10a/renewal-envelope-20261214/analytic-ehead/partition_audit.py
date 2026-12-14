from fractions import Fraction as F
from random import Random
import json

def validate(leaves,n,depth=2):
    # Independent occupancy test; does not use sort/cursor implementation.
    occupancy=[0]*(n<<depth)
    weight=[F(0)]*n
    for d,k,p in leaves:
        if not (type(d) is int and type(k) is int and type(p) is int and 0<=d<=depth and 0<=k<n<<d and k//(1<<d)==p):
            return False
        for j in range(k<<(depth-d),(k+1)<<(depth-d)):
            occupancy[j]+=1
        weight[p]+=F(1,1<<d)
    return all(x==1 for x in occupancy) and all(w==1 for w in weight)

def replay(n,fail,depth=1):
    queue=[(0,k,k) for k in reversed(range(n))]; leaves=[]; seen=[]
    while queue:
        d,k,p=queue.pop();seen.append((d,k,p))
        if (d,k) in fail:
            if d>=depth: raise ValueError('unresolved leaf')
            queue.extend([(d+1,2*k+1,p),(d+1,2*k,p)])
        else: leaves.append((d,k,p))
    assert len(seen)==2*len(leaves)-n
    assert validate(leaves,n,depth)
    return leaves,seen
n=2048; rng=Random(2158)
fail={(0,k) for k in rng.sample(range(n),44)}
leaves,seen=replay(n,fail)
assert (len(leaves),len(seen))==(2092,2136)
# Arbitrary exact rational caps; mixed-depth weights must preserve the integral.
caps=[F((k%23)+1,17+(k%11)) for k in range(n)]
orig=sum(c*c for c in caps)/n
weighted=sum(caps[p]**2/F(1<<d) for d,k,p in leaves)/n
assert orig==weighted
naive=sum(caps[p]**2 for d,k,p in leaves)/len(leaves)
assert naive!=orig
controls=[leaves[:-1],leaves+[leaves[-1]],[(1,0,1)]+leaves[1:],[(3,0,0)]+leaves[1:],leaves[1:]+[leaves[1]]]
assert all(not validate(c,n,1) for c in controls)
try: replay(n,{(0,0),(1,0)},1)
except ValueError: pass
else: raise AssertionError('failed child accepted')
for k in range(20):
    roots=rng.sample(range(n),k*13)
    ff={(0,i) for i in roots}|{(1,2*i) for i in roots[::2]}
    ll,ss=replay(n,ff,2)
    assert sum(caps[p]**2/F(1<<d) for d,j,p in ll)/n==orig
print(json.dumps({'scope':'synthetic exact independent occupancy and rational weighted assembly, not physical tail','parent_count':n,'simulated_failed_parents':44,'accepted':len(leaves),'evaluations':len(seen),'weighted_identity':True,'unweighted_negative_control':True,'invalid_coverage_controls_rejected':len(controls),'failed_child_rejected':True,'mixed_depth_cases':20},indent=2))
