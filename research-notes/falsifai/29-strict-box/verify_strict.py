from strict_oracle import *
from random import Random
from fractions import Fraction
import json

def allbox(l,u,ol=0,ou=0):return {e:(l,u,ol,ou) for e in EDGES}
# Closed equicorrelation simplex tangent, open tightening excludes exactly.
controls=[]
b=allbox(-3,-1);controls.append(('simplex_closed',b,3,True));b=b.copy();b[0,1]=(-3,-1,0,1);controls.append(('simplex_strict',b,3,False))
b=allbox(-3,3,1,1);controls.append(('interior_identity',b,3,True))
b=allbox(-3,3,1,1);b[0,1]=(3,3,0,0);controls.append(('rank_deficient_feasible',b,3,True));b=b.copy();b[0,1]=(3,3,0,1);controls.append(('empty_open_singleton',b,3,False))
# Rank-two cycle-only boundary: three same-vector edges force fourth one;
# strict closing edge impossible while closed completion exists.
b=allbox(-3,3);b[0,1]=b[1,2]=b[2,3]=(3,3,0,0);b[0,3]=(-3,3,0,0);controls.append(('cycle_closed',b,3,True));b=b.copy();b[0,3]=(-3,3,0,1);controls.append(('cycle_strict',b,3,False))
# Nontrivial strict open edges with rank deficiency and all remaining edges fixed.
b=allbox(-3,3);b[0,1]=(3,3,0,0);b[2,3]=(-3,-3,0,0);b[0,2]=(-1,1,1,1);b[1,3]=(-1,1,1,1);controls.append(('two_forced_pairs',b,3,True))
R=Random(291221);stats={'controls':{},'random_boxes':0,'physical_open_boxes':0,'mutation_checks':0,'sign_calls':0,'largest_witness_denominator':0}
def test(name,b,D,expect=None):
    v,den,ns=strict_feasible(b,D); assert rational_replay(b,D,den)==v,(name,b,v,den)
    assert rational_replay(b,D,2*den)==v
    if expect is not None:assert v==expect,(name,b,v,expect)
    stats['sign_calls']+=ns;stats['largest_witness_denominator']=max(stats['largest_witness_denominator'],den)
    return v
for name,b,D,v in controls:stats['controls'][name]=test(name,b,D,v)
for n in range(160):
    D=6;b={}
    for e in EDGES:
        l,u=sorted(R.sample(range(-D,D+1),2));b[e]=(l,u,R.randrange(2),R.randrange(2))
    v=test(n,b,D);stats['random_boxes']+=1
    if v:
        # Widening a strict endpoint cannot destroy feasibility.
        c={e:(l,u,0,0) for e,(l,u,ol,ou) in b.items()};assert test('widen',c,D,True);stats['mutation_checks']+=1
# Guaranteed physical Gram from rational unit directions in R4: signed coordinate vectors.
for n in range(60):
    D=4;vec=[(R.randrange(4),R.choice((-1,1))) for _ in range(4)];b={}
    for i,j in EDGES:
        x=D*vec[i][1]*vec[j][1] if vec[i][0]==vec[j][0] else 0
        l=R.randint(-D,x);u=R.randint(x,D);b[i,j]=(l,u,R.randrange(2) if l<x else 0,R.randrange(2) if x<u else 0)
    test(n,b,D,True);stats['physical_open_boxes']+=1
print(json.dumps(stats,indent=2))
