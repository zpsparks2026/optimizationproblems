from itertools import product, combinations
from fractions import Fraction as F
from math import isqrt
import json
out=[]
for k, threshold in [(3,F(7,16)),(4,F(1,2))]:
    for d in (4,8,12,16,20,24,32):
        ps=[]
        for p in product(*[range(d//2+1 if i<k else d+1) for i in range(4)]):
            q=d*d-sum(v*v for v in p)
            if q>=0 and isqrt(q)**2==q:
                ps.append(p+(isqrt(q),))
        low=[p for p in ps if sum(v*v for v in p[k:])*threshold.denominator<d*d*threshold.numerator]
        dots=[sum(x*y for x,y in zip(a,b)) for a,b in combinations(low,2)]
        assert all(2*v>d*d for v in dots)
        out.append([k,d,len(ps),len(low),len(dots),str(F(min(dots),d*d)) if dots else None])
# Equality witnesses: horizontal coordinates rational, normal components have
# indicated squares and disjoint support (or one vanishes). Both share sign cell.
for k,a,b,za2,zb2,threshold in [
 (3,[F(1,2),F(1,2),F(1,4)],[F(1,2),F(1,4),F(1,2)],F(7,16),F(7,16),F(7,16)),
 (4,[F(1,2),F(1,2),0,0],[F(1,2)]*4,F(1,2),F(0),F(1,2))]:
    assert sum(v*v for v in a)+za2==sum(v*v for v in b)+zb2==1
    assert sum(x*y for x,y in zip(a,b))==F(1,2)
    assert max(za2,zb2)==threshold
print(json.dumps({'columns':['k','denominator','all','low','pairs','min_dot'],'rows':out,'equality_controls':2,'pair_tests':sum(row[4] for row in out)},indent=2))
