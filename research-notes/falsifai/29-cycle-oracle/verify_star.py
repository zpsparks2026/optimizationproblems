"""Run: python verify_star.py /path/to/pinned/verify_signed.py /path/to/TABLES.json
Use signed-box-audit commit e59b53d20fe4fb6953e6f92a89f0e66c4b70edc3.
Generate TABLES.json using algebraic-anchor-strata commit 0ab72a92846d65c947a5616ae91ea6dbeb283296.
The pinned signed verifier checks the table SHA-256 before reconstructing local groups.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
import sys,runpy,json
prior,table=sys.argv[1:];sys.argv=[prior,table]
s=runpy.run_path(prior);H=s['H'];Q=s['Q'];options=s['options']
assert tuple(H)==(1125,1200,1300,1400,1440,1460) and Q==10000
lengths={};checks=0
for h,k in cwr(H,2):
    a,b=F(h,2000),F(k,2000);r=(1-a*a)*(1-b*b)
    assert a*b>=F(9,16)**2 and r>=(1-F(73,100)**2)**2
    assert F(9,16)**2+1-F(73,100)**2>F(1,2)
    groups=options(h,k);lengths[h,k]=len(groups)
    for l,u in groups.values():
        assert -Q<=l<=u<=Q//2
        gap=a*b-F(u,Q)
        assert gap<=0 or gap*gap<=r
        checks+=1
triples=list(cwr(H,3))
total=sum(lengths[h,k]*lengths[h,m]*lengths[k,m] for h,k,m in triples)
assert (len(lengths),checks,len(triples),total)==(21,1500,56,30841273)
print(json.dumps(dict(anchor_pairs=len(lengths),local_groups=checks,anchor_triples=len(triples),cartesian_product_tuples=total,cycle_only_exclusions_by_gluing_theorem=0),indent=2))
