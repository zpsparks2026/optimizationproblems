from fractions import Fraction as F
from itertools import product, combinations
import json

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def reject(f):
    try:f()
    except AssertionError:return True
    raise AssertionError('invalid control accepted')
def check(H,B):
    assert all(h>0 for h in H)
    assert all(H[i]>=F(1,2)+sum(abs(B[i][j])*H[j] for j in range(5)) for i in range(5))

t=F(1,25);c=(1-t*t)/(1+t*t);s=2*t/(1+t*t)
assert (c,s)==(F(312,313),F(25,313)) and c*c+s*s==1
B=[[s/c if j==(i+1)%5 else F(0) for j in range(5)] for i in range(5)]
h=F(1,2)/(1-s/c); H=[h]*5;check(H,B)
old=F(3,2)-5*((F(1,2)+s)/c)**2
new=F(3,2)-5*(h/c)**2
assert old<0<new
# All sign-specific adverse-row bounds, using explicit convergent propagation
# from a proven uniform supersolution; finite exact monotone steps.
gaps=[]
for sig in product((-1,1),repeat=5):
    M=[[max(F(0),-B[i][j]*sig[j]) for j in range(5)] for i in range(5)]
    hs=H[:]
    for _ in range(6):hs=[F(1,2)+sum(M[i][j]*hs[j] for j in range(5)) for i in range(5)]
    assert all(hs[i]>=F(1,2)+sum(M[i][j]*hs[j] for j in range(5)) for i in range(5))
    gap=F(3,2)-sum((v/c)**2 for v in hs);assert gap>0;gaps.append(gap)
A=[]
for i in range(5):
    for sign in (-1,1):A.append([sign*c if j==i else s if j==(i+1)%5 else F(0) for j in range(5)])
assert len(set(map(tuple,A)))==10 and all(dot(a,a)==1 for a in A)
dots=[dot(a,b) for a,b in combinations(A,2)]
assert max(dots)<=F(1,2) and min(dots)>-1
controls=[reject(lambda:check([h-F(1,1000)]*5,B)),reject(lambda:check([F(0)]*5,B))]
print(json.dumps({'anchor_pair_checks':len(dots),'exact_antipodal_pairs':sum(a==-1 for a in dots),'pair_inner_product':str(s*s-c*c),'uniform_propagated_cap':str(h),'new_gap':str(new),'old_best_possible_gap':str(old),'signed_cells':len(gaps),'min_signed_gap':str(min(gaps)),'negative_controls_rejected':sum(controls)},sort_keys=True,indent=2))
