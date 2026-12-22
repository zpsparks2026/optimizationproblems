from itertools import permutations,combinations
from math import gcd
from functools import reduce
from collections import Counter
from pathlib import Path
Q=10000; H=(1125,1200,1300,1400,1440,1460); E=list(combinations(range(4),2))
def det(a):
    n=len(a);v=0
    for p in permutations(range(n)):
        prod=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for i,j in enumerate(p):prod*=a[i][j]
        v+=prod
    return v

def minor(a,I,J):return [[a[i][j] for j in J] for i in I]
rows=[]; seen=set()
for line in Path('FORCED.txt').read_text().splitlines():
    k,*z=map(int,line.split());m=z[:6];box=list(zip(z[6:18:2],z[7:18:2]));forced=z[18];assert k==2 and forced==2730 and sum(bool(x) for x in m)==4
    for j in range(6):
        if m[j]:assert box[j][1]==-5*H[m[j]-1]
    a=[[Q if i==j else 0 for j in range(4)]for i in range(4)]
    for (i,j),(l,u) in zip(E,box):assert l<u;a[i][j]=a[j][i]=u
    assert all(det(minor(a,I,I))>=0 for r in range(1,5)for I in combinations(range(4),r)) and det(a)==0
    c=[(-1)**j*det(minor(a,[i for i in range(4)if i!=0],[i for i in range(4)if i!=j])) for j in range(4)]
    assert min(c)>0 and all(sum(a[i][j]*c[j] for j in range(4))==0 for i in range(4))
    g=reduce(gcd,c);c=[x//g for x in c];rows.append((m,box,c));seen.add(tuple(box))
assert len(rows)==len(seen)==22
assert sum(int(l.split()[-1])==0 for l in Path('EXCEPTIONS.txt').read_text().splitlines())==22
for m,box,c in rows:print(*m,':',*c)
print('22 exact positive null-vector witnesses; all six upper endpoints forced; four marked edges strictly below their upper endpoints in the original mask, so all 22 original tuples are infeasible.')
