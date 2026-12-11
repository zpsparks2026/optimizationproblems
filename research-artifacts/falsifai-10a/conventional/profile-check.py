# Direct formal differentiation, independent of the compiled Bell table generator.
# Exact rational parameters transcribed from Peng (2026), Appendix C, CC BY 4.0.
from pathlib import Path
from collections import Counter
from itertools import product
from fractions import Fraction as Q
import ast,re
z=(0,)*4
def deriv(word):
    d={(0,(z,)*4):1}
    for i in word:
        out=Counter()
        for (k,es),m in d.items():
            a=[list(e) for e in es];a[i][0]+=1
            out[k+1,tuple(map(tuple,a))]+=m
            for j in range(3):
                if es[i][j]:
                    a=[list(e) for e in es];a[i][j]-=1;a[i][j+1]+=1
                    out[k,tuple(map(tuple,a))]+=m*es[i][j]
        d=out
    return d
keys,bell,ex=[ast.literal_eval(s.split('=',1)[1].rstrip(';').replace('{','[').replace('}',']')) for s in Path('profiles.inc').read_text().splitlines()]
keys=list(map(tuple,keys));found=set();n=0
for q in range(5):
    assert {(k,m,e[0]) for (k,e),m in deriv([0]*q).items()}=={(k,m,tuple(e)) for k,m,e in bell[q]}
    want=Counter()
    for w in product(range(4),repeat=q):
        d=deriv(w)
        for (k,e),m in d.items():
            for (l,f),v in d.items():
                ef=tuple(sorted(tuple(x+y for x,y in zip(a,b)) for a,b in zip(e,f)))
                want[min(k,l),max(k,l),ef]+=m*v;found.update(ef)
    got=Counter()
    for k,l,m,ids in ex[q]:got[k,l,tuple(sorted(keys[i] for i in ids))]+=m
    assert want==got
    for k in got:
        bad=got.copy();bad[k]+=1;assert bad!=want;n+=1
assert len(keys)==len(found)==25 and set(keys)==found and n==48
expected=list(map(Q,['-91762684324025364521/50000000000000000000','2630271982013917217/6250000000000000000','-7544371695907842207/50000000000000000000','1412826035912896311/25000000000000000000','-1900116405707627717/100000000000000000000','106820616638860551/25000000000000000000','-683664790512221/5000000000000000','210251029030421/2500000000000000','-2136926142618817/50000000000000000','3815733882548219/250000000000000000','17234670337576735171/20000000000000000000']))
actual=[Q(int(a),int(b)) for a,b in re.findall(r'rat\(Z\("(-?\d+)"\),Z\("(\d+)"\)\)',Path('integer_p4.cpp').read_text())]
assert actual==expected
print('PASS: 48 squared expansions, 48 mutation controls, 25 keys and 11 exact physical parameters')
