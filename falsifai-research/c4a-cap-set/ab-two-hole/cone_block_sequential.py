"""Second exact evaluator: sequential row-vector enclosure, no rounded matrix squaring."""
import json,hashlib
from fractions import Fraction as F
from pathlib import Path
j=json.loads(Path('cone_block.json').read_text())
for p,h in j['sources'].items(): assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
a=json.loads(Path('alternating_exact.json').read_text()); b=json.loads(Path('alternate_node.json').read_text())
def step(v,m,t,up):
    out=[v[0]*m[0]+v[1]*m[2],v[0]*m[1]+v[1]*m[3]]
    return [(x+t-1)//t if up else x//t for x in out]
inputs=[]
for r in a['rounds']:
    inputs.append((a['scale'],[r[k] for k in ('main_lower','tail1_upper','tail2_upper')]))
for r in b['rounds']:
    for m in r['methods']:inputs.append((m['scale'],m['matrices']))
assert len(inputs)==len(j['rounds'])
out=[]
for r,(q,mats) in zip(j['rounds'],inputs):
    n=r['macros']; t=r['threshold_grid']; tau=F(r['target']); h=(tau/F('2.2292'))**994
    assert F(t-1,q)<h<=F(t,q)
    v=[[q,0] for _ in range(3)]
    first=None
    for k in range(1,n+1):
        v=[step(x,m,t,i>0) for i,(x,m) in enumerate(zip(v,mats))]
        score=v[0][0]-v[1][0]-v[2][0]
        if score>q and first is None:first=k
    assert score>q
    out.append(dict(source=r['source'],seed=r['seed'],target=r['target'],method=r['method'],macros=n,first_sufficient=first,margin_ppm=(score-q)*10**6//q,lower00=v[0][0],upper00=[v[1][0],v[2][0]],scale=q))
    print(r['source'],r['target'],r['method'],first,n,(score-q)*10**6//q)
Path('cone_block_sequential.json').write_text(json.dumps(out,indent=2)+'\n')
