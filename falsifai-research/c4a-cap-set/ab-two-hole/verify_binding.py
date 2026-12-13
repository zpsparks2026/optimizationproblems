"""Independent evaluation of the generated interval DAG against direct exact formulas.
Same-model local semantic check, not independent reviewer verification.
"""
import json
from fractions import Fraction as F
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    import height_slack as direct
j=json.loads(Path('interval_height.json').read_text());S=j['scale'];values=[]
for i,node in enumerate(j['nodes']):
    op=node['op'];args=node['args']
    assert all(0<=k<i for k in args)
    if op=='lit':v=F(node['numerator'],node['denominator'])
    else:
        a,b=[values[k] for k in args]
        if op=='add':v=a+b
        elif op=='mul':v=a*b
        elif op=='div':v=a/b
        else:raise ValueError(op)
    assert F(node['lo'],S)<=v<=F(node['hi'],S)
    values.append(v)
expected={}
for seed,ps,target,r in direct.ROUNDS:
    beta,_,_,terms=direct.params(seed,[F(x)*direct.T for x in ps])
    for arity,t,h in terms:
        expected[target,arity]=[beta*direct.ETA*t,beta*direct.ETA,beta*F(direct.B[arity],10**12),h]
seen=set();controls=0
for root in j['roots']:
    key=(root['target'],root['arity']);assert key not in seen;seen.add(key)
    a,b,c,h=[values[k] for k in root['ids']]
    assert [a,b,c,h]==expected[key]
    assert [a,c,b,h]!=expected[key];controls+=1
assert seen==set(expected)
print('PASS',len(values),'exact expression bindings;',len(seen),'direct-formula roots;',controls,'swapped-root controls')
