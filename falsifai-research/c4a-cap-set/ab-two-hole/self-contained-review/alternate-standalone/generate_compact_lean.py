#!/usr/bin/env python3
"""Stage scoped Lean 4.36.0 arithmetic checks; does not compile or admit them."""
from pathlib import Path
from hashlib import sha256
import json
if not __debug__: raise SystemExit('assertions required')
raw=Path('results.json').read_bytes(); compact=Path('compact_results.json').read_bytes()
assert sha256(raw).hexdigest()=='34e2a25427945f1a2653c9eef19b414dec4e3eaf96826562f78a6211b789d16a'
assert sha256(compact).hexdigest()=='65a111962fea6e134860f45119d675f0e859eba2d603bce4d5d6eba93a9e6c21'
R=json.loads(raw); C=json.loads(compact); G=C['grid']; names=[]
print('/- Scoped arithmetic only. Exact literal enclosure and vector checks.\n   Not a proof of walk DP semantics or physical capacity. Generated from pinned JSON. -/')
print('import Std\nnamespace CapSetAlternateCompact\n')
def emit(name,ps):
    names.append(name)
    print('theorem '+name+' :\n  '+' ∧\n  '.join('('+p+')' for p in ps)+' := by decide\n')
for i,(row,small) in enumerate(zip(R['rounds'],C['rounds']),1):
    assert row['seed']==small['seed'] and row['target']==small['target'];Q=int(row['scale'])
    for j,(rawmat,m) in enumerate(zip(row['matrices'],small['matrices'])):
        kind=['main','tail1','tail2'][j];prefix=f'round{i}_{kind}';L=m['kind']=='lower'
        a,b,c,d=m['matrix'];p,q=m['vector'];k,l=m['rate'];ps=[]
        for t,(x,y) in enumerate(zip(map(int,rawmat),m['matrix'])):
            # Explicit decimal literals, no exponentiation of huge powers in Lean.
            lhs=f'({y} : Nat) * {Q}'; rhs=f'({x} : Nat) * {G}'
            if L:ineq=[f'{lhs} ≤ {rhs}',f'{rhs} < ({y+1} : Nat) * {Q}']
            else:ineq=[f'({y-1} : Nat) * {Q} < {rhs}',f'{rhs} ≤ {lhs}']
            emit(f'{prefix}_enclosure{t}',ineq)
        u0=f'({l} : Nat) * ({a} * {q} + {b} * {p})'; u1=f'({l} : Nat) * ({c} * {q} + {d} * {p})'
        v0=f'({G} : Nat) * {k} * {q}';v1=f'({G} : Nat) * {k} * {p}'
        if L:ps=[f'{v0} < {u0}',f'{v1} < {u1}',f'({G} : Nat) ≤ 2 * {a}',f'({G} : Nat) * {p} ≤ 2 * {c} * {q}']
        else:ps=[f'{u0} < {v0}',f'{u1} < {v1}',f'({a} : Nat) ≤ {G}',f'({c} : Nat) * {q} ≤ {G} * {p}']
        emit(f'{prefix}_vector',ps)
for name in names:print('#print axioms '+name)
print('\nend CapSetAlternateCompact')
