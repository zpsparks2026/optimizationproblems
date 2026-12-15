#!/usr/bin/env python3
"""Reconstruct the seven finite scalar calls as exact Laurent monomials.
No price, spectral, trace, node-law or geometric certificate is recomputed.
Input is the already published direct_results.json (lawful derived results).
"""
import hashlib
import json
import sys
from pathlib import Path

assert __debug__
SOURCE = 'fa91d2b5a30e310804f71b5ea316d31e0317b0834daf3a14de390ef66cb22807'
VARS = ('z', 'eta', 'B', 'x', 'b', 'c', 'three')
C = 131
H = 3

def mul(*ms):
    return tuple(sum(xs) for xs in zip(*ms))

def power(m, n):
    return tuple(x*n for x in m)

def quotient(a, b):
    return mul(a, power(b, -1))

z, eta, B, x, b, c, three = [tuple(int(i==j) for i in range(7)) for j in range(7)]
ONE = (0,)*7

def run(m, width, arity, *, drop=False, wrong_factor=False, swap=False):
    # Unfold the actual construction from outermost to innermost.
    # Each step independently derives both the new weight and multiplier.
    schedule = [(arity, b)] + [(C,c)]*(2*H)
    if drop:
        schedule = schedule[:-2]
    if swap:
        schedule[0], schedule[1] = schedule[1], schedule[0]
    weight = x
    product = ONE
    calls = []
    first_child = None
    for a, sym in schedule:
        assert a >= C and width % a == 0
        child = width // a
        assert child > 0 and child % m == 0
        new_weight = quotient(B, mul(eta, sym, weight))
        coeff = quotient(mul(z, eta, sym, new_weight if wrong_factor else weight), three)
        product = mul(product, power(coeff, child))
        calls.append({'arity': a, 'parent': str(width), 'child': str(child),
                      'input_weight': list(weight), 'output_weight': list(new_weight),
                      'coefficient': list(coeff)})
        if first_child is None:
            first_child = new_weight
        weight = new_weight
        width = child
    assert width == m and weight == first_child
    # Independent closed form, not used to generate the call ledger.
    Q = C*C
    S = sum(Q**i for i in range(H))
    A = quotient(mul(z,eta,b,x),three)
    W = quotient(mul(z,c,B),mul(three,b,x))
    expected = mul(power(A,m*(Q**H+S)),power(W,m*C*S))
    assert product == expected
    assert m*Q**H == m + (Q-1)*m*S
    return {'calls': calls,'monomial_exponents': list(product),
            'A_exponent':str(m*(Q**H+S)), 'W_exponent':str(m*C*S)}

def main(path):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==SOURCE
    data=json.loads(raw)
    assert data['cycles']==H
    records=[]
    controls=0
    for row in data['rows']:
        m=int(row['seed_dimension'])
        assert m>0
        for test in row['rate_tests']:
            arity=int(test['b']); width=int(test['weighted_length'])
            assert width==arity*m*C**(2*H)
            rec=run(m,width,arity)
            for mutation in ('drop','wrong_factor','swap'):
                try:
                    run(m,width,arity,**{mutation:True})
                except AssertionError:
                    controls+=1
                else:
                    raise AssertionError('undetected '+mutation)
            records.append({'seed':row['seed'],'seed_dimension':str(m),'arity':arity,
                            'weighted_width':str(width),**rec})
    assert len(records)==12 and controls==36
    return {'scope':'Exact symbolic recurrence indexing and monomial reconstruction only; no source law, geometry, rate, trace, capacity or kernel claim.',
            'source_sha256':SOURCE,'variables':VARS,'cycles':H,'templates':len(records),
            'finite_calls':sum(len(r['calls']) for r in records),'controls_rejected':controls,
            'records':records}

if __name__=='__main__':
    print(json.dumps(main(sys.argv[1]),sort_keys=True,indent=2))
