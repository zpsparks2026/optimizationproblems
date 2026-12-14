#!/usr/bin/env python3
"""Exact homogeneous-count extraction, from pinned returning-block output.
No new matrix or physical source-law verification. Python stdlib only.
"""
import hashlib, json, pathlib
P = pathlib.Path(__file__).resolve().parent
SOURCE = '9bad43f5609a465f6b6491a4235f280b2dda50d3860aa073fc6b3e2426f60710'
raw = (P/'cone_block.json').read_bytes()
assert hashlib.sha256(raw).hexdigest() == SOURCE
source = json.loads(raw)

def bins(n, k):
    m = 138*n*k
    return (m+1)*(m+2)//2

def pass_bound(n, k, m, s, u, v):
    # (m/s)^k > bins(n,k)*(u/v)^k
    return pow(m*v,k) > bins(n,k)*pow(s*u,k)

results = []
checks = controls = 0
for r in source['rounds']:
    n, m, s = r['macros'], r['mass_lower'], r['scale']
    assert r['dimension'] == 994*n
    assert m == r['return_lower']-sum(r['tail_upper']) and m>s
    # Retain a 1% strict excess per original block after loss of type classes.
    u,v=101,100
    k=1
    while not pass_bound(n,k,m,s,u,v):
        k*=2
        assert k<=8192
    assert k>1 and not pass_bound(n,k//2,m,s,u,v)
    checks+=1
    # Reject too-small repetition and a mutated input that erased strict margin.
    assert not pass_bound(n,1,m,s,u,v)
    assert not pass_bound(n,k,s,s,u,v)
    controls+=2
    # Independently evaluate repeated squaring of the two integer factors,
    # compare the final exact integers (no logs/float). k is a power of two.
    left,right=m*v,s*u
    h=k
    while h>1:
        assert h%2==0
        left,right=left*left,right*right
        h//=2
    assert left>bins(n,k)*right
    checks+=1
    results.append(dict(route=r['source'],seed=r['seed'],target=r['target'],method=r['method'],original_macros=n,lower_mass_numerator=str(m),scale=str(s),repetitions=k,homogeneous_macros=n*k,dimension=994*n*k,max_count_classes=bins(n,k),remaining_excess_factor='101/100 per original block',cross_multiply_left_bits=left.bit_length(),cross_multiply_right_bits=(bins(n,k)*right).bit_length()))
out=dict(scope='Exact type-class extraction conditional on prior returning-block enclosures and actual physical filling/word recovery. Not a finite cap witness or native verification.',source_sha256=SOURCE,checks=checks,negative_controls=controls,results=results)
(P/'homogeneous_block.json').write_text(json.dumps(out,indent=2)+'\n')
for r in results:
    print(r['route'],r['seed'],r['target'],r['method'],'k=',r['repetitions'],'dimension=',r['dimension'],'classes<=',r['max_count_classes'])
print('PASS',checks,'exact evaluations;',controls,'negative controls')
