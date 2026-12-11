#!/usr/bin/env python3
"""Exact universal machine-range and expression-index obligations for the pinned producer."""
import ast, hashlib, json, math, re, pathlib
P=pathlib.Path

def pin(name,expected):
    raw=P(name).read_bytes()
    actual=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
    if actual!=expected: raise ValueError('wrong source blob '+name)
    return raw.decode()

src=pin('integer_p4.cpp','3915ddcb8e9b116e43f86b2458b52ff791e0620a')
profiles=pin('profiles.inc','07c2e2f9e516786f821223895fb7db1c1e0f2e86')

def arr(name,text):
    x=re.search(r'\b'+name+r'(?:\[\d+\])*\s*=\s*(\{[^;]+\});',text)
    if not x: raise ValueError('array missing '+name)
    return ast.literal_eval(x[1].replace('{','[').replace('}',']'))

p,q,n,f,m=map(int,re.search(r'const int P=(\d+),Q=(\d+),N=(\d+),F=(\d+),M=(\d+);',src).groups())
assert (p,q,n,f,m)==(80,56,16384,2037,3585)
S,U=2**p,2**q
# Cosine degree 48, sine degree 49, exp degree 24. One unit is enough.
assert 4**49*S < math.factorial(49)
assert 4**50*S < math.factorial(50)
assert 2*S < 2**25*math.factorial(25)
# Complex seed guard gives |component| <= U+2; previous loop guard |c|,|s|<=2U.
# Each of two product terms fits and their signed sum cannot overflow __int128.
phase_operand_limit=4*U*(U+2)
assert phase_operand_limit < 2**127
# A 64-bit signed weight times a phase component bounded by 2U is safe before
# the checked accumulation; this is independent of the particular weight values.
dot_operand_limit=2**63*2*U
assert dot_operand_limit < 2**127
# Division by U cannot reach the signed 128-bit endpoints before the correction.
assert 2**127//U+1 < 2**127
assert 6*f*2**40 < U-4*f
keys,bell,terms=arr('keys',profiles),arr('bell',profiles),arr('expterms',profiles)
caps,cap0=arr('caps',src),arr('cap0',src)
assert len(keys)==25 and len(bell)==5 and len(terms)==5
assert all(len(v)==4 and all(isinstance(e,int) and e>=0 for e in v) for v in keys)
assert len(caps)==len(cap0)==5 and all(len(v)==10 and all(c>0 for c in v) for v in caps) and all(len(v)==4 and all(c>0 for c in v) for v in cap0)
for k,b in enumerate(bell):
    for j,mul,e in b:
        assert 0<=j<=k and mul>0 and len(e)==4 and all(v>=0 for v in e)
        assert sum(e)==j and sum((i+1)*v for i,v in enumerate(e))==k
# Check every actually reachable outer profile index, not just the distinct tables.
rows=0;outer_uses=0;local_uses=0;moment_uses=0;max_j=0;max_e=0
for r in range(5):
    for p0 in range(5):
        for q0 in range(5-p0):
            if not (p0+q0): continue
            rows+=1
            for k,l,c,e in terms[q0]:
                assert 0<=k<=q0 and 0<=l<=q0 and c>0 and len(e)==4
                for i in e:
                    assert 0<=i<len(keys);local_uses+=1
                    max_e=max(max_e,*keys[i])
                for jk,_,ek in bell[k]:
                    for jl,_,el in bell[l]:
                        J,K=p0+jk,p0+jl
                        assert 1<=J<=4 and 1<=K<=4
                        assert J-1+K-1<=6
                        max_j=max(max_j,J,K);outer_uses+=2;moment_uses+=1
assert rows==70
assert n==2**14 and f<n//2 and m==14*256+1
out={'scope':'exact source-specific finite index checks and universal machine-range inequalities; not production energy or kernel proof','rows':rows,'outer_profile_uses':outer_uses,'local_profile_uses':local_uses,'moment_product_uses':moment_uses,'max_primary_derivative':max_j,'max_nonnegative_local_power':max_e,'phase_sum_limit':str(phase_operand_limit),'phase_sum_limit_bits':phase_operand_limit.bit_length(),'dot_product_limit':str(dot_operand_limit),'dot_product_limit_bits':dot_operand_limit.bit_length(),'machine_range_strict':True,'taylor_one_unit_checks':3,'phase_error_strict':True,'production_pair_replay':False,'production_energy_replay':False}
print(json.dumps(out,indent=2))
