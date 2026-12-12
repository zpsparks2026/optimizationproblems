"""Exact conditional high-degree gate; no production coefficient input claimed."""
from fractions import Fraction as F
from pathlib import Path
import json, hashlib, sys
Q=2**62; R=2**80; N=1401; M=2100; J=(N+1)*(N+3)//4
L=F('0.88263549958282'); T=F('0.000000326208791604'); K=F('1.77966890')
PI=F('3.141592653589793238462643383280')
def at(n,k):
    x=sum((F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k)),F(0))
    y=x+F((-1)**k,(2*k+1)*n**(2*k+1));return min(x,y),max(x,y)
a,b=at(5,30);c,d=at(239,12);assert 16*b-4*c<PI
r=json.loads(Path('lowhead41_result.json').read_text()); ci=r['coefficient_intervals']
assert r['N']==41 and r['matrix_cells']==462 and r['direct_profiles']==41430
assert set(ci)=={str(i) for i in range(1,42,2)}
for l,h in ci.values():assert l<=h
assert len(r['shard_sha256'])==42
for j,digest in enumerate(r['shard_sha256']):assert hashlib.sha256(Path(f'j41_{j:02d}.json').read_bytes()).hexdigest()==digest
S=sum(max(abs(F.from_float(l)),abs(F.from_float(h))) for n,(l,h) in ci.items() if n!='1')
assert L<=F.from_float(ci['1'][0])-S
EFFT=F(6918612*17000,Q)
EAGG=F((M+1)**2*(N+1)*101,200*Q)+F((M+1)**2*J,2*R)+F(J+701,2*Q)
EPRIM=F(1,10**10); ECOMP=F((243*N+2*J+3)//4,Q)
E=EFFT+EAGG+EPRIM+ECOMP
V=Q*(2*(L-T)/PI-1/K-E); cap=(V.numerator-1)//V.denominator
assert cap==3246299631056
assert PI/2*(F(cap,Q)+E)+T+PI/(2*K)<L
assert PI/2*(F(cap+1,Q)+E)+T+PI/(2*K)>=L
out={'status':'conditional only, actual full production head absent','target':str(K),'lowhead_lower':str(L),'exact_sum_abs_upper_from_intervals':str(S),'tail_upper':str(T),'fft_error':str(EFFT),'aggregation_error':str(EAGG),'primitive_error_conditional':str(EPRIM),'composition_error':str(ECOMP),'total_scaled_error_upper_decimal':float(PI*E/2),'high_coeff_raw_Q62_abs_sum_max':cap,'strict_boundary_checks':2,'source_result_sha256':hashlib.sha256(Path('lowhead41_result.json').read_bytes()).hexdigest()}
print(json.dumps(out,indent=2))
