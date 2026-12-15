"""Generate exact source-linked Laurent coefficients by direct convolution, not prior recurrence.
Do not redistribute the resulting coefficient file or upstream JSON. Run with pinned physical JSON.
"""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha1,sha256
from math import lcm,factorial,ceil
import json,sys
raw=Path(sys.argv[1] if len(sys.argv)>1 else 'physical_local.json').read_bytes()
assert sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='047483ec8440c8ce7e9f420874a43bdddf065df3'
p=json.loads(raw);assert p['dimension']==4 and all(int(k)%2 for k in p['P']) and sum(abs(Q(v)) for v in p['P'].values())==1
outer=[Q(z['amplitude'])/2 for z in p['outer_profile']];assert [Q(z['frequency']) for z in p['outer_profile']]==list(range(2,22,2))
dn=lcm(*(a.denominator for a in outer));a=[0]*21
for i,x in enumerate(outer,1):a[10+i]=int(x*dn);a[10-i]=-int(x*dn)
S=range(-28,140);M=60;N=1603;R=56;coef={s:[] for s in S};cur=[1]
for m in range(1,M+1):
 nxt=[0]*(len(cur)+20)
 for i,x in enumerate(cur):
  for j,y in enumerate(a):
   if x and y:nxt[i+j]+=x*y
 cur=nxt;den=dn**m*factorial(m)
 for s in S:
  k=10*m+s;coef[s].append(Q(cur[k],den) if 0<=k<len(cur) else Q(0))
B=2*sum(abs(x) for x in outer);bc=ceil(R*B);assert R*R>M+N-1 and R*R>N
# All omitted terms, summed over m and all far shifts, are below 2^-270.
assert ((3**(R*R)*R**(2*(N-1))*3**(2*bc))<<540)<8**(R*R)*factorial(N)
# Source shift range covers every |u-2s|<56 for 0<=u<=1408*pi/20.
assert Q(1408*22,7*20)<Q('221.3') and 2*29>R and 2*140-Q('221.3')>R
with open('exact_laurent_local.txt','w') as f:
 f.write(f'{len(S)} {M}\n')
 for s in S:
  f.write(f'{s}\n')
  for v in coef[s]:f.write(f'{v.numerator} {v.denominator}\n')
print(json.dumps(dict(physical_blob='047483ec8440c8ce7e9f420874a43bdddf065df3',source_P_l1='1',laurent_coefficients=len(S)*M,far_bound='2^-270 per Gaussian base or aggregate shifted terms',near_shift_range=[min(S),max(S)],derived_local_sha256=sha256(Path('exact_laurent_local.txt').read_bytes()).hexdigest())))
