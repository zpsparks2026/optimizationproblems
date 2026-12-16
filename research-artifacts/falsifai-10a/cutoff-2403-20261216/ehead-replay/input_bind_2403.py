'''Reconstruct two NIGHTFALL engine-input hashes from exact pinned Du profile.
No third-party input data is bundled or emitted. No physical head replay.
Usage: python input_bind_2403.py original_physical.json
'''
from hashlib import sha1,sha256
from fractions import Fraction as Q
from math import lcm,factorial
from pathlib import Path
import json,sys
SRC='047483ec8440c8ce7e9f420874a43bdddf065df3'
RAT='08eb4e1ee5c43ee80f2a35ed0a9e537fd248531a0f4edd52ce721524739ce8f8'
LAU='11805c7722feb6decaac3f10c530eda27ba0e3d76aefb54f025a2aff9f871907'
def require(x,msg):
 if not x:raise ValueError(msg)
def main(path):
 raw=Path(path).read_bytes();require(sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==SRC,'source blob')
 x=json.loads(raw);P=sorted((int(k),Q(v)) for k,v in x['P'].items() if Q(v));S=list(map(Q,x['sine_coefficients']));step=Q(x['frequency_step']);linear=Q(x['linear']);N,F,M=2403,1792,60
 require(x['Q']=={'1':'-1'} and x['dimension']==4 and Q(x['collective_amplitude'])==0,'profile')
 # Exact formatting specified by the pinned archived engine input schema.
 def pair(q):return f'{q.numerator} {q.denominator}'
 lines=[f'{N} {F} 40 640 20480 {len(S)} {len(P)} -1',pair(linear)]
 lines.extend(pair(c)+' '+pair(step*i) for i,c in enumerate(S,1));lines.extend(str(k)+' '+pair(c) for k,c in P)
 rat=('\n'.join(lines)+'\n').encode();rh=sha256(rat).hexdigest();require(rh==RAT,'rat params digest')
 # Independently reconstruct A(z)^m via aP'=m a'P, not polynomial convolution.
 coeff={}
 for row in x['outer_profile']:
  k=Q(row['frequency'])/2;require(k.denominator==1 and k>0,'frequency');k=int(k);c=Q(row['amplitude'])/2;coeff[k]=coeff.get(k,Q(0))+c;coeff[-k]=coeff.get(-k,Q(0))-c
 shift=max(map(abs,coeff));den=lcm(*(v.denominator for v in coeff.values()));a=[int(den*coeff.get(k-shift,Q(0))) for k in range(2*shift+1)];require(a[0]!=0,'constant')
 rows={};positions=0;nonzero=0
 for m in range(1,M+1):
  q=[a[0]**m]
  for k in range(1,(len(a)-1)*m+1):
   num=sum(((m+1)*i-k)*a[i]*q[k-i] for i in range(1,min(k,len(a)-1)+1));val,r=divmod(num,k*a[0]);require(r==0,'integer differential recurrence');q.append(val)
  require(sum(q)==0 and all(v==(-1)**m*q[-1-k] for k,v in enumerate(q)),'Laurent parity/mass')
  divisor=den**m*factorial(m);positions+=len(q)
  for k,v in enumerate(q):
   if v:
    rows.setdefault(k-shift*m,[]).append((m,Q(v,divisor)));nonzero+=1
 h=sha256();count=0
 def add(line):
  nonlocal count
  b=(line+'\n').encode();h.update(b);count+=len(b)
 add(f'{M} {len(rows)}')
 for s,items in sorted(rows.items()):
  add(f'{s} {len(items)}')
  for m,c in items:add(f'{m} {pair(c)}')
 lh=h.hexdigest();require(lh==LAU,'Laurent digest')
 print(json.dumps({'source_blob':SRC,'rat_params_sha256':rh,'rat_params_bytes':len(rat),'nonzero_P_terms':len(P),'laurent_sha256':lh,'laurent_bytes':count,'laurent_shifts':len(rows),'positions_m1_60':positions,'nonzero_m1_60':nonzero,'scope':'input binding only, not actual engine execution'},indent=2))
if __name__=='__main__':main(sys.argv[1])
