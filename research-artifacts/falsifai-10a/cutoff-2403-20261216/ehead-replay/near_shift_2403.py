'''Source-linked exact discarded-shift bound at cutoff 2403; no head replay.'''
from math import factorial
from fractions import Fraction as Q
from hashlib import sha1
from pathlib import Path
import json,sys
raw=Path(sys.argv[1]).read_bytes()
if sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()!='047483ec8440c8ce7e9f420874a43bdddf065df3':raise ValueError('source hash')
phys=json.loads(raw);N,F,M=2403,1792,60
P={int(k):Q(v) for k,v in phys['P'].items()}
assert all(k>0 and k%2 for k in P) and sum(map(abs,P.values()))==1
assert phys['Q']=={'1':'-1'}
B=sum(abs(Q(v['amplitude'])) for v in phys['outer_profile'])
assert 80*B<23 and N+M-1<6400 and N<6400
# pi<22/7 gives positive frequencies u<=281.6<320. For |u-80s|<80, s in 0..4.
assert Q(22*F,140)<320
# squared analytic bound (3/8)^6400 * 80^(2(N-1))*3^46/N!
a,b=3**6446*80**(2*(N-1)),8**6400*factorial(N)
assert (a<<2140)<b and (a<<2142)>=b
print(json.dumps({'source_blob':'047483ec8440c8ce7e9f420874a43bdddf065df3','N':N,'F':F,'M':M,'P_l1':str(sum(map(abs,P.values()))),'P_at_1':str(sum(P.values())),'B':str(B),'near_shift_indices':[0,1,2,3,4],'max_near_shifts':2,'uniform_omitted_shift_bound':'2^-1070','next_dyadic_ceiling_rejected':True},indent=2))
