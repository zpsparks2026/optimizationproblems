"""Exact comparison of independently generated moment enclosures, without upstream redistribution."""
import json, sys, hashlib
from pathlib import Path
from fractions import Fraction as Q
def check(x,m):
    if not x:raise ValueError(m)
a,b,t=map(Path,sys.argv[1:]); x=json.loads(a.read_text());y=json.loads(b.read_text());raw=t.read_bytes()
check(hashlib.sha1(b'blob '+str(len(raw)).encode()+bytes([0])+raw).hexdigest()=='958268fddb917f442a15c5e589ab45ce04d1d169','source tail blob')
z=json.loads(raw)['M_cos_exact'];check(x['input_subset_sha256']==y['input_subset_sha256']=='fa2036194ab1928733eb39c3a5f5e8b8abffb2a66e9827d07efef66173956d45','physical digest')
check(len(x['rows'])==len(y['rows'])==len(z)==102 and x['rows'].keys()==y['rows'].keys(),'key coverage')
overlap=contains=reject=0
for k,v in x['rows'].items():
    l,h=(Q(int(p),int(x['scale'])) for p in v);L,H=(Q(int(p),int(y['scale'])) for p in y['rows'][k])
    check(l<=h and L<=H,'interval order')
    check(max(l,L)<=min(h,H),k+' cross-grid');overlap+=1
    w=z[k.replace(',',', ')];m,r,e=int(w['m']),int(w['r']),int(w['e']);a0=(m-r-1)*Q(10)**e;b0=(m+r+1)*Q(10)**e
    check(l<=a0<=b0<=h,k+' source ball containment');contains+=1
    shift=max(h,H)-min(l,L)+Q(1,int(x['scale']));check(l+shift>H or L>h+shift,'negative control');reject+=1
print(json.dumps({'cross_grid_overlap':overlap,'source_ball_contains':contains,'shifted_controls_rejected':reject}))
