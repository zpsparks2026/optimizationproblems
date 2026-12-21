#!/usr/bin/env python3
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
from packet2tag import S, log_lower

def lo(x): return F(log_lower(x.numerator, x.denominator),S)
def req(c, why):
    if not c: raise ValueError(why)

raw=Path('MINIMAL_RESULT.json').read_bytes()
req(sha256(raw).hexdigest()=='16ae40d44384a9592c946d87e4c2c83a705e1e67343b0cb66aeccf4887f11274','wrong directed result input')
req(sha256(Path('packet2tag.py').read_bytes()).hexdigest()=='f732d35fe91bb157f3986c508b5fcd7f37dc9fb98ff823b6b9a2a3ec5501e189','wrong log primitive')
a=json.loads(raw); L=F(a['L_seed']); G=F(a['G5']); s=F(2230431461,10**9); z=F(5576081,2500000); comparator=F(89217293,40000000)
req(1<s<z and z-comparator==F(3,40000000),'candidate mismatch')
old_margin=L+G+36*lo(1/z)+lo(s/z)/207
req(old_margin==F(a['margin']),'old margin mismatch')
new_margin=L+G+36*lo(1/z)
req(new_margin-old_margin==-lo(s/z)/207>0,'loss removal mismatch')
req(new_margin>F(14,10**7),'nonpositive direct margin')
# These are failed sufficient checks, never upper bounds on capacity.
inflated=L+G+36*lo(1/F('2.2304326'))
old_family=F(a['old_projective_control'])-lo(s/z)/207
req(inflated<0 and old_family<0,'negative controls did not reject')
# Exact finite extraction test: no real powers. n = original dimension; k = kernel rank;
# r = number in group before retention. At least ceil(r/2) survive.
def eligible(groups,n,p,q):
    req(n>=1 and p>q>0 and all(0<=k<n and r>=0 for k,r in groups),'malformed groups')
    weights=[r*p**k*q**(n-k) for k,r in groups]
    return bool(groups) and sum(weights)>2*len(groups)*p**n
cases=0; passed=0
from itertools import product
for n in range(1,5):
 for p,q in [(2,1),(3,2),(5,3),(7,4)]:
  for ks in product(range(n),repeat=2):
   for rs in product(range(11),repeat=2):
    g=list(zip(ks,rs));cases+=1
    if eligible(g,n,p,q):
     passed+=1
     req(any(((r+1)//2)*q**(n-k)>p**(n-k) for k,r in g),'finite extraction counterexample')
# Strict inequality and grouping count really matter.
req(not eligible([(0,4)],1,2,1),'strict equality control')
req(not eligible([(0,4),(0,1)],1,2,1),'group count control')
req(all(((r+1)//2)*1**(1-k)<=2**(1-k) for k,r in [(0,4),(0,1)]),'control not adversarial')
result={'scope':'exact arithmetic reuse and abstract finite extraction sanity check only; no full physical proof/native receipt','old_margin':str(old_margin),'direct_margin':str(new_margin),'direct_margin_approx':float(new_margin),'removed_loss':str(new_margin-old_margin),'removed_loss_approx':float(new_margin-old_margin),'inflated_sufficient_check':str(inflated),'old_family_sufficient_check':str(old_family),'integer_cases':cases,'eligible_cases':passed,'strict_and_group_count_controls_rejected':2,'input_sha256':sha256(raw).hexdigest()}
print(json.dumps(result,indent=2)); Path('RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
