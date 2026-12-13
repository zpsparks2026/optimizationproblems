"""Check compact rational transfer certificates against pinned A/B DP output."""
import json, hashlib
from fractions import Fraction as F
from pathlib import Path
raw=Path(__file__).with_name('alternating_exact.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='42717ed17577c3a56312f7465914cc945bafee4de74d0e44433516c257caf3b2'
data=json.loads(raw); S=data['scale']; Q=10**6
assert S==10**40 and data['dimension']==994
certs={
 '2.2296877':((1495412,1242940),(2147556,887200),(1497073,1225340)),
 '2.2296884':((1495413,1243300),(2147594,887500),(1497075,1225700)),
}
# A lower bound and separate upper bounds for first-step coefficients.
A=F(64,100); B1=F(38,100); B2=F(635,1000)
assert len(data['rounds'])==4
assert {(r['target'],r['reverse']) for r in data['rounds']}=={(t,rev) for t in certs for rev in (False,True)}
for r in data['rounds']:
    H=(F(r['target'])/F('2.2292'))**994
    for key,(p,m),lower,C in zip(('main_lower','tail1_upper','tail2_upper'),certs[r['target']],(True,False,False),(A,B1,B2)):
        a,b,c,d=r[key]; assert min(a,b,c,d,p,m)>0
        # M entries are integers on scale S, vector is (Q,p), rate m/Q.
        v=(Q*(a*Q+b*p)-m*S*Q,Q*(c*Q+d*p)-m*S*p)
        coeff=(F(a,S),F(c*Q,S*p))
        if lower:
            assert min(v)>=0 and min(coeff)>=C and F(m,Q)>H
        else:
            assert max(v)<=0 and max(coeff)<=C and F(m,Q)<H
    m=certs[r['target']][0][1]; t=max(certs[r['target']][1][1],certs[r['target']][2][1])
    assert m>t
    # Integer-only check, and monotonic extension to every N>=82.
    assert 320*m**81>=1015*t**81
    assert 320*m**80<1015*t**80
    print('PASS',r['target'],'reverse',r['reverse'],'N>=82')
print('PASS 12 compact certificates, 4 effective cone checks')
