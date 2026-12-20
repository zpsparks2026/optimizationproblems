"""Exact compact sub-eigenvector for the already published fixed C49a delta.
No search over words or graph modifications other than the frozen delta.
"""
from pathlib import Path
import json,hashlib
raw=Path('source.json').read_bytes()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='67ec97602b6d7ab2c6a1a65f6b82af3ee1a47c1a'
g=json.loads(raw);n=26;N=[[0]*n for _ in range(n)];M=[[0]*n for _ in range(n)]
for e in g['edges']:
 i,j=e['src'],e['dst'];M[i][j]=len(e['words']);N[i][j]=M[i][j]
 if (i,j)==(15,17):assert 10695 not in e['words']
N[15][17]+=1
q=1571689854470080843;d=10**18;A=q**15;B=d**15
mul=lambda m,v:[sum(a*b for a,b in zip(row,v)) for row in m]
# All comparisons and normalization use integers; no floats.
S=10**30;v=g['certificate']['v'];v=[S*x//max(v) for x in v]
for i in range(10000):
 w=mul(N,v);slack=[B*a-A*b for a,b in zip(w,v)]
 if min(slack)>0:break
 v=[S*x//max(w) for x in w]
else:raise RuntimeError('no strict direct certificate')
from fractions import Fraction
rate=min(Fraction(a,b) for a,b in zip(w,v));assert rate>Fraction(A,B)
# Choose a compact rational P/Q strictly between q^15 and min row ratio.
Q=10**30;P=rate.numerator*Q//rate.denominator
assert P*B>A*Q
assert all(Q*a>=P*b for a,b in zip(w,v))
u=[1,1]+[0]*24;t=u
for _ in range(3):t=mul(N,t)
assert min(t)>0
D=max((a+b-1)//b for a,b in zip(v,t)); assert all(D*a>=b for a,b in zip(t,v))
# Finite transfer: N^(3+h)u >= (P/Q)^h v/D;
# ratio to q^(47+15h) >= L/F*(1+Delta/Base)^h.
base=A*Q;diff=P*B-base;L=(v[0]+v[1])*d**47;F=D*q**47
h=max(0,(F-L)*base//(L*diff)+1);assert (base+h*diff)*L>base*F
assert h==0 or (base+(h-1)*diff)*L<=base*F
# Old matrix and the smallest integer increase of the floored direct ratio fail.
# The earlier q+1 decimal negative control need not fail with a tighter vector;
# we do not optimize or publish new digits in this fixed-candidate scope.
assert any(B*a<=A*b for a,b in zip(mul(M,v),v))
raised_digit_rejected=any((q+1)**15*b>=B*a for a,b in zip(w,v))
assert any(Q*a<(P+1)*b for a,b in zip(w,v))
out=dict(status='PASS',sourceBlob='67ec97602b6d7ab2c6a1a65f6b82af3ee1a47c1a',delta={'src':15,'dst':17,'word':10695},boundNumerator=str(q),boundDenominator=str(d),scale=str(S),iterations=i,vector=list(map(str,v)),P=str(P),Q=str(Q),D=str(D),h=str(h),walkLength=str(3+h),dimension=str(47+15*h),strictRows=n,oldMatrixRejected=True,raisedDigitRejected=raised_digit_rejected,raisedRatioNumeratorRejected=True,certificate='Q*N*v >= P*v, P*d^15 > Q*q^15, D*N^3*u >= v, Bernoulli finite transfer',scope='Exact author-side compact arithmetic certificate for already checked fixed witness; not kernel or native')
Path('direct-vector.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
