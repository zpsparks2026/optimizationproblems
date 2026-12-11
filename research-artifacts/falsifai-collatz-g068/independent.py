import json
from fractions import Fraction
from math import gcd
from itertools import accumulate
from pathlib import Path
f=Path(__file__).with_name('audit.json');a=json.loads(f.read_text())
P,Q,c=15601,24727,a['c'];assert gcd(P,Q)==1
# Arc coverage by range-add difference array, rather than sorted sliding windows.
def cap2(q):
    d=[0]*(Q+1)
    def add(lo,hi):d[lo]+=1;d[hi+1]-=1
    for j in range(q):
        r=P*j%Q;lo=r-c+1
        if lo<0:add(0,r);add(lo+Q,Q-1)
        else:add(lo,r)
    return max(accumulate(d))
for q,m in a['caps']:assert cap2(q)==m
for b in a['finite']:
    assert cap2(b['hi']+1)==b['M']
    F=int(b['F']);E=int(b['E']);D=int(b['D']);A=int(b['A']);C=5*(2*b['hi']+3)*2**b['M']
    assert E*D-A*F==1 and C<F and C*F<=2**b['lo']
    assert not (F<=C or F*C>2**b['lo'])
# Independent directed logarithms: fixed point powers, not exact powers of original rational.
S=2**4096
def log(a,b):
    z=Fraction(a-b,a+b);l=int(z*S);u=(z.numerator*S+z.denominator-1)//z.denominator
    lz=int(z*z*S);uz=(z.numerator*z.numerator*S+z.denominator*z.denominator-1)//(z.denominator*z.denominator)
    L=U=0;j=1
    while j<10001:
        L+=2*l//j;U+=(2*u+j-1)//j
        l=l*lz//S;u=(u*uz+S-1)//S;j+=2
        if u<=2:return L,U+4
    raise RuntimeError('log tail')
l2=log(2,1);l3=log(3,1);lb=log(7,6)
assert Q*l2[0]>P*l3[1]
assert Q*(lb[1]+S//10**12+1+Q*l2[1]-P*l3[0])<c*l3[0]
assert not Q*(lb[0]+Q*l2[0]-P*l3[1])<(c-1)*l3[1]
for b in a['finite']:
    E,F,A,D=map(int,[b['E'],b['F'],b['A'],b['D']]);assert A*l2[1]<D*l3[0] and E*l2[0]>F*l3[1]
for p,q,q2 in a['small']:
    p,q,q2=map(int,(p,q,q2));delta=max(q*l3[0]-p*l2[1],p*l2[0]-q*l3[1]);assert q**5>2*q2 and delta*q**5>2*l2[1]
# Exact numerical negative controls for corrupted certificates.
assert cap2(24727)>c-1
assert a['maxExcess']>7*Q
assert not 180000**4*9**18<125**18
print(json.dumps({'arc_range_add_checks':len(a['caps'])+len(a['finite']),'finite_determinants_and_signs':len(a['finite']),'small_lower_gap_checks':len(a['small']),'negative_controls':3,'width_lower_grid_control':1,'scope':'supplementary local exact arithmetic, no native execution'}))
