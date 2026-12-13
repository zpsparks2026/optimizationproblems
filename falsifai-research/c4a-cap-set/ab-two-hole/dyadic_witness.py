"""Exact finite-witness cutoff, conditional on pinned physical forest and mass certificates.
No capacity digits, native receipt, or independent human review asserted.
"""
from fractions import Fraction as F
from math import ceil
import json
D=2048
T=F(99999997,100000000)
F0=F('2.2292')
P=3154*D
G=7*D+2
ROUNDS=[('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877','1.242940',25),('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884','1.243300',3)]

def cd(a,b):
    assert a>=0 and b>0
    return (a+b-1)//b

def loss_exponent(m):
    assert m>=1
    return G*cd(m-1,6)+P+cd(P,69)

def cutoff(m,ppm):
    E=loss_exponent(m)
    k=E+2
    B=cd(10**6,ppm)
    n=max(81,B*k)
    return 994*(n+1)

assert F(28,25)**6<2
assert F(28,25)**7>2 # cannot use block of seven with this witness
assert F(101,100)**69<2
assert F(101,100)**70>2 # maximal block under this bound
assert P==6459392 and G==14338
results=[]
for seed,vals,target,r,ppm in ROUNDS:
    z=F(seed)
    assert 1<z<3 and z/2<F(28,25)
    assert all(0<F(x)*T<F(101,100) for x in vals)
    x=(F0/F(target))**994*T**414
    q=F(r)*x
    assert F('0.32')*x>F(1,4)
    assert q>1+F(ppm,10**6)
    assert q<1+F(ppm+1,10**6) # reject next ppm for these rounded certificates
    B=cd(10**6,ppm)
    assert B*ppm>=10**6 and (B-1)*ppm<10**6
    assert B>=81
    results.append(dict(seed=seed,target=target,ppm=ppm,block=B,example_seed_width_1000=cutoff(1000,ppm)))
# The following checks exercise the ceiling algebra; they are not universal proof by sampling.
for m in range(1,10001):
    l=cd(m-1,6)
    assert 6*l>=m-1 and (l==0 or 6*(l-1)<m-1)
    assert loss_exponent(m)==G*l+P+cd(P,69)
    for row in results:
        M=cutoff(m,row['ppm']);n=M//994-1
        assert M%994==0 and n>=81 and n//row['block']>=loss_exponent(m)+2
assert F(ROUNDS[1][0])<F(ROUNDS[0][2])
print('PASS exact dyadic constants, 2 strict round margins, 4 bound/round-margin controls')
print('PASS 10000 seed-width ceiling controls, 20000 cutoff controls')
print('P=',P,'G=',G,'P+ceil(P/69)=',P+cd(P,69))
for row in results: print(row)
print('Example only: two-round composite width at m=1000:',cutoff(cutoff(1000,25),3))
with open('dyadic_witness.json','w') as f: json.dump(dict(scope='conditional on physical forest law and exact mass certificate',d=D,P=P,G=G,E_constant=P+cd(P,69),rounds=results,ceiling_controls=10000,cutoff_controls=20000),f,indent=2);f.write('\n')
