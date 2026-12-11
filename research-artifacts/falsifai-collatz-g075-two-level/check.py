#!/usr/bin/env python3
"""Supplementary exact arithmetic for the two-level G075 extension; no native receipt."""
from fractions import Fraction as F
from collections import Counter
import json
J=32768; D=1024; eta=1-F(1,2**30); A=F(221,50); beta=F(14,25)
p0=F(141,50); P=F(31,10); charge=F(91,50)
# Count allowed shortcut parity words independently from the G075 final-run generator.
states={(-1,0):1}
for _ in range(68):
    nxt=Counter()
    for (bit,r),n in states.items():
        for b,cap in [(0,2),(1,3)]:
            if b!=bit: nxt[b,1]+=n
            elif r<cap: nxt[b,r+1]+=n
    states=nxt
C=sum(states.values()); assert C==24589469950191200
assert A<F(112,25)<F(9,2) and A<F(81,16) and A<8
assert 221**2000 < 150**2000 * 2**1119
assert A*C/2**69 < F(1,2000)
assert F(1119,2000)+F(1,2000)==beta
assert 3**12>2**19
assert (p0-2)*J>5
assert 1+64*D<=2**17
# exact Gibbs charge at t=7/8, kappa<=301/100, no log decision
kappa=1+F(2*D,D-1); assert kappa<F(301,100)
t=F(7,8); Z=2*t+2*t**9; assert Z>1
assert Z**100*(1/t)**301<2**182
assert F(182,100)==charge
# cell count, trim, small-overhead bounds
ell=lambda j,p: (p*(j+1)+6)*F(12,19)+1
assert 3*(ell(J,P)+1)<128*J
assert 3*D*128*J < 2**(J-30)
assert J>=D*2 and 128*J==2**22
# Ratio monotonicity: constants and log(128j)/j decrease for j>=J.
# At J, use exact rational margins; affine endpoints and kink cover entire slabs.
m1=J-23-beta/eta*ell(J,p0)
m2={str(p): min(2,p-1)*J-68-beta/eta*charge*ell(J,p) for p in (p0,F(3),P)}
assert m1>0 and all(v>0 for v in m2.values())
# Stronger explicit effective condition follows by m>=2^J.
h=3244; eps=F(2001,1000)
assert (P-1-eps)*J>h
# Negative controls: do not extend the same envelope blindly.
failed_p=F(388,125) # 3.104
assert 2*J-68-beta/eta*charge*ell(J,failed_p)<0
# Next convergent Q>m^2.1/2: m^(1.1)>6, so (2/3)m^2.1-m>m^2.1/2.
assert (P-2)*J>3
print(json.dumps({'parity_words':C,'amplitude':str(A),'beta':str(beta),'upper_height_exponent':str(P),'one_level_margin':str(m1),'two_level_margins':{p:str(v) for p,v in m2.items()},'effective_prefactor_bits':h,'effective_exponent':str(eps),'negative_p':str(failed_p),'negative_p_margin':str(2*J-68-beta/eta*charge*ell(J,failed_p))},indent=2))
