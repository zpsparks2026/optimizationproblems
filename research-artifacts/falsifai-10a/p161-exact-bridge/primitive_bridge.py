"""Exact error-budget interface for an actual source-matched primitive assembly, not a receipt."""
from fractions import Fraction as F
from math import factorial
import json
N=1401; M=2100; K=32768; J=2**56; Q=2**62; H=2**128
t=F(997,1000)
# Derivative in the real threshold variable: Mehler, t^-N<100, sqrt(1-t*t)>3/40, pi>3.
assert t**N>F(1,100) and 1-t*t>F(3,40)**2
assert F(2)*100/(3*F(3,40))<32**2
assert 38**2>N+1 and 65**2>2*M+1
# Sign-saturation tail outside |s|>16, since sum |a|<1.
x=F(225,4)
assert sum((x**k/factorial(k) for k in range(160)),F(0))>2*10**24
# Exact physical constants of pinned primitive_grid.cpp (Peng/Ren).
la=F(17234670337576735171,20000000000000000000)
a=[F(-683664790512221,5000000000000000),F(210251029030421,2500000000000000),F(-2136926142618817,50000000000000000),F(3815733882548219,250000000000000000)]
b=[F(-91762684324025364521,50000000000000000000),F(2630271982013917217,6250000000000000000),F(-7544371695907842207,50000000000000000000),F(1412826035912896311,25000000000000000000),F(-1900116405707627717,100000000000000000000),F(106820616638860551,25000000000000000000)]
assert sum(map(abs,a))<1 and 16*abs(la)+sum(map(abs,b))<20
# q scalar |q_j-trend| <= 33/32; q node vector error, then normalized FFT stage errors.
eq=F(32,J)+F(38,Q)
assert eq>F(1,10**24) and F(33,32)+eq<F(26,25)
# Require root construction with norm error <=1/Q; Q128 root recurrence guard.
assert 12*K*Q<H and 12*(M+1)*Q<H
es=F(0)
for _ in range(15):es=(1+F(1,Q))*es+F(3,Q)
assert es<F(64,Q) and F(26,25)+es<F(21,20)
eqF=65*eq+F((2*M+1)*38*64,Q)
assert eqF<F(23,10**13) # 2.3e-12
# p/lin signed128 dot guards: require observed column sum S_j <=384*J and phase coord<=Q+1.
assert 384*J*(Q+1)<2**127
assert 384*J*21*J<2**127
assert F(8193,256)<33
# Norm of weighted Hermite vector <=16 by same Mehler derivative bound divided by 2.
ep=33*(F(38,J)*(1+F(1,Q))+F(16,Q))+F(38,2*Q)
el=F(33,32)*(F(38*21+16,J))+F(38,2*Q)
assert ep<F(2,10**14) and el<F(2,10**14)
# Exact-real spatial error <1e-22, entire exact-real analytic vector error <3e-12 (STRIP_1232).
eta=ep+F(1,10**22)
efinite=eqF*(1+eta)**4+200*4*ep*(1+eta)**3+4*el
etotal=F(3,10**12)+efinite
ematrix=(2+etotal)*etotal
assert etotal<F(3,10**11) and ematrix<F(1,10**10)
print(json.dumps(dict(q_node_l2=float(eq),q_fft_scalar_error_Q=float(es*Q),q_retained_fourier_l21=float(eqF),p_vector_l2=float(ep),linear_vector_l2=float(el),finite_vector_l2=float(efinite),total_vector_l2=float(etotal),normalized_matrix_l1=float(ematrix),planning_upper='1/10000000000',status='CONDITIONAL: actual grid/assembly guards not supplied'),indent=2))
