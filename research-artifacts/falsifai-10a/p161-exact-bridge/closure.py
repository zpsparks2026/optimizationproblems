"""Exact conditional scalar bridge. Does not establish actual primitive or tail validity."""
from fractions import Fraction as F
import json, sys
N=1401; M=2100; Q=2**62; R=2**80; J=(N+1)*(N+3)//4
T=F('0.000000306526838703') # prior conditional scaled tail, N1401
PI_LO=F('3.141592653589793238462643383279'); PI_HI=F('3.141592653589793238462643383280')
def atan_bounds(q):
    lo=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(40)),F(0))
    return lo,lo+F(1,81*q**81)
a,b=atan_bounds(5);c,d=atan_bounds(239)
assert PI_LO<16*a-4*d<16*b-4*c<PI_HI
# Pair fourth-power l1 error from STRIP_1232/FFT_PROOF, conditional on actual guards.
E_FFT=F(6918612*17000,Q)
E_WEIGHT=F((M+1)**2*(N+1),2*Q)*F(101,100)
E_PRODUCT=F((M+1)**2*J,2*R)
E_OUTPUT=F(J+701,2*Q) # separately rounded matrix and linear correction
E_AGG=E_WEIGHT+E_PRODUCT+E_OUTPUT
E=E_FFT+E_AGG
assert E_AGG*PI_HI/2<F('0.000000001067')
assert E*PI_HI/2<F('0.000000041133')
def floor(x):return x.numerator//x.denominator
def need(k,eprim):
    if not F(1)<k<F('1.77966891') or eprim<0:raise ValueError('not a competitive target or negative error')
    return floor(Q*(1/k+E+eprim+2*T/PI_LO))+1

def check(h,k,eprim):
    return h>=need(k,eprim)
if __name__=='__main__':
    # These are feasibility thresholds, not certificates. The actual matrix is absent.
    # 1e-8 below is a planning allowance for ALL normalized primitive error, not a verified receipt.
    prim=F('0.00000001')
    for k in map(F,['1.77966890','1.77966880','1.77966860','1.77966850']):
        h=need(k,prim)
        assert check(h,k,prim) and not check(h-1,k,prim)
        print(json.dumps(dict(target=str(k),minimum_head_lower_Q=h,minimum_normalized_head=float(F(h,Q)),minimum_scaled_head=float(F(h,Q)*PI_HI/2),primitive_allowance=str(prim))))
    # Conservative proxy for previous *diagnostic* head (not used to assert a bound).
    diag=F('0.882634631864505'); diagnostic_q=floor(Q*2*diag/PI_HI)
    maxprim=F(diagnostic_q,Q)-1/F('1.77966890')-E-2*T/PI_LO
    print(json.dumps(dict(pair_fft_normalized=str(E_FFT),aggregation_normalized=str(E_AGG),total_normalized=float(E),total_scaled=float(E*PI_HI/2),diagnostic_head_Q=diagnostic_q,diagnostic_only_max_primitive_normalized=float(maxprim))))
    if len(sys.argv)==4:
        h,k,eps=int(sys.argv[1]),F(sys.argv[2]),F(sys.argv[3]);print(json.dumps(dict(conditional_scalar_closure=check(h,k,eps),required_Q=need(k,eps))))
