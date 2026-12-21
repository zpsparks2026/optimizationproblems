"""Exact source-quotient shortcut check; no packet regeneration or third-party data."""
from fractions import Fraction as F
import json

L=F('6807119169220242192900658072874304736614803370190859437261/235725136187835208841808204282253906250000000000000000000')
G=F('24493598406060872732679679353101672507679361703/14577981902624638117212086861824000000000000000000')
s=F(2230431461,10**9); z=F(5576081,2500000); t=F(26181,25000); gamma=F(200712994189,2**38)
E=F(51003952,3125)

def ln_bounds(x,n=32):
    if x<1:
        a,b=ln_bounds(1/x,n);return -b,-a
    u=(x-1)/(x+1)
    lo=2*sum((u**(2*i+1)/ (2*i+1) for i in range(n)), F(0))
    hi=lo+2*u**(2*n+1)/((2*n+1)*(1-u*u))
    return lo,hi

def residual(z,h=20_000_000,N=10**12,eps=F(1,4_000_000),c0=16):
    lz,uz=ln_bounds(z); _,loss=ln_bounds(z/s); _,ut=ln_bounds(t)
    margin=L+G-36*uz-loss
    # monotone log(1+N/w)/N; 1+N/207 < 2^33 at N=10^12.
    b=(1+N//207).bit_length()
    assert 1+F(N,207)<2**b and uz<1 and 2*h<3**c0
    overhead=F(1+b*(h-1)+h*(c0+1),N)
    finite=h*(margin-eps)-(h-3)*E/N-3*G-32*ut-7*uz-overhead
    return margin,finite,b

def main():
    m,r,b=residual(z)
    lz,_=ln_bounds(z);_,u3=ln_bounds(F(3)); gm=lz-gamma*u3
    assert z-F(89217293,40000000)==F(3,40000000)
    assert gm>0 and m>F(1,10**6) and r>7
    # At large N seed constant c_s may be paid with one unit of slack.
    assert r-1>6
    controls={'larger_target_fails': residual(F('2.2304326'))[0]<0,
              'short_height_fails': residual(z,h=1_000_000)[1]<0,
              'large_count_loss_fails': residual(z,eps=F(1,10**6))[1]<0,
              'inflated_gamma_fails': lz-F(1)*u3<0}
    assert all(controls.values())
    out={'input_blob':'7681d71c8143f25cd84becb3214a9b37e4e9b478','margin_lower_floor_1e15':m.numerator*10**15//m.denominator,'finite_slack_lower_floor_1e9':r.numerator*10**9//r.denominator,'gamma_margin_lower_floor_1e15':gm.numerator*10**15//gm.denominator,'height':20_000_000,'N_min_for_sampling_overhead':10**12,'group_log2_bound':b,'controls':controls}
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
