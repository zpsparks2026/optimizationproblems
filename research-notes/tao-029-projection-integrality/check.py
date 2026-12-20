from fractions import Fraction as F
from math import comb
import json
T=F(667,2000); A=F(25,72); B=F(56,5); u=F(6,7); c=3*T/8-F(1,3); z0=F(36,5); R=F(27,14)
assert A*(z0-F(9,2))**2>R and u+c*F(9,2)<0
# h(z)=u+c*z-3/8*(z-kT)*((k+1)T-z), expanded on z=lo+width*t.
def bern(k,lo,hi):
    w=hi-lo;r=lo-k*T
    h=[u+c*lo-F(3,8)*r*(T-r),w*(c-F(3,8)*(T-2*r)),F(3,8)*w*w]
    g=[sum((h[i]*h[j] for i in range(3) for j in range(3) if i+j==l),F(0))*B for l in range(5)]
    g[0]+=A*(lo-z0)**2-R;g[1]+=2*A*(lo-z0)*w;g[2]+=A*w*w
    return [sum((g[j]*F(comb(i,j),comb(4,j)) for j in range(i+1)),F(0)) for i in range(5)]
minimum=F(100); n=0
for k in range(18):
    l=max(k*T,F(9,2));h=(k+1)*T
    if l>=h:continue
    for j in range(100):
        lo=l+(h-l)*j/100;hi=l+(h-l)*(j+1)/100
        b=bern(k,lo,hi); assert min(b)>0;minimum=min(minimum,*b);n+=1
# Perturbation transfer: epsilon 1e-8, delta 1e-7 radians, distance to repaired planar unit vector <= 102e-6.
eps=F(1,10**8); delta=F(1,10**7); E=F(102,10**6)
# normalized projection distance squared = 2(1-sqrt(1-eps)); bound using sqrt(1-eps)>=1-eps.
# sharper bound 2eps/(2-eps), and angle repair costs <=5delta.
assert F(101,10**6)**2>2*eps/(2-eps)
assert F(101,10**6)+5*delta<E
# cos(pi/3-delta) >= 1/2 + (sqrt(3)/2)*sin(delta) - delta^2/4
# use sqrt(3)/2>4/5, sin(delta)>=delta-delta^3/6
assert F(1,2)+F(4,5)*(delta-delta**3/6)-delta**2/4>(F(1,2)+eps)/(1-eps)
assert (F(1,2)+E)**2*F(4,3)<T
# Negative control: T=.334, z=16T, all saturated, this scalar lower bound no longer contradicts.
U=F(167,500); Z=16*U; C=3*U/8-F(1,3)
neg=A*(Z-z0)**2+B*(u+C*Z)**2-R;assert neg<0
print(json.dumps({'cap':str(T),'intervals':n,'bernstein_coefficients':5*n,'minimum_coefficient':str(minimum),'minimum_decimal':float(minimum),'spectral_tail_excluded':str(eps),'transfer_cap':str((F(1,2)+E)**2*F(4,3)),'negative_control_margin':str(neg)},indent=2))
