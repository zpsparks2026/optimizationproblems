"""Exact downstream six-premise transfer; does not recompute Gu/Du physical premises."""
from fractions import Fraction as Q
from math import comb, factorial
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json

def atan_bounds(x, n=64):
    if not (0 < x < 1 and n % 2 == 0): raise ValueError('atan domain')
    a=sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)), Q(0))
    return a,a+x**(2*n+1)/Q(2*n+1)

def arc_bounds(r,n=192):
    if not 0 < r < 1: raise ValueError('arcsin domain')
    def term(j): return Q(comb(2*j,j),4**j*(2*j+1))*r**(2*j+1)
    a=sum((term(j) for j in range(n)), Q(0))
    return a,a+term(n)/(1-r*r)

def fmt(q,direction):
    with localcontext() as c:
        c.prec=28;c.rounding=direction
        return str(Decimal(q.numerator)/Decimal(q.denominator))

def calculate(s=Q(159,50),p=Q(8183,10**10),g=Q('0.882634026899790'), A=(114760,38780,14170,5030,31602000,720)):
    if not (s>1 and 0<=p<1 and g>0 and len(A)==6 and min(A)>=0): raise ValueError('input domain')
    al,au=atan_bounds(Q(1,5));bl,bu=atan_bounds(Q(1,239));pil,piu=16*al-4*bu,16*au-4*bl
    r=s*s/(1+s*s);lam=(1+s*s)/2
    ll,lu=arc_bounds(r); al,au=atan_bounds(1/s)
    b_l,b_u=2*al/piu,2*au/pil;c0l,c0u=b_l*b_l,b_u*b_u
    cl,cu=2*ll/piu+2*b_l-1,2*lu/pil+2*b_u-1
    if not 0<c0l<=c0u<cl<=cu<1: raise ValueError('C bounds')
    xl=((1-p)*Q('.882668')+p*r)/(1-p*c0l)
    xu=((1-p)*Q('.882669')+p*r)/(1-p*c0u)
    if not 0<xl<=xu: raise ValueError('x bounds')
    M=Q(0);parts=[]
    for j,a in enumerate(A,1):
        B=sum((Q((-1)**k*factorial(2*j-1)*factorial(j-1-k),2**k*factorial(k)*factorial(2*j-1-2*k))/lam**(j-1-k) for k in range(j)),Q(0))
        C=s*s*B*B/(piu*piu*lam*lam*factorial(2*j))
        L=Q(comb(2*j,j),4**j*(2*j+1))*r**(2*j+1)
        z=min((1-p)*Q(a,10**12),p*(L+xl*C));M+=z;parts.append(fmt(z,ROUND_FLOOR))
    num=(1-p)*g+p*(2*r-lu-2*xu*(cu-c0l))+2*M
    if num<=0: raise ValueError('nonpositive numerator')
    w=num/(1-p*cl);K=piu/(2*w)
    return w,K,M,parts

def main():
    w,k,m,parts=calculate(); target=Q('1.7796685580'); guw=Q('0.8826341959')
    if not (k<target and w>guw): raise ValueError('competitive transfer failed')
    # These are failure-of-certification controls, not counterexamples to the statements.
    tests={'zero_probability':calculate(p=Q(0))[1]>=target,'no_cancellation':calculate(A=(0,)*6)[1]>=target,'over_tight_target':k>=Q('1.7796685573'),'weakened_g':calculate(g=Q('0.8826340260'))[1]>=target}
    if not all(tests.values()): raise ValueError('adverse control')
    print(json.dumps({'scope':'conditional on Gu PROOF.md equation (2), no new physical inputs','s':'159/50','p':'8183/10000000000','target':str(target),'W_lower':fmt(w,ROUND_FLOOR),'K_upper':fmt(k,ROUND_CEILING),'target_margin_lower':fmt(target-k,ROUND_FLOOR),'W_gain_over_Gu_published_denominator_lower':fmt(w-guw,ROUND_FLOOR),'cancellation_lower':fmt(m,ROUND_FLOOR),'cancellation_parts_lower':parts,'controls':tests},indent=2))
if __name__=='__main__':main()
