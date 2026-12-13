"""Exact finite-height reduction, conditional on the pinned A/B physical transfer.
No new capacity digits, native receipt, or independent human verification.
"""
from fractions import Fraction as F
from hashlib import sha256
import json

ETA=F(313436531305,10**12)
B={144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROUNDS=[('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877','1.242940'),('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884','1.243300')]
T=1-F(3,10**8); DELTA=F(4,10**6); ALPHA=F(124,125); D=2048
MARGIN=F(2,10**6); F0=F('2.2292')

def params(seed,vals):
    z=F(seed);s,v,p,q=map(F,vals);beta=z/3
    d=12+44*s;N=48+2*d*v;x=(4+4*z)/N;y=F(1,16)
    u=beta*ETA*(3*x+180*y);rr=F(B[183],10**12)/(ETA*(3*x+180*y))
    terms=[(252,F(251,22),s**251),(641,640/d,v**640),(144,137*x+6*y,p**137*q**6),(182,3*rr+178*y,p**9*q**718/u**3)]
    return beta,N*p,128*q,terms

def ok(a,b,c,h,delta):
    r=h*(1+delta)
    return min(a,b,c,h)>0 and a>=ALPHA*r and a*r+b*c>=r*r

def floor(x): return x.numerator//x.denominator

assert ALPHA*(1+D*DELTA)>1
assert ALPHA*(1+2000*DELTA)<=1
# The 414 exponent dominates at most 138 retained seven-slots each losing T^3.
assert T**414*(1+F(15,10**6))>1+MARGIN
assert (1-F(4,10**8))**414*(1+F(15,10**6))<=1+MARGIN
results=[]; controls=2; high_delta_rejected=0
for seed,vals,target,r_old in ROUNDS:
    beta,X,Y,_=params(seed,vals)
    smaller=[F(x)*T for x in vals]
    assert all(0<v<2 for v in smaller)
    b2,X2,Y2,terms=params(seed,smaller)
    assert beta==b2 and X2>=T**3*X and Y2==T*Y
    x=(F0/F(target))**994
    assert F(r_old)*x>1+F(15,10**6)
    assert F('0.32')*x*T**414>F(1,4)
    assert F(r_old)*x*T**414>1+MARGIN
    for arity,t,h in terms:
        a=beta*ETA*t;b=beta*ETA;c=beta*F(B[arity],10**12)
        assert ok(a,b,c,h,DELTA)
        if not ok(a,b,c,h,F(5,10**6)):high_delta_rejected+=1
        r=h*(1+DELTA)
        results.append(dict(target=target,arity=arity,gap_floor_ppb=floor((a*r+b*c-r*r)/(h*h)*10**9),init_margin_floor_ppb=floor((a/r-ALPHA)*10**9)))
    print('PASS',target,'four strict chain comparisons; weight scaling; outer margin ppm floor',floor((F(r_old)*x*T**414-1)*10**6))
assert high_delta_rejected>=2;controls+=high_delta_rejected
out=dict(scope='conditional finite-height reduction for both frozen A/B rounds',height=D,price_factor=str(T),delta=str(DELTA),alpha=str(ALPHA),outer_margin=str(MARGIN),witnesses=results,negative_controls=controls)
print('PASS',len(results),'exact chain certificates;',controls,'negative controls')
with open('height_slack.json','w') as f:json.dump(out,f,indent=2);f.write('\n')
