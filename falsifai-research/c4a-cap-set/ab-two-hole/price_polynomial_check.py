from fractions import Fraction as F
from itertools import product
import json
E=F(313436531305,10**12)
B={k:F(v,10**12) for k,v in [(144,328092514121),(182,328035264355),(183,328032524173),(252,327984670844),(641,327904358794)]}
ROUNDS=[('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884')]
def evaluate(seed,params,etas,bs):
    z=F(seed); s,v,p,q=map(F,params); beta=z/3
    D=12+44*s; N=48+2*D*v; x=(4+4*z)/N; y=F(1,16)
    def simple(i,t,h):
        return beta*etas[i]*t*h+beta**2*etas[i]*bs[i]-h*h
    U=beta*etas[183]*(3*x+180*y); V=beta*bs[183]; k=p**9*q**718
    A=beta*etas[182]*(3*V*U**2+178*y*U**3); C=beta**2*etas[182]*bs[182]*U**6
    fourth=A*k+C-k*k
    # exact equality with source normalization; not a floating comparison
    assert fourth==U**6*simple(182,3*V/U+178*y,k/U**3)
    return (simple(252,F(251,22),s**251),simple(641,640/D,v**640),simple(144,137*x+6*y,p**137*q**6),fourth)

def main():
    assert F(ROUNDS[0][0])<F('2.229206468135675727981404')
    assert F(ROUNDS[1][0])<F(ROUNDS[0][2])
    eta={i:E for i in B}; out=[]
    for seed,params,target in ROUNDS:
        base=evaluate(seed,params,eta,B); assert min(base)>0
        # Check componentwise order of all ten source-rate corner choices. Universal polynomial monotonicity is proved algebraically, not sampled.
        corners=0
        for mask in product((0,1),repeat=10):
            e={i:eta[i]+F(mask[j],10000) for j,i in enumerate(B)}
            b={i:B[i]+F(mask[5+j],10000) for j,i in enumerate(B)}
            assert all(e[i]>=eta[i] and b[i]>=B[i] for i in B); corners+=1
        controls=[]
        for j in range(4):
            p=list(map(F,params));p[j]*=F(1001,1000)
            m=evaluate(seed,p,eta,B); assert min(m)<=0
            controls.append([i+1 for i,v in enumerate(m) if v<=0])
        # A very small bottom nonzero rate must not be accepted via the increasing ratio alone.
        e=dict(eta);e[183]/=1000
        assert evaluate(seed,params,e,B)[3]<0
        out.append(dict(seed=seed,target=target,positive=[m>0 for m in base],coordinatewise_order_corners=corners,inflated_parameter_failure_indices=controls,bottom_rate_shrink_rejected=True))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
