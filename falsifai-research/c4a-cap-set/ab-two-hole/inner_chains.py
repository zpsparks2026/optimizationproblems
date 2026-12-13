"""Exact uniform chain-length certificate for both frozen 4a amplification rounds.
Reconstructs Lu's public Table 2 and Sec. 5.3 parameters; does not use their code/data.
No Lean/native execution or independent human review claimed.
"""
from fractions import Fraction as F
from random import Random
import json

ETA = F(313436531305,10**12)
B = {144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROUNDS = [
 ('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),
 ('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884')]
DELTA=F(1,10**19)
ALPHA=F(992,1000)
LENGTH=10**17
DET=137*718-9*6
assert DET==98312

def chain_params(seed,params):
    z=F(seed);s,v,p,q=map(F,params);beta=z/3
    D=12+44*s;N=48+2*D*v;x=(4+4*z)/N;y=F(1,16)
    u=beta*ETA*(3*x+180*y);rr=F(B[183],10**12)/(ETA*(3*x+180*y))
    return [(252,F(251,22),s**251,F(1)),(641,640/D,v**640,F(1)),
            (144,137*x+6*y,p**137*q**6,F(1)),(182,3*rr+178*y,p**9*q**718/u**3,u**3)],beta,N*p,128*q

def check_witness(a,b,c,h,delta=DELTA,alpha=ALPHA):
    r=h*(1+delta)
    return min(a,b,c,h,r)>0 and 0<alpha<=1 and a>=alpha*r and a*r+b*c>=r*r

def floor(q): return q.numerator//q.denominator

def cone_split(A,B,d):
    assert A>=0 and B>=0 and d>0
    u=718*A-9*B;w=137*B-6*A
    if min(u,w)<0: raise ValueError('outside cone')
    gu,ru=divmod(u,DET*d);gw,rw=divmod(w,DET*d)
    a=d*(137*gu+9*gw);b=d*(6*gu+718*gw)
    ra=A-a;rb=B-b
    assert DET*ra==137*ru+9*rw and DET*rb==6*ru+718*rw
    assert 0<=ra<146*d and 0<=rb<724*d
    return gu,gw,ra,rb

def main():
    assert ALPHA*(1+LENGTH*DELTA)>1
    assert ALPHA*(1+10**16*DELTA)<=1 # deliberately insufficient cutoff for this elementary test
    records=[];controls=1
    for seed,params,target in ROUNDS:
        terms,beta,X,Y=chain_params(seed,params)
        assert X>1 and Y>1
        for arity,t,h,scale in terms:
            a=beta*ETA*t;b=beta*ETA;c=beta*F(B[arity],10**12)
            assert check_witness(a,b,c,h)
            assert not check_witness(a,b,c,h,F(1,10**17));controls+=1
            assert not check_witness(a,b,c,h,DELTA,F(1));controls+=1
            r=h*(1+DELTA)
            gap=(a*r+b*c-r*r)/(h*h)
            margin=a/r-ALPHA
            assert gap>0 and margin>0
            # Only use exact rational arithmetic; print conservative integer floors.
            records.append({'target':target,'arity':arity,'relative_supervector_gap_floor_1e21':floor(gap*10**21),
                'initial_component_margin_floor_1e9':floor(margin*10**9),
                'common_length':str(LENGTH),'type2_scale_positive':scale>0})
            print('PASS',target,arity,'gap floor x10^21',floor(gap*10**21),'init margin floor x10^9',floor(margin*10**9))
    # Boundary and huge-integer checks support, but do not replace, the universal division identity.
    rng=Random(20261213);n=0
    for d in (1,2,7,10**6,LENGTH):
        for A,B0 in [(0,0),(137*d,6*d),(9*d,718*d),(137*d+9*d,724*d),(137,6),(9,718)]:
            cone_split(A,B0,d);n+=1
        for _ in range(500):
            A=rng.randrange(10**22);low=(6*A+136)//137;high=718*A//9
            if low<=high:
                B0=rng.randrange(low,high+1);cone_split(A,B0,d);n+=1
    for a,b in [(0,1),(1,0),(9,719),(137,5)]:
        try:cone_split(a,b,LENGTH)
        except ValueError: controls+=1
        else: raise AssertionError('bad cone accepted')
    result={'claim':'uniform elementary chain length, not a new capacity bound','delta':str(DELTA),'alpha':str(ALPHA),
            'length':str(LENGTH),'bernoulli_product':str(ALPHA*(1+LENGTH*DELTA)),
            'determinant':DET,'witnesses':records,'cone_controls':n,'negative_controls':controls}
    with open('inner_chains.json','w') as out:json.dump(result,out,indent=2);out.write('\n')
    print('PASS',len(records),'new exact inner-chain supervectors;',n,'cone splits;',controls,'negative controls')
if __name__=='__main__': main()
