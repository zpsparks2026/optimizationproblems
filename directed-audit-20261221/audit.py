"""Independent small-instance packet implementation audit; not a native receipt."""
from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import product
from math import comb
import hashlib, json, random
import packet2tag as p

def require(b, msg):
    if not b: raise AssertionError(msg)

def encode_table(s):
    rows=[sum(x << (4*i) for i,x in enumerate(sorted(s[k:k+3]))) for k in (0,3,6)]
    return sum(x << (12*i) for i,x in enumerate(sorted(rows)))

def raw_step(raw, t1, t2):
    out=defaultdict(int)
    for state,n in raw.items():
        for protected in range(3):
            rows=[r for r in range(3) if r != protected]
            fail=[int(i//3 != protected) for i in range(9)]
            out[tuple(a+b for a,b in zip(state,fail))]+=n*t1
            for c1,c2 in product(range(3),repeat=2):
                f=fail.copy();f[3*rows[0]+c1]=f[3*rows[1]+c2]=0
                out[tuple(a+b for a,b in zip(state,f))]+=n*t2
    return out

def prod_step(states,t1,t2):
    out=defaultdict(int)
    for state,n in states.items():
        rows=(state&4095,(state>>12)&4095,state>>24)
        for keep in range(3):
            ra=rows[keep]; rb=p.row_next(rows[(keep+1)%3]);rc=p.row_next(rows[(keep+2)%3]);
            out[p.packed(ra,rb[3],rc[3])]+=n*t1
            for v1,v2 in product(rb[:3],rc[:3]):out[p.packed(ra,v1,v2)]+=n*t2
    return out

def tag_test():
    # Integer weights from independently deriving the conditional type mixture.
    q=p.p2/(p.p1+p.p2); t1=9*(q.denominator-q.numerator);t2=q.numerator; den=27*q.denominator
    raw={(0,)*9:1};packed={0:1};out=[]
    for n in range(1,5):
        raw=raw_step(raw,t1,t2);packed=prod_step(packed,t1,t2)
        reduced=defaultdict(int)
        for s,v in raw.items():reduced[encode_table(s)]+=v
        require(reduced==packed,('tag table',n));require(sum(raw.values())==den**n,('mass',n))
        out.append({'n':n,'raw_states':len(raw),'canonical_states':len(packed)})
    return out

def orient_test(D):
    tested=0
    for b,c,d in product(range(4),range(3),range(1,4)):
        a=2;f=1;W=a+b+c+d+f;l=b+2*c+4*f;mu=-4*W+9*l;span=l+4*d
        grid=[p.score((mu+3*i)//2,(mu-3*i)//2) for i in range(span,-span-1,-2)]
        g=[list(x) for x in zip(*grid)]
        for _ in range(d):g=[[x+y for x,y in zip(v,v[4:])] for v in g]
        for k,(r,s) in enumerate(p.pairs):
            v=[comb(b,j)*(D[r][j]*D[s][b-j]//p.U) for j in range(b+1)]
            for _ in range(c):v=[x+y for x,y in zip([0,0]+v,v+[0,0])]
            start=(len(g[k])-1-(b+2*c))//2
            actual=sum(x*y for x,y in zip(g[k][start:start+b+2*c+1],v))
            expect=0
            # direct enumeration of individual signs, no convolution or histogram binomial coefficients
            for rb in product((0,1),repeat=b):
                j=sum(rb)
                for C in product((0,1),repeat=c):
                    for Dsign in product((0,1),repeat=d):
                        plus=-2*a+16*f+sum(1 if x else 4 for x in rb)+sum(4 if x else 10 for x in C)+sum(-8 if x else 4 for x in Dsign)
                        minus=mu-plus
                        expect+=p.score(plus,minus)[k]*(D[r][j]*D[s][b-j]//p.U)
            require(expect==actual,('convolution',b,c,d,r,s,expect,actual));tested+=1
    return tested

def ln_bounds_unit(x):
    # independent series, no production normalization or lookup table
    require(F(1)<=x<=2,'normalized log')
    u=(x-1)/(x+1);part=2*sum(u**i/i for i in range(1,113,2));err=2*u**113/(113*(1-u*u));return part,part+err

def ln_bounds(x):
    k=0
    while x<1:x*=2;k-=1
    while x>=2:x/=2;k+=1
    a,b=ln_bounds_unit(x);c,d=ln_bounds_unit(F(2))
    return (a+k*c,b+k*d) if k>=0 else (a+k*d,b+k*c)

def logs_test():
    rng=random.Random(180421);xs=[F(1),F(2),F(1,2),F(3),F(1,3),F(5576081,2500000),F(2230431461,10**9),1/p.tilt]
    xs += [F(rng.randrange(1,1<<32),rng.randrange(1,1<<32))*F(2)**rng.randint(-220,220) for _ in range(96)]
    strict=0
    for x in xs:
        lo,hi=ln_bounds(x); got=F(p.log_lower(x.numerator,x.denominator),p.S)
        require(got<=lo,('log lower',str(x)));strict+=got<lo
        require(hi-got<F(1,10**12),('log accuracy',str(x)))
    return {'checked':len(xs),'strict':strict}

def controls(D):
    # Removing equal choices from the canonical transition incorrectly loses mass.
    q=p.p2/(p.p1+p.p2); t1=9*(q.denominator-q.numerator);t2=q.numerator
    correct=prod_step({0:1},t1,t2)
    bad=3*t1+3*len(set(p.row_next(0)[:3]))**2*t2
    require(bad!=sum(correct.values()),'deduplicated protected-column choices accepted')
    # Changing the direction of the three RB slots while keeping the moment label changes the result.
    correct=p.score(3,12)[p.idx[(1,0)]]*(D[1][3]*D[0][0]//p.U)
    wrong=p.score(12,3)[p.idx[(1,0)]]*(D[1][3]*D[0][0]//p.U)
    require(correct!=wrong,'reversed RB moment direction accepted')
    # Multiplying the lower log(2) approximation by a negative normalization exponent is invalid.
    lo,hi=ln_bounds(F(1,2));bad=F(-p.prefix(8192)[0],p.S)
    require(bad>hi,'negative log normalization control accepted')
    return 3

if __name__=='__main__':
    D=json.load(open('discount_cache.json'))
    C=2+16*p.W*(p.tilt-1);coef=C*(p.W-1)/2
    result={'packet_source_sha256':hashlib.sha256(open('packet2tag.py','rb').read()).hexdigest(),'tag_raw_vs_packed':tag_test(),'orientation_moment_convolution_checks':orient_test(D),'log_bounds':logs_test(),'adversarial_controls_rejected':controls(D),'finite_packet_error_bound':{'range_upper':str(C),'per_chain_level_coefficient':str(coef),'at_N_1e11':str(coef/10**11)},'finite_auxiliary_relative_error_b100':str(F(2)**(-42)/31),'scope':'same-actor independent algorithm audit; not full packet replay, native receipt or kernel proof'}
    print(json.dumps(result,indent=2))
