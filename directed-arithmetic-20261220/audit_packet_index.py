"""Audit the actual compressed orientation convolution and directed score enclosures.
Run from a directory with the pinned packet2tag.py and old_discount_cache.json.
Uses exact rational/integer arithmetic; reduced-size tests are controls, not
an independent rerun of the 155346 full histograms or independent referee review.
"""
import ast, hashlib, json, inspect, random
from fractions import Fraction as F
from functools import lru_cache
from math import comb, isqrt
from itertools import product
from pathlib import Path
import packet2tag as p

assert hashlib.sha256(Path('packet2tag.py').read_bytes()).hexdigest() == 'f732d35fe91bb157f3986c508b5fcd7f37dc9fb98ff823b6b9a2a3ec5501e189'
assert hashlib.sha256(Path('old_discount_cache.json').read_bytes()).hexdigest() == 'e654558355bc62667312a20b891470c0dbda7a1cec182567f456bfbb51a238c2'
D=json.loads(Path('old_discount_cache.json').read_text())
# Extract the actual channel body, rather than transcribing its convolution.
fn=next(x for x in ast.parse(inspect.getsource(p.packet)).body[0].body if isinstance(x,ast.FunctionDef) and x.name=='channel')
ns={'lru_cache':lru_cache,'pairs':p.pairs,'D':D,'U':p.U,'comb':comb}
exec(compile(ast.Module(body=[fn],type_ignores=[]),'pinned-channel','exec'),ns)
channel=ns['channel']

def direct(a,b,c,d,f):
    v=[0]*len(p.pairs)
    for j,k,l in product(range(b+1),range(c+1),range(d+1)):
        A=-2*a+4*b-3*j+10*c-6*k+4*d-12*l+16*f
        B=-2*a+b+3*j+4*c+6*k-8*d+12*l+16*f
        weight=comb(b,j)*comb(c,k)*comb(d,l)
        for i,((r,s),z) in enumerate(zip(p.pairs,p.score(A,B))):
            v[i]+=weight*z*(D[r][j]*D[s][b-j]//p.U)
    return v

def compressed(a,b,c,d,f,mutation=None):
    W=a+b+c+d+f; l=b+2*c+4*f; mu=-4*W+9*l; span=l+4*d
    # Same initial grid and repeated d-convolution as the pinned packet loop.
    grid=[p.score((mu+3*i)//2,(mu-3*i)//2) for i in range(span,-span-1,-2)]
    g=[list(x) for x in zip(*grid)]
    for _ in range(d):g=[[a+b for a,b in zip(v,v[4 if mutation!='stride' else 2:])] for v in g]
    span2=b+2*c;start=(len(g[0])-1-span2)//2
    if mutation=='offset':start+=1
    ch=channel(b,c)
    if mutation=='reverse':ch=[v[::-1] for v in ch]
    return [sum(a*b for a,b in zip(v[start:start+span2+1],cc)) for v,cc in zip(g,ch)]

# Independent high-precision interval for W and W*u^r*v^s.
# Selected powers are MULTIPLIED after taking roots of the base, instead of
# the submitted recurrence which interleaves roots with multiplication.
B0=10**50
floor=lambda x:x.numerator//x.denominator
ceil=lambda x:-floor(-x)
def mullo(a,b):return a*b//B0
def mulhi(a,b):return (a*b+B0-1)//B0
def rootlo(a):return isqrt(a*B0)
def roothi(a):return isqrt(a*B0)+1
@lru_cache(None)
def refscore(a,b):
    A=p.tilt**a; B=p.tilt**b; den=1+A+B
    base=3/den;lo=floor(B0*base);hi=ceil(B0*base)
    L=H=B0
    for k in range(1,39):
        lo=rootlo(lo);hi=roothi(hi)
        if (p.gamma.numerator>>(38-k))&1:
            L=mullo(L,lo);H=mulhi(H,hi)
    return [(F(L,B0)*(A/den)**r*(B/den)**s,F(H,B0)*(A/den)**r*(B/den)**s) for r,s in p.pairs]

# Independently normalize by rational powers of 2 and bound the positive
# atanh series directly; no 4096-prefix table and no tiny residual expansion.
def ref_unit(x):
    assert 1<=x<=2
    v=(x-1)/(x+1)
    s=2*sum(v**(2*i+1)/F(2*i+1) for i in range(65))
    return s,s+2*v**131/(131*(1-v*v))
l2,h2=ref_unit(F(2))
def reflog(x):
    k=x.numerator.bit_length()-x.denominator.bit_length(); y=x*F(2)**(-k)
    if y<1:k-=1;y*=2
    a,b=ref_unit(y)
    return a+k*(l2 if k>=0 else h2),b+k*(h2 if k>=0 else l2)

def main():
    checked=0; coefficients=0
    for W in range(1,9):
        for a in range(W+1):
            for b in range(W-a+1):
                for c in range(W-a-b+1):
                    for d in range(W-a-b-c+1):
                        f=W-a-b-c-d
                        h=(a,b,c,d,f)
                        assert compressed(*h)==direct(*h),h
                        checked+=1; coefficients+=len(p.pairs)
    controls={}
    for mutation in ('stride','offset','reverse'):
        counter=None
        for h in [(0,3,2,2,0),(1,2,0,2,1),(0,5,1,0,1),(1,3,1,1,0)]:
            if compressed(*h,mutation=mutation)!=direct(*h):counter=h;break
        assert counter is not None,mutation
        controls[mutation]=counter
    rng=random.Random(20261220)
    # Include extreme exponent directions, and a reproducible broad interior.
    scores=[(-8*207,16*207),(16*207,-8*207),(16*207,16*207),(-8*207,-8*207),(0,0),(-1,1)]
    scores += [(rng.randrange(-1656,3313),rng.randrange(-1656,3313)) for _ in range(128)]
    # The full rectangular exponent box contains nonphysical score pairs.
    # The published score enclosure can reject them; only test actual score
    # ranges by constructing sums of the five real oriented row types.
    # Generate physical pairs with 207 entries instead of arbitrary rectangle.
    scores=[(-414,-414),(3312,3312),(-1656,828),(828,-1656),(207,828),(828,207),(2070,828),(828,2070)]
    pp=[(-2,-2),(1,4),(4,1),(10,4),(4,10),(-8,4),(4,-8),(16,16)]
    for _ in range(128):
        rows=rng.choices(pp,k=207);scores.append(tuple(map(sum,zip(*rows))))
    score_checks=0
    for a,b in scores:
        out=p.score(a,b); ref=refscore(a,b)
        for val,(lo,hi) in zip(out,ref):
            assert F(val,p.U)<=lo,(a,b,val,lo)
            score_checks+=1
        assert ref[0][1]<F(out[0]+2,p.U),(a,b)
    logs=[F(1),F(2),F(1,2),p.tilt,1/p.tilt,F(3),F(1,3)]
    logs += [F(m,4096)*F(2)**k for m in (4096,4097,5000,8190,8191) for k in (-200,-7,-1,0,1,7,200)]
    logs += [F(rng.randrange(1,1<<100),rng.randrange(1,1<<100))*F(2)**rng.randrange(-200,201) for _ in range(128)]
    for x in logs:
        lo,hi=reflog(x);actual=F(p.log_lower(x.numerator,x.denominator),p.S)
        assert actual<=lo,x
        assert hi-actual<F(1,10**12),x
    # Omitted negative-score mass must be assigned to a global floor, not 0.
    # A tiny exact counterexample for the unsafe alternative.
    w=F(1,4); q=F(1,2); low=F(-2); global_floor=F(-3)
    assert w*low>q*low and w*low+(q-w)*global_floor<=q*low
    controls['omitted_mass_zero_unsafe']=True
    result={'scope':'same-actor exact reduced-histogram and arithmetic audit; no full packet replay',
        'histograms':checked,'compressed_coefficients':coefficients,'score_pairs':len(scores),'score_moment_enclosures':score_checks,
        'log_enclosures':len(logs),'negative_controls':controls,'source_sha256':hashlib.sha256(Path('packet2tag.py').read_bytes()).hexdigest(),
        'cache_sha256':hashlib.sha256(Path('old_discount_cache.json').read_bytes()).hexdigest()}
    print(json.dumps(result,indent=2));Path('AUDIT_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
