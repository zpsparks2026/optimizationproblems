"""Same-actor independent small-state semantic audit; not production replay or native receipt."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import isqrt,comb
from pathlib import Path
import hashlib,json,random
import packet2tag as P
assert hashlib.sha256(Path('packet2tag.py').read_bytes()).hexdigest()=='f732d35fe91bb157f3986c508b5fcd7f37dc9fb98ff823b6b9a2a3ec5501e189'
assert hashlib.sha256(Path('discount_cache.json').read_bytes()).hexdigest()=='e654558355bc62667312a20b891470c0dbda7a1cec182567f456bfbb51a238c2'
cache=json.loads(Path('discount_cache.json').read_bytes())
# Independent labelled 3x3 transition: actual affine line v+c*r, rather than protected-column pair.
def canon(t):return tuple(sorted(tuple(sorted(r)) for r in t))
def step(t,u,v=None,c=None):
    return canon(tuple(tuple(t[r][h]+int(r!=u and (v is None or h!=(v+c*r)%3)) for h in range(3)) for r in range(3)))
def encode(t):return sum(a<<(12*r+4*h) for r,row in enumerate(t) for h,a in enumerate(row))
p=P.p2/(P.p1+P.p2); aa=9*(p.denominator-p.numerator);bb=p.numerator; den=27*p.denominator
A={((0,0,0),)*3:1};B={0:1}; exact_moments=[[F(0)] for _ in range(6)]; state_counts=[]
for n in range(1,6):
    a,b=defaultdict(int),defaultdict(int)
    for state,count in A.items():
        for u in range(3):
            a[step(state,u)]+=count*aa
            for v,c in product(range(3),repeat=2):a[step(state,u,v,c)]+=count*bb
    for state,count in B.items():
        rows=(state&4095,(state>>12)&4095,state>>24)
        for keep in range(3):
            ra=rows[keep];rb=P.row_next(rows[(keep+1)%3]);rc=P.row_next(rows[(keep+2)%3]);b[P.packed(ra,rb[3],rc[3])]+=count*aa
            for v1 in rb[:3]:
                for v2 in rc[:3]:b[P.packed(ra,v1,v2)]+=count*bb
    # Production row/column sorting is numerical lexicographic from highest nibble;
    # canonical tuples above sort lexicographically from lowest entry. Translate before comparing.
    def pencode(t):
        rows=sorted(sum(a<<(4*h) for h,a in enumerate(row)) for row in t)
        return rows[0]|(rows[1]<<12)|(rows[2]<<24)
    assert {pencode(t):c for t,c in a.items()}==dict(b)
    assert sum(a.values())==den**n
    bins=[0]*(n+1)
    for t,c in a.items():bins[min(min(r) for r in t)]+=c
    for k in range(1,7):exact_moments[k-1].append(sum(F(c,den**n)*(1-P.tilt**(-9*j))**k for j,c in enumerate(bins)))
    state_counts.append(len(a));A,B=a,b
# Independent uncapped (j<=5) exact binomial distribution of tag count.
tag=P.p1+P.p2; cache_checks=0
for k in range(1,7):
    for j in range(6):
        exact=sum(comb(j,n)*tag**n*(1-tag)**(j-n)*exact_moments[k-1][n] for n in range(j+1))
        assert F(cache[k][j],P.U)<=exact
        # each stage incurs at most one fixed-point rounding unit plus initial one
        assert exact-F(cache[k][j],P.U)<=F(j+1,P.U)
        cache_checks+=1
# independent higher-precision dyadic power interval using successive roots then multiplication
R=1<<180
def ceil(n,d):return -((-n)//d)
def power_interval(x):
    lo=R*x.numerator//x.denominator;hi=ceil(R*x.numerator,x.denominator);a=b=R
    for j in range(1,39):
        lo=isqrt(lo*R);v=hi*R;hi=isqrt(v);hi+=int(hi*hi<v)
        if P.gamma.numerator&(1<<(38-j)):
            a=a*lo//R;b=ceil(b*hi,R)
    return F(a,R),F(b,R)
rng=random.Random(20261221)
points=[(-1656,-1656),(-1656,3312),(3312,3312),(0,0),(-1,1),(-2,-2),(1,4),(4,1),(10,4),(-8,4),(16,16)]+[(rng.randrange(-1656,3313),rng.randrange(-1656,3313)) for _ in range(32)]
score_checks=0
for a,b in points:
    A,B=P.tilt**a,P.tilt**b;den=1+A+B;lo,hi=power_interval(3/den);v=P.score(a,b)
    assert F(v[0],P.U)<=lo and hi<=F(v[0]+2,P.U)
    for i,(r,s) in enumerate(P.pairs):
        assert F(v[i],P.U)<=lo*(A/den)**r*(B/den)**s
        score_checks+=1
# Direct sign enumeration of small packet channels: compare to optimized RB/C/D convolutions
# use production fixed-point weights to isolate combinatorial indexing, not numerical rounding.
channel_checks=0;orientation_negative_rejected=0
for b,c,d in [(2,1,1),(3,2,0),(4,1,2),(1,2,3),(5,0,0),(2,0,4),(0,3,2),(2,1,0)]:
    a=2;f=1;W=a+b+c+d+f;l=b+2*c+4*f;mu=-4*W+9*l;span=l+4*d
    grid=[P.score((mu+3*i)//2,(mu-3*i)//2) for i in range(span,-span-1,-2)]
    g=[list(z) for z in zip(*grid)]
    for _ in range(d):g=[[u+v for u,v in zip(row,row[4:])] for row in g]
    for ix,(r,s) in enumerate(P.pairs):
        ch=[comb(b,j)*(cache[r][j]*cache[s][b-j]//P.U) for j in range(b+1)]
        for _ in range(c):ch=[u+v for u,v in zip([0,0]+ch,ch+[0,0])]
        start=(len(g[ix])-1-(b+2*c))//2
        fast=sum(u*v for u,v in zip(g[ix][start:start+b+2*c+1],ch))
        direct=wrong=0
        for flags in product((0,1),repeat=b+c+d):
            j=sum(flags[:b]);k=sum(flags[b:b+c]);m=sum(flags[b+c:]);plus=-2*a+16*f+4*b-3*j+10*c-6*k+4*d-12*m;minus=mu-plus
            val=P.score(plus,minus)[ix];direct+=val*(cache[r][j]*cache[s][b-j]//P.U)
            wrong+=val*(cache[r][b-j]*cache[s][j]//P.U)
        assert fast==direct
        channel_checks+=1;orientation_negative_rejected+=int(wrong!=direct)
assert orientation_negative_rejected>0
# Source affine-column condition is a bijection; collapsed constant-slope mutation fails.
affine_pairs={((v+c*0)%3,(v+c*1)%3) for v,c in product(range(3),repeat=2)}
assert len(affine_pairs)==9 and len({(v,v) for v in range(3)})==3
out={'source_sha256':hashlib.sha256(Path('packet2tag.py').read_bytes()).hexdigest(),'cache_sha256':hashlib.sha256(Path('discount_cache.json').read_bytes()).hexdigest(),'tag_steps':5,'tag_state_counts':state_counts,'exact_cache_moment_checks':cache_checks,'dyadic_score_pairs':len(points),'dyadic_score_moment_checks':score_checks,'direct_channel_checks':channel_checks,'orientation_mutation_distinguishing_cases':orientation_negative_rejected,'affine_map_mutation_rejected':True,'native':False,'production_replay':False,'independent_person':False}
print(json.dumps(out,indent=2))
