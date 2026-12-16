#!/usr/bin/env python3
"""Exact structural replay of the direct integer bridge; no physical witness claim."""
from itertools import product
from fractions import Fraction
import json
import hashlib
import sys
from pathlib import Path

ROWS = (
    ('2', '2.229', (612492839736, 380011523885, 916254825643, 568695263478), 1, 13099742869976353, 1302114441275649687000000),
    ('2.229', '2.2297185', (518686534612, 321898529998, 775477272549, 481448960372), 1302114441275649687000000, 17057364367993934591703136401851511000000, 1695502018178597098415291758344040193400198800000),
    ('2.229709', '2.2297192', (518760312771, 321944576194, 775586250432, 481517004765), 1695502018178597098415291758344040193400198800000, 22210640473665594190344537224750877126278113768429221498976400000, 2207737663082360062520247000140237186352044508581864616998254160198800000),
)
G, H, K, D = 10**12, 100000, 10**7, 994
R = K*(H+1)

def require(cond, label):
    if not cond: raise ValueError(label)

def column(M, n):
    a,b,c,d=M; x,y=1,0
    for _ in range(n): x,y=a*x+b*y,c*x+d*y
    return x,y

def vector_margins(M,r,u,v):
    a,b,c,d=M
    return (a*u+b*v-r*u,c*u+d*v-r*v,2*u*a-r*u,2*u*c-r*v)

def check_column(M,r,u,v,n):
    x,y=column(M,n)
    require(r**n*u <= 2*u*x and r**n*v <= 2*u*y,'vector induction')
    require(r**n <= 2*x,'first coordinate cancellation')

# Exhaustive small integer counterexample search and positive controls, not a proof of the universal lemma.
counts = {'tuples':0,'admitted':0,'column_checks':0}
missing = {}
for M in product(range(5), repeat=4):
    for r,u,v in product(range(1,7),range(5),range(5)):
        margins=vector_margins(M,r,u,v)
        ok=(u>0,)+tuple(x>=0 for x in margins)
        counts['tuples']+=1
        if all(ok):
            counts['admitted']+=1
            for n in range(1,9):
                check_column(M,r,u,v,n); counts['column_checks']+=1
        elif ok.count(False)==1:
            which=ok.index(False)
            if which not in missing:
                for n in range(1,9):
                    if r**n > 2*column(M,n)[0]:
                        missing[which]={'matrix':M,'r':r,'u':u,'v':v,'n':n,'margins':margins}
                        break
# The first eigen inequality may follow from other assumptions in special matrices;
# retain only actual found counterexamples, and never infer redundancy from a bounded search.
require(0 in missing and 1 in missing and 2 in missing and 3 in missing and 4 in missing,'missing-condition control coverage')

gap_checks=0
for h,k,E in product(range(1,13),range(1,9),range(11)):
    n=h*(E+2); g=k*h; r=k*(h+1)
    require(2*g**h <= r**h,'Bernoulli block')
    require(2**(E+1)*g**n < r**n,'strict loss gap')
    gap_checks+=1
require(not 2**(0+1)*1**1 < 2**1,'missing extra-block control')
require(not 2**(0+1)*0**0 < 0**0,'zero block control')
require(not 2**(0+1)*0**2 < 0**2,'zero scale control')

rows=[]
for seed,target,M,m,E,width in ROWS:
    a,b,c,d=M;u,v=b,R-a
    margins=vector_margins(M,R,u,v)
    require(u>0 and v>0 and all(x>=0 for x in margins),'actual vector certificate')
    require(G==K*H and R==G+K,'actual growth parameters')
    require(E==m*(2592*131**6+1),'source uniform loss expression')
    n=H*(E+2)
    require(D*n==width,'actual finite width')
    for j in range(1,25): check_column(M,R,u,v,j)
    t=Fraction(target)
    # Exact finite certificate uses p^(D*n) and q^(D*n) symbolically;
    # we do not attempt to evaluate these astronomical exponents.
    rows.append({'seed':seed,'target':target,'p':str(t.numerator),'q':str(t.denominator),'matrix':M,'u':str(u),'v':str(v),'margins':list(map(str,margins)),'loss_exponent':str(E),'macro_count':str(n),'width':str(width),'column_prefix_controls':24})
# Clear-denominator implication check for modest actual integer instances.
extract_checks=0
# If C > L and p^w C <= L q^w N, then p^w < q^w N.
for L,C,pw,qw,N in product(range(1,8),range(1,10),range(1,6),range(1,6),range(0,10)):
    if C>L and pw*C<=L*qw*N:
        require(pw<qw*N,'integer extraction implication');extract_checks+=1
# Exact adversarial examples for bridge hypotheses, not actual physical cap claims.
# Non-strict gap: J all ones, r=2, u=v=1, n=1, G=1, E=0.
require(all(x>=0 for x in vector_margins((1,1,1,1),2,1,1)) and 2**1==2 and 2*column((1,1,1,1),1)[0]<=2 and not 2<2,'strictness necessary control')
# Replacing one common loss with a per-macro loss breaks the conclusion.
require(all(x>=0 for x in vector_margins((2,0,0,2),2,1,0)) and 2**2<2**3 and 2**3*column((2,0,0,2),3)[0]<=2**3*8 and not 2**3<8,'per-macro loss is not a valid substitute')
require(0*1<=1*0 and not 0<0,'positive target numerator necessary')

# Independent small exact rational normalization controls. N is just an integer
# satisfying the count inequality, not asserted to be a cap cardinality.
floor_checks=0
for A in product(range(3),repeat=4):
    for T,p,q,s,G,E in product(range(1,4),range(1,4),range(1,3),range(1,3),range(1,3),range(2)):
        J=tuple((G*q**s*a)//(p**s*T) for a in A)
        for n in range(5):
            ca=column(A,n)[0]; cj=column(J,n)[0]; denom=2**E*T**n
            N=(ca+denom-1)//denom
            require((p**s*T)**n*cj<=(G*q**s)**n*ca,'matrix scale/monotone control')
            require(p**(s*n)*cj<=2**E*G**n*q**(s*n)*N,'cleared floor transfer')
            floor_checks+=1
# Ceiling instead of floor: A00=1, p=2, q=G=T=s=n=1, E=0, N=1.
require(2*1>1 and 2*1>1*1,'ceil-grid control')
# T=0 lets floor inequalities be vacuous; A=0,J00=1,n=1,E=0,N=0.
require(2*0*1<=1*0 and 0<=0*0 and 2*1>0,'zero-denominator control')

source_bound=False
if len(sys.argv)>1:
    if len(sys.argv)!=2: raise ValueError('usage: check_bridge.py [direct_results.json]')
    data=Path(sys.argv[1]).read_bytes()
    require(hashlib.sha256(data).hexdigest()=='fa91d2b5a30e310804f71b5ea316d31e0317b0834daf3a14de390ef66cb22807','pinned direct_results source identity')
    src=json.loads(data)
    for old,(seed,target,M,m,E,width) in zip(src['rows'],ROWS):
        require((old['seed'],old['target'],tuple(old['outer']['matrix_grid']),int(old['seed_dimension']),int(old['uniform_loss_exponent']),int(old['sufficient_dimension']))==(seed,target,M,m,E,width),'source row mismatch')
    require(len(src['rows'])==len(ROWS),'source row count')
    source_bound=True
result={'scope':'formal direct integer bridge structural controls only; no native or full physical witness','small_matrix_controls':counts,'single_dropped_premise_counterexamples':{str(k):v for k,v in sorted(missing.items())},'small_gap_checks':gap_checks,'gap_negative_controls':3,'small_extraction_checks':extract_checks,'strictness_negative_controls':1,'other_extraction_negative_controls':2,'floor_transfer_checks':floor_checks,'floor_negative_controls':2,'source_file_checked':source_bound,'actual_rows':rows,'actual_row_column_checks':72,'no_giant_power_evaluated':True}
print(json.dumps(result,indent=2,sort_keys=True))
