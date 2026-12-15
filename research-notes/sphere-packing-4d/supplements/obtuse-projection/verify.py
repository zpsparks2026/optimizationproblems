"""Exact checks of the obtuse-simplex projection lemma, Dec 15 2026.
Independent authored arithmetic, not a native or full crop replay.
"""
from fractions import Fraction as F
from itertools import combinations
import json

checks = 0

def ck(condition, message):
    global checks
    if not condition:
        raise AssertionError(message)
    checks += 1

T = F(1027, 625)
z = F(433, 1000)

def bound(r, k):
    denominator = r - 2 + F(2, k)
    if denominator <= 0:
        raise ValueError('outside the positive-denominator domain')
    return r - (2-r)**2 / denominator

B = bound(T, 2)
C = bound(T, 1)
lo = (F(3,2)-B)/(T-B)
hi = (C-F(4,3))/(T-F(4,3))
ck(B == F(581,402) and C == F(1608,1027), 'exact projection bounds')
ck(F(4,3) <= B < F(3,2) <= C < F(8,5) < T, 'pivot separation')
ck(lo == F(13750,49729) and hi == F(447500,596687), 'share endpoints')
ck(0 < lo < hi < 1, 'share domain')
ck(lo*(1-lo)>z*z and hi*(1-hi)>z*z, 'concave endpoint product')

# Independent reference-point Gram solution: no centered imbalance formulas.
def circum(D, subset):
    a, *rest = subset
    G = [[(D[a][i] + D[a][j] - D[i][j])/2 for j in rest] for i in rest]
    n = len(G)
    # Exact LDL pivots certify realizability/affine independence.
    H = [row[:] for row in G]
    for k in range(n):
        p = H[k][k]
        if p <= 0:
            raise ValueError('nonpositive Gram pivot')
        for i in range(k+1,n):
            for j in range(k+1,n):
                H[i][j] -= H[i][k]*H[k][j]/p
    rhs = [G[i][i]/2 for i in range(n)]
    aug = [G[i][:]+[rhs[i]] for i in range(n)]
    for k in range(n):
        p = aug[k][k]
        aug[k] = [x/p for x in aug[k]]
        for i in range(n):
            if i != k:
                v = aug[i][k]
                aug[i] = [x-v*y for x,y in zip(aug[i],aug[k])]
    a = [row[-1] for row in aug]
    return sum(x*y for x,y in zip(a,rhs)), [1-sum(a),*a]

def matrix(edges):
    D = [[F(0) for _ in range(5)] for _ in range(5)]
    for i,j in combinations(range(5),2):
        D[i][j] = D[j][i] = F(edges.get((i,j),4))
    return D

ridge = matrix({(i,j):3*B for i,j in combinations(range(3),2)})
tetra = matrix({(i,j):F(8,3)*C for i,j in combinations(range(4),2)})
examples = [('regular',matrix({})),('sharp-ridge',ridge),('sharp-tetra',tetra)]
# A finite, deterministic falsification set; not the continuum proof.
for i,j in combinations(range(5),2):
    for e in (F(1,10), F(1,4), F(1,2)):
        examples.append((f'one-edge-{i}-{j}-{e}', matrix({(i,j):4+e})))

case_count = 0
for name,D in examples:
    ck(all(D[i][j]>=4 for i,j in combinations(range(5),2)), 'separation '+name)
    r, fullweights = circum(D, tuple(range(5)))
    ck(F(8,5)<=r<=T and all(w>0 for w in fullweights), 'short simplex '+name)
    for h in (3,4):
        for subset in combinations(range(5),h):
            s, weights = circum(D,subset)
            ck(all(w>0 for w in weights), 'obtuse projection '+name)
            ck(F(2*(h-1),h)<=s<=bound(r,5-h), 'projection bound '+name)
            case_count += 1
    for trip in combinations(range(5),3):
        b,_ = circum(D,trip)
        for other in set(range(5))-set(trip):
            c,_ = circum(D,tuple(sorted((*trip,other))))
            X = (c-b)/(T-b)
            ck(lo<=X<=hi and X*(1-X)>z*z, 'area range '+name)

# Realizable extremal controls: exact positive Gram and all distances >=2.
rr,_ = circum(ridge, tuple(range(5)))
rb,_ = circum(ridge, (0,1,2))
tr,_ = circum(tetra, tuple(range(5)))
tc,_ = circum(tetra, (0,1,2,3))
ck(rr==T and rb==B, 'ridge equality witness')
ck(tr==T and tc==C, 'tetra equality witness')
ck(rb>B-F(1,10**9), 'reject stricter universal ridge radius')
ck(tc>C-F(1,10**9), 'reject stricter universal tetra radius')
ck(hi*(1-hi)<F(434,1000)**2, 'reject inflated area certificate using these endpoint inequalities')

eta = z/(F(3,2)+2*z)
ck(eta==F(433,2366), 'unchanged long share')
f0=F('181068453/545640788000')
f1=F('2249696730876498457054548333518422881/2787547893718553008733126430733606722856')
q=f0+eta*(f1-f0)
L=F('278863530999534667/85899345920000000')
p=F('314159265358979323846/100000000000000000000')
D=p*p/2*(1-q)/(9*p*p/8-L)
expected=F('81332647671055959243768606848958902775143535542738309549044249208874928487970841723699/129547385954487335185063937709004744399585046966820523086133881646600596817847352482000')
ck(D==expected and D<F('0.627821604210')<F('0.6278220686657682'), 'unchanged conditional endpoint')
print(json.dumps({'checks':checks,'short_simplices':len(examples),'subface_cases':case_count,'nested_area_cases':len(examples)*20,'B':str(B),'C':str(C),'X_lower':str(lo),'X_upper':str(hi),'X_product_lower_margin':str(lo*(1-lo)-z*z),'X_product_upper_margin':str(hi*(1-hi)-z*z),'sharp_realizable_radius_witnesses':2,'negative_controls':3,'eta':str(eta),'conditional_endpoint':str(D),'scope':'Exact local geometric proof checks and unchanged conditional endpoint; no new crop sign run, native or human verification.'},indent=2))
