# Matching-stratum polynomial pricing for typed pair and anchor kernels

Zach Sparks — falsIF.ai — 2026-12-16. Derivation and implementation generated with GPT-6.2. Scoped methods note; independent native admission, formal proof and external verification are outstanding. No unrestricted kissing-number record or priority/novelty claim.

## Statement and proof

Consider four unit vectors with mutual inner products at most 1/2. An edge with dot <= -87/100 belongs to a matching: if two such edges met, their other endpoints would have inner product at least 2(87/100)^2-1=2569/5000>1/2, by the angular triangle inequality. Partition matching edges by the seven threshold predicates .87,.90,.95,.97,.99,.995,1; type 0 is nonmate, type 7 is exactly antipodal. Up to vertex permutation, the type strata are the empty matching, seven single-edge patterns and 28 unordered pairs of edge types, hence 36. Bound each polynomial piece on the closure of its own type domain; do not replace one piece by another on a shared threshold.

For an order-four lift with N=43 set r_k=binom(43,k)/binom(4,k), c=e_0 and h_ij=e_a-e_0 for a positive type a, zero otherwise. Within a fixed stratum these coefficients are constant. For ordered i,j the typed pair coefficient matrix is

r_|{i,j}| cc^T + sum_(p!=i) r_|{i,j,p}| h_ip c^T + sum_(q!=j) r_|{i,j,q}| c h_jq^T + sum_(p!=i,q!=j) r_|{i,j,p,q}| h_ip h_jq^T.

Multiply by P_l(t_ij), sum over i,j and contract arbitrary symmetric matrices for l=0,...,12. Here P_0=1,P_1=t,P_(l+1)=((2l+3)tP_l-lP_(l-1))/(l+3). Every resulting pair monomial is supported on one edge.

For an ordered triple i,j,k set u=t_ij,v=t_ik,t=t_jk, w=t-uv, a=(1-u²)(1-v²). Set Q_0=1,Q_1=2w,Q_(l+1)=2w Q_l-a Q_(l-1). The anchored kernel entry is Q_l(2u)^r(2v)^s/(l+1); its type vector is r_|{i,j,k}| c + sum_(p!=i) r_|{i,j,k,p}| h_ip. Sum over ordered triples, contract symmetric matrices for each of 8 types and l=0,...,6, and substitute diagonal dots 1 when indices coincide. The 13 pair and 56 anchor contractions combine into one polynomial on the stratum. Every monomial is supported on a single edge or the three edges of a triangle, even though the coefficients depend on the full type pattern. This is an algebraic statement for arbitrary real weights, not a positivity assertion.

**Singular faces.** If t_ij=-1 then x_j=-x_i, so substitute t_jk=-t_ik before any interval pricing. After two exact antipodal pairs only one cross dot remains, in [-1/2,1/2]. After one pair there are three representative vertices. Intersect representative dot intervals with all signed preimage intervals; all actual quartets survive. Substitution in the *combined* polynomial retains exact cancellations which are lost when independent unconstrained box prices are summed. Each surviving edge monomial is assigned with equal weight to every surviving triangle containing it, and the constant is split equally among those triangles. The resulting component polynomials sum exactly to the quotient polynomial; with two representatives use their single edge. Bounding each component on a superset of its physical projected domain and summing the maxima gives a valid, not necessarily sharp, upper bound.

On a surviving triangle containing a nonexact mate substitute its three dots as d-1,s+r,s-r. Let alpha=d/2. The orthogonal half-sum and half-difference of the mate vectors have squared norms alpha,1-alpha. Cauchy-Schwarz and the angular cap imply s²<=alpha and |r|<=1/2-s<=1/2+sqrt(alpha). The Gram determinant condition is alpha(1-alpha)-(1-alpha)s²-alpha r²>=0. Use the rational box obtained from the exact deficit interval and an upward rational bound on sqrt(alpha). Exact binomial expansion transforms the polynomial. A subbox can be rejected only if a necessary polynomial has strictly negative interval upper bound or if all points violate a required angular inequality.

For a univariate degree-n polynomial on [L,H], the degree-n Bernstein coefficients of x^k are
b_i = sum_(j=0)^min(i,k) binom(k,j)L^(k-j)(H-L)^j binom(i,j)/binom(n,j).
Indeed x=L+(H-L)z and z^j=sum_i binom(i,j)/binom(n,j) B_i^n(z). Tensor products give the multivariate coefficient formula. Bernstein basis functions on a closed box are nonnegative and sum to one, so the largest coefficient bounds the polynomial above. Closed subdivision, taking the maximum of retained child bounds, preserves soundness. A minimum of two sound upper bounds is sound. Sum the component upper bounds to obtain a valid price for the entire 69-block subfamily over every physical matching stratum. This is not a certificate for the other PSD blocks, scalar selectors, graph/profile terms or the complete separation objective.

## Exact reproduction controls

The following independently reproducible example shows why imposing the singular identities *before* pricing matters. On two antipodal pairs t_02=t, t_03=-t, t_12=-t, t_13=t. For any K>=0 the polynomial K(t_02+t_12)^2 - 1/1000 reduces identically to -1/1000. Bounding its two original dot variables independently in [-1/2,1/2] instead produces K-1/1000. The reduction is exact and remains valid for either sign of other added coefficients.

The rational Bernstein formula can be checked with standard Python:

```python
from fractions import Fraction as F
from math import comb
from itertools import product

def bern(n,k,L,H):
    return [sum(F(comb(k,j)*comb(i,j),comb(n,j))*L**(k-j)*(H-L)**j
                for j in range(min(i,k)+1)) for i in range(n+1)]
def evaluate(b,z):
    n=len(b)-1
    return sum(v*comb(n,i)*z**i*(1-z)**(n-i) for i,v in enumerate(b))
for n in range(13):
    for k in range(n+1):
        for z in map(lambda i:F(i,10), range(11)):
            L,H=F(-1,2),F(1,2)
            b=bern(n,k,L,H)
            assert evaluate(b,z)==(L+(H-L)*z)**k
            assert min(b)<=evaluate(b,z)<=max(b)
for t in map(lambda i:F(i,100),range(-50,51)):
    assert 10**100*(t-t)**2-F(1,1000)==-F(1,1000)
assert 2*F(87,100)**2-1>F(1,2)
```

## Archived numerical application (scope disclosure)

A separate owner-pinned original S48 archive was used for a Branch 1 diagnostic, covering the 69 typed PSD contractions on all 36 strata and 4,933 original atoms. The source normalization was undone using exact rational embeddings of stored binary64 values; unscaled symmetric weights were rounded to multiples of 2^-100 with entry error <=2^-101. The physical rounding allowance follows from |P_l|<=1 by the zonal addition theorem/Cauchy-Schwarz, and |Q_l/(l+1)|<=1 from Q_l=a^(l/2) U_l(w/sqrt(a)), |U_l(z)|<=l+1 on [-1,1], with the singular case by continuity. The pair lift has at most 16 terms per ordered pair, anchor lift at most 4 per ordered triple, all bounded by r_4; multiply by the factors 2^(r+s) and sum entrywise absolute errors (twice off-diagonal). The total allowance for these dimensions was less than 2.139e-18. This is a coefficient-rounding allowance, not a certificate for floating computations or dual PSD feasibility.

Local exact compiled values were checked against every original atom, independent literal recurrence at each canonical stratum and its permutation, and rational conversion controls. All 36 refined bounds improved on the separate-component baseline. In particular the double-exact-antipodal stratum had an extremely loose independent-box upper bound >10^101; the quotient upper is approximately -0.00145230669505659, for this subfamily alone. The maximum refined bound across all strata is still positive, approximately 2.9036603623. The raw archived inputs are not redistributed; these private archive diagnostics are not an independently reproduced public record. The reproducibility source and exact observations were delivered in the private owner archive with SHA256 bbb665b06485076a31cc4719c48fce2044982c59bcef0b9cccd16b642700c774. No full-cone solve or universal unrestricted improvement, native admission, execution, Governor decision or kernel certification is asserted. Prior quadratic-price-oracle note is the predecessor; this note extends the compiler to the full typed subfamily rather than one fixed fiber.
