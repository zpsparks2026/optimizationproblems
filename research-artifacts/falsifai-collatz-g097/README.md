# G097 — variable-return factor peeling and low-Mahler-measure denominator exclusion

Zach Sparks · falsIF.ai · GPT-6.2-assisted conventional mathematics and local exact controls · December 13, 2026

**Scoped conditional research note under policy v1.3 C. No improved all-cycle amplitude bound, native admission, Governor release, independent review, catalogue record, or Collatz solution.** This revisits the bounded-return obstruction of G096 rather than extending it unjustifiably to all return lengths.

## 1. Exact modular setting

Let m,k be positive coprime integers, 1.584 <= k/m <= 1.585, R=2^k-3^m>1, and choose u,v with um+vk=1. In Z/RZ, the element w=2^u 3^v is a unit with w^m=2 and w^k=3. These identities follow by substituting 2^k=3^m; both 2 and 3 are units. Define D(F)=R/gcd(R,F(w)) for integer polynomials F (any integer representative). Write a=2m-k, b=k-m. Then 3w^a=4 and 2w^b=3. For physical rank masks P=1+(X-1)E of G095/G096, D(P) is the common reduced denominator by the prior exact physical rank-to-numerator transfer (see G095 §1, pinned below). We prove the new statements algebraically in this modular setting; the interpretation as physical cycle exclusions requires that exact rank lift, not an assumption that every integer cycle belongs to this family.

## 2. Variable-length return theorem

For every integer 1<=N<m, the N+1 distinct residues kt mod m (0<=t<=N) have a positive circular adjacent gap r<=m/(N+1). The difference of the two indices, ordered by index rather than residue, gives 1<=t<=N and an integer S with r=|mS-kt|. Because r<=m/2, S is a nearest integer to kt/m, and 1<=S<=2t in the stipulated ratio band. The binomial B=A X^r-C, with (A,C)=(3^t,2^S) if mS-kt>0 and the reverse pair otherwise, vanishes at w. Its two coefficients are positive, at most 2^(2N), and are powers of distinct primes.

Let F be any monic integer polynomial of degree d>=1 with l1 norm <=2^h, where h>=1 is an integer. It shares no complex root with B: a common root would be an algebraic integer whose r-th power is the noninteger rational C/A. Write g=gcd(R,F(w)). Evaluating the Sylvester matrix for F,B at the column of powers of w gives zero modulo g; the adjugate and the first coordinate 1 imply g divides the nonzero resultant, with no primality assumption. For each root alpha of B, |alpha|=(C/A)^(1/r), so
    |F(alpha)| <= 2^h max(1,(C/A)^(d/r)).
The product formula gives
    0 < |Res(F,B)| <= max(A,C)^d 2^(rh)
                    <= 2^(2Nd+rh).
Consequently
    g <= 2^(2Nd+mh/(N+1)).
This is an upper bound on actual cancellation, not an approximation to it. The constant monic case F=1 has g=1.

If dh<=m/16, choose N=floor(m/(8d)). Then 2<=N<m, 2Nd<=m/4 and mh/(N+1)<8dh<=m/2. Thus g<2^(3m/4). Under the extra separation hypothesis in §3, R>2^m, hence D(F)>2^(m/4). For example, a monic unit-coefficient mask of degree d with d ceil(log2(d+1))<=m/16 is excluded as an integer lift. This covers an arbitrary coefficient layout within that degree bound, not just a small number of signed transitions.

For any product P=FG, integer membership R|P(w) implies R/gcd(R,F(w)) divides G(w), by division of the integer congruence by the gcd. Also gcd(R,F(w)G(w))<=gcd(R,F(w))*gcd(R,G(w)), by prime valuations. This is the precise factor-peeling rule; no factor is assumed invertible.

## 3. A separate Mahler-measure bound

In addition to §1 assume j=floor(log2 m)>=18 and Lambda=k ln2-m ln3>(2m)^(-14). Then
    R=3^m(exp(Lambda)-1)>3^m/(2m)^14>2^(79m/50).
Indeed 3^12>2^19 and 19/12-79/50=1/300. The bound 4200(j+2)<2^j holds at j=18 and persists by induction, while log2(2m)<j+2. These are explicit hypotheses; we do not derive the external separation theorem or identify any exceptional clock.

For monic F of degree d define its Mahler measure M(F)=product_alpha max(1,|alpha|), including multiplicity; for F=1 use M=1. Take B2=2X^b-3. At every root alpha of F,
    |2 alpha^b-3| <=5 max(1,|alpha|)^b.
Therefore |Res(F,B2)|<=5^d M(F)^b, and the same noncommon-root and composite-gcd argument applies. If d<=109m/250 and M(F)<=31/16, then b<=117m/200 and
    log2 |Res(F,B2)| < [(109/250)(7/3)+(117/200)(23/24)]m
                       = (37871/24000)m,
using 5^3<2^7 and 31^24<2^119. Thus
    D(F)>2^(49m/24000).
F=1 also satisfies the conclusion directly. In particular, all cyclotomic products of eligible degree qualify, even with dense support, because their measure is exactly 1. The criterion also covers arbitrary products of cyclotomic factors and at most two factors p(X^L), p(X)=1-X+X^3: p has a single outside root of magnitude theta<4/3 (theta^3-theta-1=0), the two other roots have modulus theta^(-1/2), and M(p(X^L))=theta. The product measure is then <16/9<31/16. The root facts also follow directly from the discriminant -23 and the product of roots -1. No factorization assumption is needed for the main Mahler-measure criterion.

## 4. Consequence for the G096 counterfamily

Use the G096 construction at j>=32768:
    F=P_n=product_(i=0)^(1023) p(X^(4^i)),
    M=4^1024=2^2048,
    P=F H(X^M),
where H is the arbitrary monic binary-mask boundary polynomial in that construction. Here deg F=M-1 and ||F||_1=3^1024<2^2048. With N=2^4096 in §2,
    2N(M-1)+2048m/(N+1)<m/M.
For the first term use 2N(M-1)<2^6145<m/(2M) at the floor; for the second, 2048/(N+1)<1/(2M). Hence gcd(R,F(w))<2^(m/M). This proves that the very factor that generated the bounded single-binomial obstruction in G096 cannot itself account for substantial full-modulus cancellation once longer returns are allowed. It does NOT prove a small resultant for the complete arbitrary product P.

Suppose additionally M(H)<=31/16. Since M(H(X^M))=M(H) (each nonzero root has M preimages of equal modulus), and deg H(X^M)<=deg P<=beta*m<109m/250, §3 bounds gcd(R,H(w^M))<2^(37871m/24000). Combine the factor-peeling inequality and R lower bound:
    D(P)>2^[(49/24000-1/M)m]>2^(m/500),
since M>24000. Thus the entire subfamily with low-measure residual H, including cyclotomic H, cannot realize an integer cycle. Any potential integer lift in the full G096 family requires the residual H to have measure >31/16 and cancel a divisor exceeding 2^[(79/50-1/M)m]. This is necessary, not sufficient. It leaves arbitrary large-measure residual masks unresolved.

## 5. Reproduction and review scope

Run node audit.cjs and node audit_mahler.cjs. Exact local output is in audit.json and audit_mahler.json. The first audit checks circular return selection and modular binding, Sylvester determinants, composite gcd divisibility, product peeling, and intentional zero-resultant nonmonic controls on toy clocks. The second independently implements determinants and tests products with known analytic Mahler measure and dense unit-circle polynomials; it also checks the exact scalar comparisons. These are GPT-generated local finite controls, not third-party review or native falsIF.ai execution. Astronomical polynomials are not expanded, and the conditional physical statement follows from the mathematical argument, not extrapolation from toy clocks.

References: [G095, physical denominator and folded resultant](https://github.com/zpsparks2026/optimizationproblems/tree/1bf565188b7347365c73d980dfeb1f62fb366e10/research-artifacts/falsifai-collatz-g095), [G096, bounded-return obstruction](https://github.com/zpsparks2026/optimizationproblems/tree/3430492ec7cabfb9524b3e1d45c20de5acdbd48d/research-artifacts/falsifai-collatz-g096), J. C. Lagarias, The set of rational cycles for the 3x+1 problem, Acta Arithmetica 56 (1990), and the Woods-directed preprint [aiXiv:2612.00005v1](https://aixiv.online/abs/2612.00005) (reported span bound, not independently qualified). Resultant product formula, Mahler measure, circular pigeonhole and algebraic integer arguments are standard mathematics. No novelty or priority claim or third-party data redistribution. No comparable Feng Collatz amplitude submission identified in targeted search; not proof of absence. The upstream catalogue currently has no matched Collatz amplitude slot; G060 independent 167/50 and G064/G065 external-dependent candidates remain distinct. Neither exceptional period has been universally excluded; no new amplitude endpoint. Divergent orbits, 3x-1, 5x+1 untouched. Independent native admission and actual full-project validation remain necessary; this is a conventional scoped note with no record increment.
