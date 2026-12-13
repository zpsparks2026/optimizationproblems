# G095 — folded-resultant rigidity and arbitrary-position rank differences

Zach Sparks · falsIF.ai · GPT-6.2-assisted conventional derivation and local exact audit · December 13, 2026

**Scoped conditional research note (v1.3 C), not a catalogue record, an all-period amplitude improvement, a proof of the Collatz conjecture, or native falsIF.ai certification.** This extends G094's denominator rigidity to sparse differences whose positions need not lie in a short interval, and to a paired-window compression. No qualifying clock or integer cycle is asserted to exist.

## 1. Hypotheses and exact transfer

Let m,k be positive coprime integers, j=floor(log2 m)>=32768, 198/125<=k/m<=317/200 (i.e. 1.584<=k/m<=1.585), and Lambda=k ln 2-m ln 3>(2m)^(-14). Set R=2^k-3^m, a=2m-k, b=k-m. Thus 83m/200<=a<=52m/125 and 73m/125<=b<=117m/200. Let w=2^u 3^v mod R with um+vk=1 (negative powers are units). R is positive, odd and prime to 3; w^m=2 and w^k=3 modulo R. Hence

    3 w^a = 4,    2 w^b = 3   (mod R).

The denominator function is D(F)=R/gcd(R,F(w)). For a G094/G085 physical rank mask e with e_0=0, e_i=0 for i>=b, put E=sum e_i X^i and P=1+(X-1)E. The common reduced denominator of its positive rational cycle is D(P). For clarity, the exact rank-zero transfer is obtained by solving 2^d_i y_rho(i)=3y_i+1+e_i with rho(i)=(i+a) mod m and d_i=(k+rho(i)-i)/m. The positive periodic solution at rank zero has numerator U=sum_{t=0}^{m-1} 3^(m-1-t)2^S_t(1+e_{rho^t(0)}) over R, where S_t is the accumulated base clock. The identity mS_t-kt=rho^t(0) gives U=3^(m-1)sum_i(1+e_i)w^i mod R. As (w-1)sum_{i=0}^{m-1}w^i=1, multiplying the numerator by the unit w-1 gives P(w) times a unit. The physical odd states x_i=y_i/2^e_i have actual positive valuations d_i+e_rho(i)-e_i and the same denominator: e_i=1 implies d_i=2 and y_i=2 mod 4 in the odd-denominator rational ring. For two masks the rank-zero difference has denominator D(E1-E2), since the base contributions cancel. That denominator divides the lcm of their two individual denominators. A monomial factor X^r can be removed because w is a unit. The positivity, primitive period and physical valuation transfer are exactly the construction in [G094](https://github.com/zpsparks2026/optimizationproblems/tree/2433124e38131195438ca050496276238d2008bf/research-artifacts/falsifai-collatz-g094).

We will use the sharper scalar bound R>2^(1583m/1000): R=3^m(exp(Lambda)-1)>3^m/(2m)^14, 3^125>2^198, and 14000(j+2)<2^j for j>=32768 (base check and monotonicity of 2^j/(j+2)). Thus 14(j+2)<m/1000. These hypotheses are explicit; no imported stronger separation bound or finite clock classification is asserted here.

## 2. A general folded spectral bound (A)

Let F=sum f_i X^i be any nonzero integer polynomial with unit constant or unit leading coefficient and degree d<=109m/250. Missing coefficients are zero. Since d<2a, define h_r=f_r+(4/3)f_(r+a), for 0<=r<a. Define the rational energy upper enclosure

    W(F)=(65/64)^2 sum_{0<=r<=d-a} h_r^2
          +(16/9) sum_{0<=r<a, r>d-a} h_r^2.

Empty sums are zero. **If W(F)<=19, then D(F)>2^(m/200).**

Proof: B1=3X^a-4 has no common complex root with F. Indeed any root alpha satisfies alpha^a=4/3; neither that power nor its reciprocal is a rational integer. A unit leading coefficient makes alpha an algebraic integer; a unit constant makes alpha^(-1) an algebraic integer. Either contradicts the rational algebraic-integer property. Let g=gcd(R,F(w)). The Sylvester matrix times the evaluation column at w is zero modulo g; the first coordinate of that column is 1, so the adjugate identity yields g | Res(F,B1), even for composite g. For d=0 the same conclusion is immediate from F=+/-1.

Let rho=(4/3)^(1/a). The a roots of B1 are rho times the a-th roots of unity. On these roots F reduces to sum_r h_r X^r. Orthogonality of roots of unity gives the exact Parseval mean of |F|^2 as sum h_r^2 rho^(2r). If r<=d-a then r/a<=1/19, since 109/250-83/200 < (83/200)/19. Hence rho^r<65/64 from 3*65^19>4*64^19. For other r, rho^r<=4/3. The mean is <=W(F). The product formula for the resultant and arithmetic-geometric mean applied to |F|^2 give

    0<|Res(F,B1)|<=3^d W(F)^(a/2).

As 19^4<2^17 and 3^100<2^159, its base-two logarithm is < m[(109/250)(159/100)+(52/125)(17/8)] =1.57724 m < (1583/1000-1/200)m. Combine with the strict R lower bound and g divisibility. This proves (A).

This is also a necessary condition for *any* physical mask with deg P<=109m/250, not just periodic masks: for every integer Q of unit constant such that deg(QP)<=109m/250, an integer lift requires W(QP)>19. Indeed if R|P(w), then R|Q(w)P(w), contrary to (A). More generally D(QP)<=D(P). No assertion that such a low-energy filter exists for arbitrary integer masks.

For signed unit coefficients f_i in {-1,0,1}, let s be the number of single occupied folded residues, p_+ the number of pairs with equal sign, and p_- the number of pairs with opposite sign. Then

    W(F) <= (4225/2304)s+(207025/36864)p_+ +(4225/36864)p_-.

For pairs use the bound (65/64)^2 times (7/3)^2 or (1/3)^2 respectively. A singleton's weighted square is <=(65/48)^2, even if it is the upper coefficient. Consequently all configurations with at most 7 nonzero coefficients qualify. If q is the total count and p the count of pairs (irrespective of signs), (q,p)=(8,<=2), (9,<=1), (10,0) also qualify. The controls (8,3),(9,2),(10,1) exceed this particular unsigned upper budget, not counterexamples to the theorem. Opposite-sign aliases can permit many more terms.

## 3. Complementary no-alias bound (B)

Let F have coefficients in {-1,0,1}, |f_0|=1, degree d<b, and q nonzero coefficients. For B2=2X^b-3, its roots have radius sigma=(3/2)^(1/b). No alias occurs because d<b. The identical noncommon-root, gcd and Parseval argument gives

    0<|Res(F,B2)|<=2^d (1+(q-1)(3/2)^(2d/b))^(b/2).

In particular:
- If q<=5 and d<b, the energy is <=1+4*(9/4)=10; 10^3<2^10 gives log2|Res|<(8/3)b<=1.56m. Thus D(F)>2^(m/50).
- If q<=8 and d<=109m/250, then d/b<3/4; (3/2)^(3/2)<15/8. Energy <=113/8, and (113/8)^6<2^23. Hence log2|Res|<m[109/250+(117/200)(23/12)]=1.55725m. Again D(F)>2^(m/50).

These inequalities have direct physical consequences at every stipulated clock, independent of rational-cut periodicity:
1. Among all G085 admissible masks, any two distinct masks with individual common denominators <=2^(m/100) differ in at least SIX rank bits. Their difference polynomial after removing the first monomial has constant +/-1 and degree <b, and if there were <=5 differing bits its denominator would be >2^(m/50), whereas the product of the two denominators is <=2^(m/50).
2. Among masks whose nonzero ranks and right boundary fit within degree 109m/250, any two such small-denominator masks differ in at least NINE rank bits, using the same argument with q<=8. This includes any two integer lifts in the stated class. The changed ranks may be anywhere, unlike G094's contiguous short-window result.
3. A mask with deg P<=109m/250 and at most THREE one-runs is excluded as an integer lift. Indeed P has constant 1 and exactly two signed transitions per one-run (e_0=0 and the mask ends in zeros), so q<=7 in (B). Four runs with at most one folded pair are also excluded by (A). These are restrictions, not evidence that every physical mask has a bounded number of runs.

## 4. A separated-window compression (C)

Take F with coefficients in {-1,0,1}, support in [0,h] union [a,a+h], 0<=h<=21m/1000, and f_a=-f_0 with |f_0|=1. Define G=sum_{r=0}^h (3f_r+4f_(a+r))X^r. It has unit constant, coefficients of magnitude <=7, degree <=h, and G(w)=3F(w) mod R; hence D(G)=D(F). Suppose the number N of nonzero coefficients of G is <=2^20. Then **D(F)>2^(m/10)**.

Proof: use the circular short-return argument of G094 with T=18. The T+1 distinct residues of kt mod m, 0<=t<=T, have a positive circular adjacent gap a'<=m/19. Subtraction provides integers 1<=t<=18 and 1<=S<=2t with a'=|mS-kt|. (The gap is less than m/2, so S is a nearest integer to kt/m.) The binomial B'=3^t X^a'-2^S or its reversed-coefficient version vanishes at w mod R; its coefficient Euclidean norm <=2^(2t+1)<=2^37. G has unit constant and so shares no root with B', by the same algebraic-integer argument. The Sylvester row Hadamard inequality gives

    log2 |Res(G,B')| <= a' log2 ||G||_2 + deg(G) log2 ||B'||_2
                    < (13/19+37*21/1000)m

because ||G||_2<=7 sqrt(N)<2^13. This upper exponent is <1583/1000-1/10. The constant case is immediate. Divisibility and R's lower bound yield (C). More generally the same estimate holds with arbitrary N, h and T<m whenever the corresponding explicit exponent is small enough; no claim of dense arbitrary-mask exclusion follows. A common rank monomial can be removed before applying this theorem.

## 5. Audit, limitations, and provenance

Run Python 3 (standard library only): python audit.py ; compare audit.log. Exact source SHA256 68b33b1a1fe8d353457588e930ef7495d6ebeedb58d27625b832e7146b743617; output SHA256 4afc3adc2b4789c3359e1c22af8d4880754b7840f094e68876be0286fb1066f2. The local run checks 286 B1 Sylvester-vs-quotient determinant and exact folded-orthogonality controls (including 120 physical rational reconstructions with 1,776 temporal transitions and 120 composite-gcd evaluations), 24 sign-alias controls, 168 independent B2 determinant controls, 240 separated-window folding controls, 3 shared-root countercontrols, and exact scalar inequalities/unsigned-budget boundary negatives. The controls use small toy clocks, not the theorem's astronomical threshold; the ordinary mathematical derivation, not extrapolation from testing, supplies the scoped statements. The orthogonality proof and exact algebraic-integer/resultant/physical transfer require independent substantive review.

Prior art: classical rational cycles (J. C. Lagarias, Acta Arithmetica 56, 1990), Woods-directed aiXiv:2612.00005v1 (https://aixiv.online/abs/2612.00005), G094's preceding resultant proof, and rStation paper 15 v2 (https://rstation.ai/problems/collatz/papers/15, Oct 27 2026; temporal dictionary cost, different scope). No priority claim. No redistributed third-party data. Current upstream catalogue README and guidelines were reviewed; no matched Collatz amplitude slot identified. G060 independent conventional candidate remains distinct from G064/G065 externally dependent lanes. The conditional ordinary amplitude 8.114940414 and two-residual cap are not strengthened. Neither residual period identified or excluded universally. No native admission, new native run, Governor release, catalogue submission, independent verification, or qualifying NSF record is claimed. Next high-value target is a proof that arbitrary surviving physical masks satisfy a useful global cancellation/compression restriction or independent admission of the frozen amplitude proof; the bounded-Hamming or sparse-window lemmas alone do not settle this. No inference to divergent integer orbits, 3x-1 or 5x+1.
