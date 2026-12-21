# Peak active-coordinate gate and exact signed terminal-polynomial subseries for C030

Zach Sparks (falsIF.ai); derivation and same-agent exact computation by GPT-6.2, 20 December 2026. Scoped analytical companion under amendment C, not a new catalogue/NSF record, independent verification, Lean proof or native/Governor release. Inherits [Tao 2019](https://arxiv.org/abs/1805.11131), [C030](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), [terminal law](https://github.com/zpsparks2026/optimizationproblems/tree/e56b6e14e005f6b48b2115e754f0ba374dd98fd1/falsifai-research/c85a-exponent-two/kms-first-wrap/), [mixed adjoints](https://github.com/zpsparks2026/optimizationproblems/tree/81b02f2ce76f0a8e27ec62661b93e5de00c87338/falsifai-research/c85a-exponent-two/kms-mixed-adjoints/), [quantitative envelope](https://github.com/zpsparks2026/optimizationproblems/tree/127436715c6118c390651a6273856d68f46578b0/falsifai-research/c85a-exponent-two/kms-quantitative-envelope/) and [quadratic sectors](https://github.com/zpsparks2026/optimizationproblems/tree/8af0ccacc4b62ac6324fbb27564516517258f8cc/falsifai-research/c85a-exponent-two/kms-quadratic-sectors/). No novelty assertion for the classical matrix, KMS, path or polynomial techniques.

## 1. Actual row rules and active coordinates

Fix n>=3, the actual C030 fixed point in its proved positive delta range, t=(sqrt(5)-1)/2, a_i=1/2+i/(4n), c_i=1-a_(i+1), c_n=0, and weights d_i as in C030. Missing terms are zero. The two exact rules are
    x_i v = v a_i x_i + u a_(i-1)x_(i-1) + s_i v
          + delta [i a_(i+1)x_(i+1) - c_i a_n x_(i+1)x_n],
    x_i u = v c_i x_(i+1) + u c_(i-1)x_i + s_i u
          + delta i c_(i+1)x_(i+2),
where s_n=n and other s_i=0. Call a coordinate active iff i<n, i.e. its weighted degree i-n is strictly negative. All delta-consumption terms have active input; neither terminal rule consumes a positive letter. The only operation that increases active count is terminal activation, the crossing term x_n v -> u a_(n-1)x_(n-1). A quadratic consumption can add one coordinate, but that added coordinate is terminal. Other crossings or consumptions preserve or decrease active count.

Use the pinned moment expansion with y_i=x_i/A_i, A_i=8n/d_i, and the positive-letter and adjoint ordering in the quantitative envelope. At a recursive boundary, after a complete crossing/consumption or KMS rotation and cancellation, count active coordinates in the resulting word. A path is peak-A admissible (integer A>=1) when the initial and every subsequent recursive boundary has at most A active coordinates. Intermediate partial crossings need not satisfy the cap. Weight each path by its exact scalar coefficient after removing all delta factors, including the terminal moment, with original quadratic sign -1. Define its absolute mass by replacing each quadratic sign by +1 before summation, not by taking absolute values after cancellation. Restricted path sums are auxiliary subseries, not moments of an independently constructed operator.

## 2. Peak-active theorem, all quadratic orders

For a neutral word in x_i,u,v,u*,v* (excluding x_i*) with l positive letters, j adjoints, charge k=l-j>=0, the total absolute normalized mass of all peak-A admissible paths satisfies
    mass_A(W) <= (prod_i A_i) (4/3)^j (18 n A)^k.
For k<0 all paths reaching a nonzero terminal value are impossible.

Proof: work in normalized y variables. As in the pinned envelope, the summed nonconsuming two-letter matrices, including terminal source deletion, have Euclidean norm <=1; a surviving crossing followed by KMS rotation has summed scalar mass <=||(t,t^2)||_2<3/4. The two-component consumption vector has norm <=9n/2. In a complete right-to-left crossing, the consumed positive can be consumed only at an *original* active coordinate of its crossed prefix: all already crossed coordinates are to its right and are not visited again, and every x_n input has zero consumption. Before reaching any one such original position, the summed surviving coefficient vector is a product of the nonnegative transfer matrices, hence norm <=1. Thus the total consumed mass, with the common delta removed, is <=(9n/2)A, independently of the number of terminal coordinates. Discarding paths that violate the cap at the next boundary only decreases absolute mass. This is a pathwise estimate, not an assertion that a nonlinear invariant operator ball with O(n) coefficients exists.

For positive-only words of l letters, fix the initial token budget (coordinate count plus positive count); it never increases under crossing, source deletion or consumption, so finitely many word states occur. The nonconsuming part at fixed l is a nonnegative substochastic matrix of row sum <=3/4, even after deleting disallowed boundaries. Its Neumann series converges, and by induction on l the entire absolute mass is finite. At l=0 neutrality permits only terminal coordinates; their normalized moments are <=1 by the pinned terminal law. For the finite supremum U_l over admissible states, U_l <=(3/4)U_l+(9n/2)A U_(l-1), hence U_l <=(18nA)^l. The same argument works for arbitrary interleavings using first-positive crossing, not just contiguous tuples.

If adjoints remain, use the adjacent adjoint/positive elimination of the pinned envelope. When rotation is required its multiplier is <=1 (rotate the prefix of nonnegative degree). A matching Cuntz cancellation has total coefficient <=1 and reduces l,j by one; consumption has total coefficient <=(9n/2)A and reduces l alone. Induct on l, using the preceding positive-only estimate. The two terms are bounded respectively by 3/4 and 1/4 of (4/3)^j(18nA)^k; the second is absent for k=0 because the resulting negative-charge paths vanish. Reinsert the original A_i factors. The signed peak-A contribution is bounded by the same absolute mass. This also proves absolute convergence of the full path expansion for fixed initial finite token budget by taking A that large; finite state and contraction justify splitting or regrouping paths.

For odd n=2k+1, let K be the original first-wrap coefficient and K_A its peak-A contribution from the two pinned moment terms:
    K=-w1 [t c1 delta^(-k) phi(x2 u^(k-1)v) + c2 delta^(-(k-1)) phi(x3 u^(k-1))].
Then |K_A| <= 16n(18nA)^k. If |K|^(1/(k+1)) >= n^(1+eta) along a sequence, for any fixed 0<theta<eta the entire peak-floor(n^theta) subseries is o(|K|) on that sequence. Thus polynomially superlinear trace-root growth must come from paths with a genuinely growing *simultaneous* active count, not merely many quadratic insertions or many terminal activation events. Starting with one coordinate, reaching more than A active coordinates requires at least A terminal activations AND at least A quadratic insertions. This is strictly a necessary mechanism, not proof that such growth happens, nor a universal norm obstruction.

There is also an exact deterministic ceiling on this peak for these first-wrap terms. With l remaining positive letters, active count a<=2l by neutrality, and a<=1+k-l by token count. Hence 3a<=2(k+1), so the unrestricted K equals the cap-floor(2(k+1)/3) value (the second term has one fewer positive initially and an at least as strong cap). This bound is not an asymptotic cancellation theorem.

## 3. Terminal-polynomial reduction: signed, no activation at any step

The terminal row gives exact operator identities
    x_n u = u f_u(x_n),   x_n v = v f_v(x_n)+u a_(n-1)x_(n-1),
    f_u(z)=n+z/4, f_v(z)=n+3z/4.
Induction gives, for r>=1,
    x_n^r v = v f_v(x_n)^r + u a_(n-1) sum_(h=0)^(r-1) f_u(x_n)^h x_(n-1) f_v(x_n)^(r-1-h).
No commutation with x_(n-1) is assumed. In the no-activation subseries the second term is omitted, and crossing a polynomial p(x_n) past either letter simply composes p with the corresponding affine f. Both f preserve I_n=[4n/3,4n], the support of the exact terminal moment law mu.

For either first-wrap term, excluding every terminal activation maintains the form y_i p(x_n) w (active coordinate first, terminal polynomial next, positive word last); the case i=n at degree zero is terminal. Cross the first positive through the terminal polynomial, then through y_i, then rotate any surviving letter to the end. The polynomial composition is nonexpansive for the sup norm on I_n. In a v consumption, combine linear and quadratic terms *before* taking an absolute bound: the exact signed polynomial factor is
    (A_(i+1)/A_i) [i a_(i+1) - c_i a_n z].
For z in I_n its absolute value is <=max(21n/16,3n sqrt(a_i c_i))<=3n/2, because both subtracted quantities are nonnegative, A_(i+1)/A_i=sqrt(a_i/c_i)<7/4, and sqrt(a_i c_i)<=1/2. The u consumption factor is <=3n/4 by the pinned normalized transfer identity. Thus each consumption costs at most (3n/2)||p||_(I_n); the surviving crossing/KMS coefficients sum to <=3/4, with polynomial sup norm not increased. For fixed initial l and polynomial degree, the total degree in p grows at most once per consumption; the preserving operator on the finite family of polynomial spaces with sup norm has norm <=3/4. At l=0 terminal evaluation is integral of the polynomial (including y_n=z/(8n)) against mu, so is <=||p||_(I_n). Induct using the convergent preserving resolvent: the signed no-activation functional on y_i p(x_n)w has absolute value <=(6n)^l||p||_(I_n) after stripping delta^l. This uses genuine signed linear-minus-quadratic cancellation over the entire terminal interval, not a positivity assumption about x_n or a bound on ||p(x_n)||.

Consequently |K_no_activation|<=16n(6n)^k, across *all* quadratic orders in that restricted subseries. This does not bound all peak-1 paths (which can activate and subsequently deactivate within a crossing or later), nor the original K. The peak theorem and no-activation theorem together isolate where genuinely high-dimensional signed cancellations would have to occur.

## 4. Exact reproduction and negative controls

Run node check.js (BigInt Q(sqrt(5)), no dependencies). Independent implementations of (a) capped contiguous-tuple recursion and (b) terminal-polynomial affine recursion solve exact finite row systems, with full signed and unsigned variants. Exact triples (a,b,d) mean (a+b sqrt(5))/d. The full-cap K values agree byte-for-byte as canonical field triples with the previous signed-sector results for n=3,5,7,9. Signed values (rounded for display only):
| n | no activation | peak 1 | peak 2 | full |
|---:|---:|---:|---:|---:|
|3|-0.3724575375|-0.3724575375|-0.3724575375|-0.3724575375|
|5|-0.3597162782|-0.3132892620|-0.2971853632|-0.2971853632|
|7|-0.6735623987|-0.4624083315|-0.3067586865|-0.3067586865|
|9|-1.5531699083|-0.9521854341|-0.3374225651|-0.3665380649|
|11|-4.4365440452|—|—|—|
|13|-15.0835464726|—|—|—|

230 systems, 1948 nonzero pivots, 1948 exact row residuals and 1948 preserving row-sum checks; 11 peak bounds, 11 monotonic unsigned-mass checks, six no-activation bounds and six rejected sign mutations. All are same-agent supplemental exact calculations; the general claims are the analytical proofs, not finite enumeration. An initial transient display conversion mishandled signed field triples; exact arithmetic and stored triples were unaffected. Correct display uses a 100-decimal integer square-root scaling and prior exact triples were independently re-compared. The full signed K is not monotone in cap (n=9 shows this explicitly); unsigned mass is monotone, and cannot be used as an actual spectral lower bound. No asymptotic conclusion drawn from the table.

## 5. Release and next obligation

C030 actual weighted right inverse, 32n ball, 1040/4096 nonlinear Lipschitz, norm/error transfer and arbitrary infinite-H identification reaudited; existing PR681 merged Dec 11 2026, catalogue 2* remains (established unstarred 4). Röhrig PR803 open, exponent-one via fixed K, not exact O(log); independent Dec14 24-module arbitrary-universe replay reported. Targeted Feng commutator query empty, not exhaustive. No new A-eligible same-scope universal record. Native primary C100/C039 full five-target and C048 controls, current independent source-specific admission, measured 26-import full-project host and included allowance remain unconfirmed; qualified S192 run 47455464991 both hosts success rechecked, no new workflow dispatch or receipt. No Governor release, spend or schedule change. Next: target high-peak active-coordinate paths using actual signed transfer or genuinely different operator geometry; the low-peak/activation sectors alone cannot account for any superlinear trace-root growth.
