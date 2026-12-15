# Signed cycle mixtures: exponential variation or collapsing common-shift radius

Zach Sparks (falsIF.ai), analytical derivation with GPT-6.2, December 15, 2026. Scoped research note, not a new universal commutator bound, catalogue record, independent validation, Lean certification, or native/Governor receipt. Credits: André Röhrig's cycle matching ([PR 803](https://github.com/teorth/optimizationproblems/pull/803)), Terence Tao's block transfer, and our [previous bounded-label obstruction](https://github.com/zpsparks2026/optimizationproblems/blob/97d1e20a83912df4e92144e18513372ee3211548/falsifai-research/c85a-exponent-two/residue-gap-barrier/GLOBAL.md). The earlier signed derivative gate was for single products; the present argument allows arbitrary complex signed mixtures, even when their poles cancel. No third-party source redistributed.

## Theorem

Let V be a nonempty label set in the complex disk |a|<=R, R=sup |a|>0, every label serving as a center. At each center a take a finite collection of cycles C with k_C>=K>=1 child labels b_(C,j) from V, different from a (no mutual distinctness or lower gap is needed here). Define, in a dimensionless common-shift variable t,

    F_C(t)=prod_(j=1..k_C) (a-b_(C,j))/((1+t)a-b_(C,j)),
    H_a(t)=sum_C w_C F_C(t),     sum_C w_C=1.

The weights may be arbitrary complex numbers. Suppose each H_a extends holomorphically to |t|<r and satisfies |H_a(t)|<=B there, with r>0 and B>=1 independent of a. Put W=sup_a sum_C |w_C| (allow W=infinity). Then

    W >= (1/2)(1+r/(2B+1))^(K/2).                         (1)

If every center and child is on the same circle |a|=R, the stronger bound is

    W >= (1/2)(1+r/[2(2B+1)])^K.                          (2)

Consequently fixed positive r and bounded B require exponential total variation in K. For subexponential W as K grows they are impossible; for W<=A K^p with fixed B, (1) forces r=O(log K/K). With fixed positive r and W bounded, B must grow at least linearly. These conclusions are about normalized common-shift mixtures of high-length cycles, NOT full differential normalizers or arbitrary operator constructions.

## Proof

For positive real t, expand squares exactly:

    |(1+t)a-b|^2 - (1+t)|a-b|^2
       = t[(1+t)|a|^2-|b|^2].

Choose t0=r/(2B+1), so 0<t0<r. Since R is a supremum and positive, there is a center with (1+t0)|a|^2>=R^2. Then every child in every cycle at that center obeys

    |(a-b)/((1+t0)a-b)| <= (1+t0)^(-1/2).

In particular none of these denominators vanishes at t0, irrespective of possible poles elsewhere or cancellation among them. Hence

    |H_a(t0)| <= sum_C |w_C| (1+t0)^(-k_C/2)
              <= W (1+t0)^(-K/2).

On the other hand H_a(0)=1. By Cauchy's coefficient estimate, for every m>=1 the m-th Taylor coefficient has magnitude <=B/r^m (take circles of radius increasing to r). Therefore

    |H_a(t0)-1| <= B t0/(r-t0)=1/2.

Combining the inequalities proves (1). No termwise analytic bound or lower bound on gaps is required: holomorphic extension is assumed only for the sum. For circle labels, the elementary identity Re(a/(a-b))=1/2 gives |1+t a/(a-b)|>=1+t/2, proving (2). Equivalently the latter estimate holds at any actual maximal-radius center against children of lesser or equal radius. Rearranging (1),

    r <= (2B+1)((2W)^(2/K)-1),
    B >= (r/((2W)^(2/K)-1)-1)/2.

Since exp(x)-1=O(x) as x tends to zero, the claimed asymptotic implications follow. All bounds are scale invariant in the label radius because the shift variable multiplies a. For an absolute shift disk of radius rho in the spectral variable, a uniform bound on that disk implies a dimensionless disk at least r=rho/R, by |a|<=R.

A useful mixed-length version does NOT assume k_C>=K: at an extremal center as above necessarily

    sum_C |w_C| (1+t0)^(-k_C/2) >= 1/2.

Thus, if the high-length contribution has total variation polynomial in K, a uniformly bounded analytic mixture must retain a nonnegligible short-cycle contribution or violate the other hypotheses. The proof also permits analytic numerator factors w_C(t) instead of constants if sum_C w_C(0)=1 and the total variation at t0 is controlled; no bound on individual rational summands on the whole disk is needed.

## First-derivative cancellation is a genuine escape from the earlier single-product gate

For the local center a=1, choose K distinct rational x_j=1+j/K for j=1,...,K, c_j=(1+i x_j)/2, and child b_j=1-1/c_j, which has modulus one and is distinct from 1. Use a second cycle with conjugate child labels. Their products F_+(t)=prod_j(1+t c_j)^(-1) and F_-(t)=prod_j(1+t conj(c_j))^(-1) have conjugate first derivatives at zero. Put T=sum_j x_j=(3K+1)/2 and

    w_+=(1+i K/T)/2,   w_-=(1-i K/T)/2.

Then w_++w_-=1, w_+ sum_j c_j+w_- sum_j conj(c_j)=0 exactly, so H'(0)=0 while |w_+|+|w_-|=sqrt(1+(K/T)^2)<=sqrt(2). This is a legitimate bounded-variation local cancellation with no repeated labels, so the old individual first-derivative lower bound cannot simply be applied to a signed mixture. Yet (2), applied at this one circle center, forces any fixed-radius uniform bound B to grow with K. For real t>0, |H(t)|<=sqrt(2)(1+t/2)^(-K), consistent with the exact cancellation at zero and the quantitative obstruction above.

## Scope and continuation

This rules out the next obvious repair of the common-shift resolvent barrier: bounded-total-variation signed cancellation across only long cycles, even with pole cancellation and no fixed minimum gap. It does not rule out non-common shifts at different vertices, derivative operators between edge factors, an essential role of short-cycle contributions, exponential numerator compensation whose actual operator norm stays controlled, a different normalization, or a different operator transfer. In particular it does not settle the general logarithmic endpoint. The existing strongest provisional upper estimate O(s(log s)^2/log log s), s=log_2(1/epsilon), remains unchanged. Historical C030 exponent two remains listed at 2*; prior public exponent-one PR 803 is open. No new catalogue submission or NSF record.

Earlier finite-block Sylvester and algebraic-pencil routes already proved the relevant fixed-dimension obstruction ([Sylvester](https://github.com/zpsparks2026/optimizationproblems/blob/9cbfeeef145706418404676034f282057c7b41e1/falsifai-research/c85a-exponent-two/sylvester-block-gate/FINDINGS.md), [algebraic-pencil](https://github.com/zpsparks2026/optimizationproblems/blob/479b52d56503b7bc256535fecd8fe45a51b30341/falsifai-research/c85a-exponent-two/algebraic-pencil-gate/NOTE.md)); a proposed duplicate determinant approach was therefore abandoned after intake. The new mixture result concerns growing-length cycles and is not that earlier determinant gate. Next pursue the full ordered differential walk with non-common shifts/derivative insertions and mixed lengths, or a genuinely nonalgebraic affine-pencil construction. Native C048 strict controls and C039 theorem certification remain independent priority.

Run node check.js (BigInt rational arithmetic). It verifies the square identity, extremal and circle inequalities, necessary failure without the extremality premise, exact complex derivative cancellation and its sign mutation, and the pointwise mixture decay envelope. The exact finite controls do not prove the complex analytic estimate or universal operator norm result; those are separately scoped above. Independent admission, execution and kernel review pending; no Governor release claimed.
