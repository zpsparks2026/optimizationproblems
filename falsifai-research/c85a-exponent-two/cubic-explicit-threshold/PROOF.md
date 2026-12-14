# Explicit finite-error threshold for the cubic commutator construction

Zach Sparks (falsIF.ai), December 13, 2026; derivation and exact arithmetic with GPT-6.2. Provisional conventional analytical companion, not a new catalogue exponent or an asterisk-clearing request. No new full native evaluation, external review, kernel certification or Governor release.

## Statement and dependencies

Let H be any infinite-dimensional complex Hilbert space, or let A0 be a nonzero unital properly infinite complex C*-algebra. For the norm-product infimum m in the respective algebra and every 0 < epsilon <= exp(-250000), write L=ln(1/epsilon). Then
    m(epsilon) <= (54999/500) L^2 = 109.998 L^2 < 110 L^2.
This is an explicit uniform subrange of the previously published cubic asymptotic bound, not a replacement for the all-epsilon C030 bound. It makes the quantifiers constructive and uses the same rational witnesses, including in the two-size unital transfer. The threshold is deliberately conservative and not claimed optimal.

Use the already public cubic proof [VARIABLE_SLOPE.md](https://github.com/zpsparks2026/optimizationproblems/blob/7672427f5efc2b0ab7f9063faf11e5415c5137cb/falsifai-research/c85a-exponent-two/VARIABLE_SLOPE.md), Sections 1–4, and the finite coefficient recurrence [PROOF.md](https://github.com/zpsparks2026/optimizationproblems/blob/539bc83fb978301163d69e03738a56fbb082d4d9/falsifai-research/c85a-exponent-two/cubic-finite-witness/PROOF.md). The current conventional review checked the actual strict ball estimate, discrete polynomial coefficient transfer and operator-norm hypotheses; this note inherits those lemmas, rather than asserting a separate independent native proof. The original C030 public analytical argument is at pinned commit 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9 and is unchanged. Its contraction constant is 8*130/4096 < 1, not the visually concatenated 8130/4096 that can appear in flattened renderings.

## 1. Explicit residual

The cubic proof gives for each integer j >= 100000:
    ||X_j|| <= 1+C/j,
    ||D_j|| <= A j^2+B j,
    ||[D_j,X_j]-I|| <= 21j q^(-(j-1))/d_2(j) + 2Mj q/(q-1) 2^(-(2j+20)),
where q=23/8, M=197/25, K=352/25, C=M/[K(q-1)]=197/660, B=1+Mq^2/(q-1)=107213/3000, A=Kq(3044/1000)=385066/3125 (the radical sqrt(q^2+1) is smaller than 3044/1000). The signed integral and suffix certificate give log d_2(j)>=jG-2, beta=log q+G>beta0=2117/2000, and beta<log 4.

The first term is at most 21 e^2 q j exp(-beta0 j). The second is at most [2Mq/(q-1)2^-20] j exp(-beta0 j) because beta0<log 4. From 65/24<e<65/24+1/100<11/4 (exponential series tail) we have e^2<8 and e>8/3. The combined residual is therefore less than 500 j exp(-beta0 j); the rational inequality is checked exactly.

Take L0=250000, alpha=1/12500 and n=ceil((1+alpha)L/beta0). For j=n or n+1, j>=100000 and j/L <= gamma=(1+alpha)/beta0+2/L0=250022117/264625000<1. Also beta0 j>=(1+alpha)L. Since (8/3)^20>500 L0 and alpha L0=20, exp(alpha L0)>500L0. For L>=L0, exp(alpha(L-L0))>=1+alpha(L-L0)>=L/L0. Hence exp(alpha L)>500L, and both residuals are strictly below exp(-L)=epsilon. No asymptotic O-term or unspecified sufficiently-small qualification remains in this subrange.

## 2. Norm product and actual two-size transfer

For H, identify H^n unitarily with H. For A0 use the explicit unital isometric embedding of the direct sum of sizes n and n+1 in the pinned [WEIGHTED_RESIDUAL.md](https://github.com/zpsparks2026/optimizationproblems/blob/f68c98ced99f26dba14157008b1897fa706f9cd1/falsifai-research/c85a-exponent-two/WEIGHTED_RESIDUAL.md), Section 4. Both summands have the necessary orthogonal isometries relative to their units. The embedding preserves maximum norm and the unit, so the residual remains <=epsilon. Retain the rational witnesses without balancing by irrational scalar factors. Put m=n+1. The maximum D norm is bounded by A m^2+B m and the maximum X norm by 1+C/(m-1). This mixed product also upper-bounds the H witness. Expand exactly:
    (1+C/(m-1))(A m^2+B m)
      = A m^2+(B+AC)m+(AC+BC)(1+1/(m-1)).
Since m-1>=100000, the last two coefficients are bounded by 73 and 50 respectively (exact rational inequalities). Thus the product is at most A m^2+73 m+50, which divided by L^2 is at most
    A gamma^2 + 73 gamma/L0 + 50/L0^2
      = 24070943813814324814599/218832470703125000000
      < 54999/500 < 110.
The finite coefficient construction and unital corner substitution preserve its previously proved quadratic word-degree bound; no circuit size or runtime guarantee is asserted. This is a full finite-error transfer conditional only on the pinned, publicly stated conventional cubic lemmas, not a new improvement of the limiting constant. The sharper earlier limsup constant remains 492884480/4481689.

## Reproduction and status

Run node check.js (standard BigInt arithmetic, no dependencies). The exact rational endpoint inequalities establish the universal transfer; the extra mixed-product rows are supplementary checks, not the proof. Deliberately stronger endpoint 109.997 and weaker exponential lower bound 2^20 are rejected by this certificate. The original C030 nonlinear and cubic strict-ball arguments were separately reread at their pinned sources. No mathematical error identified; this is an AI analytical review, not external verification.

Catalogue checked December 13: established lower 1 and upper 4, starred Jacob 3 and Sparks 2; [PR #681](https://github.com/teorth/optimizationproblems/pull/681) merged December 11 08:57:06Z. This refinement adds no new catalogue record or NSF record count. Prior art and inherited lift: Tao (2019), Krishna–Johnson (2022), Bilich and Jacob, as credited in the pinned cubic proof and catalogue. No third-party code/data redistributed. Native priority remains independently admitted C048 strict comparator controls then original strict C039 five-target project; do not enlarge the priority job. No new native execution or receipt, independent admission, Governor release or formal kernel certification.
