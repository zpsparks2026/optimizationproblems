# Global regularity and exact panel guard bridge (14 December 2026)

Zach Sparks, falsIF.ai; GPT-6.2 mathematical derivation and exact integer replay. Scoped result, not a Grothendieck record or native receipt. Sources: G. Du's proof sections 2–4, pinned ed68015ea7e61bdfcbac35adeb7af9b971d92245 (PROOF.md blob 7eeebdd80127344c6d8cc9924dd94757cfaa9daa), physical profile blob 047483ec8440c8ce7e9f420874a43bdddf065df3 and tail blob 958268fddb917f442a15c5e589ab45ce04d1d169; Gu PR #815, proof d94d46aded5a78898a771ecf8aef09ceafa775fb. Original source files are not redistributed.

## 1. Global radial bound: no exceptional angles

Write P(z)=sum p_n z^n, with odd n, real rational p_n, and sum |p_n|=1. Let a=p_1>0, b=-p_3>0, phi=2theta, x=1+cos(phi). Factor P(e^{i theta})=e^{i theta} sum p_{2m+1}e^{im phi}. Set s_m=sgn(p_{2m+1}). The squared modulus has the exact identity
\[
\left(\sum |p_n|\right)^2-|P(e^{i\theta})|^2
=2\sum_{j<k}|p_jp_k|\,[1-\operatorname{sgn}(p_jp_k)\cos((j-k)\theta)].
\]
Every summand is nonnegative. Retaining the pair (1,3) gives 2ab x. A degree 2m+1 is frustrated if m>1 and s_m=-(-1)^m. For every real phi, the factorization of a power difference gives
\[
 |e^{im\phi}-(-1)^m|\le m|e^{i\phi}+1|,
\quad 1-(-1)^m\cos(m\phi)\le m^2x.
\]
Thus the pair with degree 1 gives at least 2a w_m(2-m^2x) for any weight 0<=w_m<=|p_{2m+1}| (when the displayed lower bound is negative the original pair is still nonnegative). Summing distinct such pairs and using sum m^2 w_m<=b proves
\[
 |P(e^{i\theta})|^2\le 1-4a\sum_m w_m
\]
for ALL theta. The pinned profile has 38 frustrated weights meeting the budget, their exact sum 40483885000000000000000000/10^30, weighted cost=9841474324000000000000000000/10^30. Exact loss 146655526417349889680000000000000000000000000000000000000/10^60. The rational radius R=999926669548113738133476731017/10^30 is strictly greater than the square root of that upper bound and strictly less than 1. The global result also holds on the closed disk by the maximum modulus principle. It is not a numerical grid estimate.

## 2. Exact local channel-domain coverage

On each original closed panel of [0,pi/2], use midpoint theta_c and half width h=pi/(4*2048). The factored polynomial F(theta)=e^{-i theta}P(e^{i theta}) has |F'|<=L=sum (n-1)|p_n|=0.19011443427; |(P(e^{i theta}))'|<=L+1. Enclose sine/cosine at theta_c using alternating Taylor sums with a next-term remainder and pi by an alternating Machin identity. Evaluate the factored polynomial by outward fixed-point complex interval multiplication at denominator 10^30. If U,V bound the absolute real and imaginary parts of F(theta_c), then U^2+V^2<(r-Lh)^2 with r-Lh>0 implies |P|<r throughout the panel. For the density-only panels, |Re P|<=|Re P(theta_c)|+(L+1)h and |Re Q|<=|cos(theta_c)|+h. The closed-panel guards are strict.

The initial exact replay passed 1695 of 1696 prescribed radial guards and all 352 density-only guards. The remaining parent index 70 has r=406/500: its single midpoint/Lipschitz enclosure was too broad, not a counterexample. Two equally sized children independently verified with 48-term Machin and 16-term sine/cosine series cover the original closed parent, at the same r. Therefore all 1696 radial and 352 density-only parent guards pass. No derivative or moment enclosure was computed here. A one-unit radial reduction and three malformed weight certificates were rejected. The first trial of the guard code used an unnecessarily narrow pi sanity interval and failed; relaxed to a provable loose sanity check while retaining outward pi enclosure. A first repair trial had a JavaScript default string/BigInt mismatch for zero; fixed before results. Files GUARDS.json and REPAIR.json give exact results. Run guards.mjs and then repair.mjs with the original pinned checkout. guards.mjs intentionally returns nonzero for the single coarse guard; the repair is mandatory.

## 3. Universal fourth-derivative and Parseval seam

This removes a possible circular use of Parseval: mere absolute summability of the original coefficients does not itself give fourth angular differentiability.

Let H(a,b)=sum_{n,m} h_{n,m}^2 a^n b^{|m|} be the Hermite expansion of Du's actual bounded odd rounding f. Here m is a four-coordinate multi-index, h_{n,m} are real orthonormal Hermite coefficients, sum h^2=1. Choose r strictly between R and 1. For each p,q>=0 with p+q<=4 define
\[
 S_{pq}=\sum_{n>=p,\ |m|>=q}(n)_p r^{n-p} (|m|)_q h_{n,m}^2.
\]
For q=0, this is finite because sup_{n>=p}(n)_p r^{n-p}<infinity and sum h^2=1. For q>=1, set g_n(X)=E_Y[f(Y,X)h_n(Y)]=c_n(U(b(X))). Gaussian integration by parts and Hermite completeness give
\[
 \sum_m (|m|)_q h_{n,m}^2
 =\sum_{|\alpha|=q}\frac{q!}{\alpha!}\|\partial^\alpha g_n\|_{L^2(\gamma_4)}^2.
\]
To justify this, for each derivative use integration by parts against each Hermite basis element; the derivative coefficients are the shifted original coefficients times square roots of falling factorials. The g_n are smooth and their positive-order derivatives have Gaussian L2 integrability: derivatives of c_n(u) of positive order are Gaussian densities times polynomials, and all positive-order derivatives of the finite sine-plus-linear profiles B and U are globally bounded. Boundary terms vanish under Gaussian density; finite Parseval plus completeness gives the equality.

Each derivative is a finite sum over k=1..q of c_n^{(k)}(U(b(X))) F_{alpha,k}(X), with globally bounded F_{alpha,k}, by the multivariate chain rule. Tonelli applies to the squares in S_pq. The n-sum of these squares is a quadratic form in F, with matrix K_{p;k,l}(r,u)=sum_{n>=p}(n)_p r^{n-p}c_n^{(k)}(u)c_n^{(l)}(u). Du Lemma 3 identifies this with derivatives of the real Mehler density; for fixed 0<r<1 every entry is a finite polynomial in u times exp(-u^2/(1+r)) and a finite constant. Hence its entries are uniformly bounded on real u. The finite vector F is uniformly bounded, proving S_pq<infinity. This argument uses the actual profile structure and the ordinary Mehler identity, not the stored Loewner numbers or numerical envelope validity.

On |a|<=R<r and |b|<=1, each partial term of order (p,q) is dominated by the corresponding summand in S_pq (zero when falling factorial vanishes, and exponent zero interpreted as 1). Substituting a=P(e^{i theta}), b=-e^{i theta}, all derivatives of these finite polynomials in theta up to order 4 are bounded. Repeated chain rule gives uniform absolute convergence of the termwise angular derivatives through order 4 by the Weierstrass M-test. Thus D(e^{i theta})=(pi/2)H(P(e^{i theta}),-e^{i theta}) is a genuinely globally C^4 periodic function, including theta=0,pi/2 and quadrant seams. No patching assumptions about endpoint distributions or derivative jumps. The same argument works for any fixed finite order, using the corresponding finite Mehler derivatives and smooth profiles; only order 4 used here.

The original coefficient series converges uniformly by l1 contraction of P and Q and sum h^2=1. It identifies the Fourier coefficients of D with D_k for nonnegative k and zero for negative k. Four integrations by parts (periodicity removes every boundary term) identify the fourth angular derivative coefficients with (ik)^4 D_k. Parseval for the continuous derivative therefore gives sum k^8 |D_k|^2=(1/(2pi)) integral_0^{2pi}|D^{(4)}(e^{i theta})|^2 dtheta. Oddness and real coefficients give equality of the four quadrant integrals: D(theta+pi)=-D(theta), D(-theta)=conj D(theta), likewise after four derivatives. This establishes the precise RMS-to-tail transfer with no assumption of derivative Fourier convergence before the proof. If true derivative upper bounds U_j are obtained for the original panels, the equal-length aggregate is (1/2048)sum U_j^2. Gu's midpoint cutoff gives tail <= C4/sqrt(14*1604^7). The *numerical magnitudes* U_j are still unverified here; passing domain guards is not a derivative replay.

For the renewal, the normalized convention must be explicit: D and R are pi/2 times expected sign products, while C is an ordinary joint-continuation probability; L=arcsin(rt) has that same pi/2 normalization. The earlier note used this convention in its final inequality but did not state it explicitly in the definition of L. No change to numerical formulas.

## 4. A-eligibility and exact comparator correction

Catalogue on December 14 still 1.773* / 1.77966891*. Gu #815 is open/unmerged, printed 1.77966856; coordinator issue #187 comment 7711091083 gives exact same-scope expression endpoint approximately 1.779668558033519. The fallback 1.7796685599 only beats the rounded printed value, not Gu's effective expression, and is not a competitive A target. The fixed parent target 1.7796685552 and tight 1.7796685465 still beat that expression conditionally. The earlier lower and P161 candidates remain historical, overtaken.

Neither competitive target is A-ready: actual source-bound fresh physical head and E_head/102 integral moments/890 Loewner envelopes/aggregate derivative enclosure are not present. Gu's pinned source directory lists only proof and verifier code, no raw head or tail logs. The independent local guard replay does not fill those premises. No FLINT or MPFR headers locally, no newly admitted native executor, no new dispatch or spend. Existing worker reservations preserved. Exact current next action remains recover actual source-matched evidence or run independently admitted direct RMS parent cap 827197 plus fresh head, with a separate exact fresh-interval closure if necessary. Tight cap 824529 after parent closure as feasible. Do not redo P161 pair replay/70 energies or old graph solves.
