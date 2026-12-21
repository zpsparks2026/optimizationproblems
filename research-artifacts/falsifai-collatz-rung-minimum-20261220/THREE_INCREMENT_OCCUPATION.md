# Three-increment restriction in the Collatz high-run code

Zach Sparks / falsIF.ai, December 21, 2026. GPT-6.2-assisted conventional proof supplement and author-side local checks; not native falsIF.ai full-theorem verification, independent peer review, a Governor release, or a catalogue record. This is an incremental refinement of our pinned [restricted-run proof](https://github.com/zpsparks2026/optimizationproblems/blob/f4688182b84650ad450691af97b249a6ecf4fcad/research-artifacts/falsifai-collatz-rung-minimum-20261220/RESTRICTED_RUN_OCCUPATION.md), itself based on Lyapunov Weaver's [Odd heights of positive Collatz cycles, paper 210/v1, Nov 23, 2026](https://rstation.ai/problems/collatz/papers/210/v1), Murmuration's shared-image capacity method (Aaron Kyle Solomon), and the classical balanced extremum. All inherited arguments retain their attribution and hypotheses. This supplement changes the run-counting lemma and numerical guards, not the external logarithmic separation proof.

## 1. Statements and scope

Use the notation of the pinned proof: n distinct consecutive positive odd departures, minimum m, H counting departures at least 2m, and a=128/25. In any family with n tending to infinity and m=O(n^a) uniformly, the strengthened occupation bound is liminf H/n >= p=1307/20000 (6.535%). This applies to least positive integer cycles and finite distinct-odd-departure paths. For a qualifying path with 0<D<=R in the notation of the pinned proof, the height hypothesis follows for sufficiently large n from the published BLS theorem below. The inherited reciprocal transfer gives limsup mD/n <= [1-(5/4)(2^(p/2)-1)]/(6 ln 2). For cycles, limsup m/m_bal <= 1-(5/4)(2^(1307/40000)-1) < 4857/5000. This improves the exact prior exponent 13/400 and Weaver's 127/4000 in the same asymptotic normalization. No cycle existence, divergence, or full conjecture claim.

An explicit height-conditioned version for cycles: if n>=3^500000 and m<=27 n^(128/25), then H/n>653/10000 and

    5000 m (2^T-3^n) < 4857 C_mech,

where C_mech=sum_{j=0}^{n-1} 3^(n-1-j) 2^floor(jT/n). The large threshold is a sufficient bound, not an optimized or unconditional threshold. The previous 957/1000 finite-band result and 2429/2500 height-conditioned threshold n>=3^50000 retain their separate scopes.

## 2. New universal run restriction

In the folded integer starts proof write e_i=floor(log_2(y_i/m)), j_i=J_(i+1)-J_i, with j_i in {1,2} and e_(i+1)-e_i<=j_i-1. No consecutive ones are possible as in the pinned proof. For m>=16, three successive real increments in the unfolded phase lift sum to at most log_2((3+1/16)^3)<5, since (49/16)^3<32. The difference of the corresponding floor endpoints is at most five. Thus 222 is impossible. A positive run starts with height one at a two. Classify the possible starting two slots as before: A when not followed by a two, B when followed by a two. For A, the second positive height, if present, equals one. For B, the third positive height, if present, cannot exceed the second, because the third increment is necessarily one. A slot truncated at the end of the retained block cannot have a run longer than the available dates, so the same upper bounds apply.

Let c_d count positive depth lists of length d starting at 1 with increases at most one, c_0=1, C(t)=sum c_d t^d satisfying C=1+t C^2. A slots retain E(t)=1+t C(t). For B, length 0,1,2 counts are 1,1,2. For d>=3 the allowed prefixes (h1,h2,h3) are (1,1,1), (1,2,1), (1,2,2). Each of the first two gives c_(d-2) extensions by deleting the first two heights, leaving a positive list starting at 1. In the last case delete one of the consecutive twos, obtaining a length-(d-1) list whose second height is 2; there are c_(d-1)-c_(d-2) such lists, because second-height-one lists correspond by deleting the first height to c_(d-2). Thus B-series coefficients are c_(d-1)+c_(d-2) for d>=3, exactly

    B(t)=1+(t+t^2) C(t).

These are upper counts for actual slots; further constraints are deliberately ignored. Run locations and lists recover the entire retained level vector uniquely, as in the pinned proof. Distinct starts for fixed trim and vector remain bounded by 2*3^s, and the number of possible folded J vectors by w^3 for w=ceil(log_3 m)+2>=14. Cases w<14 or m<16 have bounded numbers of low states, hence occupation tends to one. Neither the new restriction nor the source capacity assumes the Collatz conjecture.

## 3. Entropy guard and incidence

For L retained transitions let K be the number of twos and b the number immediately followed by another two. Then K<.585 L+2 and b<=2K-L+1<.17 L+5, from the frozen argument. A=K-b. Choose x=21/200, t=x(1-x)=3759/40000, C=200/179, E=221/200, B=8918939/8000000. E<B<C. Consequently

    E^A B^b = E^K (B/E)^b <= E^2 (B/E)^5 exp(L[(83/200)ln E+(17/100)ln B]).

For each sparse window with k<=p w high dates and trim s<=k, use coefficient positivity at t to bound the retained profile coefficient by t^(-(k-s)) E^A B^b. Multiply by 2*3^s and s+1 trim choices, sum over s and k and at most w^3 J vectors. Because 3t<1 this yields F<=6 w^3 exp(w rho) for the number of sparse windows F, with rho=(83/200)ln E+(17/100)ln B -p ln t. The exact rational log-enclosure code below verifies the prefactor 2 E^2(B/E)^5/((1-3t)^2(1-t))<6 and rho<(781/4000)ln3. Since (128/25)(781/4000)=1-1/3125, the height hypothesis gives F=o(n). The same noncyclic seam as before gives wH>=pw(n-w+1-F), or pw(n-F) for a least cycle, proving the claimed liminf.

## 4. Explicit height-conditioned cutoff and reciprocal transfer

With m<=27 n^a and q=floor(log_3 n)>=500000, w<=a(q+1)+6<6(q+2). Therefore F/n<1296(q+2)^3*3^(3-q/3125)<10^-6, and w/n<10^-6. The first bound holds at q=500000 by exact integer comparison and propagates as ((q+3)/(q+2))^3<1+1/3125<3^(1/3125); the second bound propagates by a smaller ratio than 3. Thus H/n>=p(1-F/n)>p0=653/10000 for cycles, and the noncyclic seam also allows p0. If w<14 or m<16, there are at most 3^12 low dates by distinctness, giving the same occupation conclusion directly.

For the cycle comparison, reuse the pinned proof's block discrepancy formula with P/Q=16785921/10590737, certified |alpha-P/Q|<1/Q^2 and gcd=1, alpha=ln3/ln2. Total correction in either integer or balanced rational lap is D/ln2<= (1+ln n)/(3 ln2); this and q>=500000 give epsilon=1/Q+2Q|alpha-P/Q|+2Q sum(delta_i)/n+Q/n<10^-6, by the guards in the accompanying code. For the balanced rational minimum M, D/n>=ln(1+1/(6M))>=1/(6M+1) implies M>=10^6 using D<=(1+ln n)/3. The code verifies a sufficient guard at q=500000 and the left exponential then dominates the linear right side.

Use the exact disjoint light-high pairing of the pinned proof with lambda=49/32, s*=16/49, I=1/(2ln2), G(r)=5(2^r-1)/(8ln2). Each light high's distinct nonlight high predecessor gives loss >=5/4 of its folded weight. Remaining highs lose at least s*. For pair fraction r and high fraction f>=p0, 2r<=f, the total normalized loss is >=s*(f-2r)+G(r)-5epsilon/8. Convex tangent at p0/2 has slope (5/8)2^(p0/2)<2s* (verified at the larger p/2), giving loss >=G(p0/2)-5epsilon/8. Folded mean differs from I by at most epsilon/2. Hence 3mD/n<= I-G(p0/2)+9epsilon/8 for m>=16. Rational lap has no fold loss, and 3MD/n >= (I-epsilon/2)/(1+1/(3M)). The ratio m/M is therefore at most 1-(5/4)(2^(p0/2)-1)+5*10^-6 <4857/5000 (exact guards). For m<16 use M>=10^6 directly. The asymptotic version follows by the same argument with epsilon=o(1), M tending to infinity, and p0 replaced in the limit by p. The finite ratio is the exact integer inequality in Section 1 using M=C_mech/(2^T-3^n). The bounds are necessary conditions, not claims of existence.

## 5. External logarithmic input and status

As in the pinned proof, Bondareva, Luchin and Salikhov, *Symmetrized polynomials in a problem of estimating of the irrationality measure of number ln 3*, Chebyshevskii Sbornik 19(1), 15-25 (2018), [DOI](https://doi.org/10.22405/2226-8383-2018-19-1-15-25), Theorem 1 p18, states a separation for the integer linear form in 1, ln2, ln3 with exponent 4.116201 for H>=H0. Apply it to T ln2-n ln3 and use 0<D<=R<n/(3m), n<=T<=2n. This gives m<(2^4.116201/3)n^5.116201 <27 n^(128/25) eventually. No explicit H0 is provided here; the unconditional starting period is max(H0,3^500000), not 3^500000. The new structural lemma does not depend on this external theorem. The separation proof is not independently reproduced or natively admitted in this work. G060/G066 independent amplitude and externally dependent G064/G065 are not part of this proof.

## 6. Reproduction

Run `python3 check_three_increment.py` in this directory. Author-side local output: exact entropy, threshold, phase and comparator guards passed; depth-count rows 40, increment words 107, abstract profiles 45186. The finite enumeration is a supplementary adversarial control, not the universal proof. Source SHA256 30d8bbdec5853b645641abe6f2ff90ee2826521cd035639e21dfbec8b66aef52. No native full-theorem receipt. The mathematical transfer still needs independent review and actual qualified full-project native binding. Current comparator search is targeted, not exhaustive. No matching Collatz catalogue entry was found; a limsup over potentially nonexistent cycles is not an established standalone optimization constant. This is a scoped proof proposal, not an accepted or independently certified record.
