# Fixed-radius signed terminal transfer through the original activation value

Zach Sparks (falsIF.ai); GPT-6.2 derivation and same-agent exact arithmetic, December 20, 2026. Amendment C scoped analytical companion, not a catalogue bound, independent verification, kernel certification or native/Governor release. Inherits Tao's matrix template (arXiv:1805.11131), C030 at 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9, peak-active companion at 6dcc7a39506d8aa2080bb5222bf63a026ec9dda2, and Bernstein transfer at f08d99a14be5c93b9b6fbf500e1c79cbad1a3e08. No novelty assertion for classical coefficient norms or Cauchy estimates.

## 1. An analytic disk containing the actual system

Retain the prior positive-only neutral word alphabet, normalized coordinates y_i=x_i/A_i, A_i=8n/d_i, and z=(x_n-4n/3)/(8n/3). Thus y_n=1/6+z/3. The terminal rules are z u=u f(z), z v=v g(z)+theta u gamma y_(n-1), where f(z)=z/4, g(z)=(1+3z)/4, gamma=3 sqrt(a_(n-1)c_(n-1))<=3 sqrt(3)/4. The marker theta records activation paths only; an actual operator fixed point at arbitrary complex theta is neither required nor asserted. At theta=1 this is the original system.

Represent terminal gaps as polynomials in z using the weighted monomial coefficient norm sum_d |b_d| R^d. Give every active coordinate y_i (i<n) a weight W=1/6+R/3. On an ordered active skeleton, positive-letter word and tuple of terminal monomial degrees, weight the coefficient by W^(active count) R^(total degree). Sum absolute weighted coefficients over all states. This is a norm on a formal direct-sum representation, not a claim of a C*-norm or operator selfadjointness. Merging terminal gaps is submultiplicative, replacing y_n by its affine polynomial costs exactly W, and constants have weight one. We use R>=3.

For a *fixed input monomial* terminal gap z^d, a right-to-left crossing of a positive letter has a two-component majorant (letter order v,u)
    M_d = [[b^d, 0], [e_d, a^d]],
    a=1/4, b=3/4+1/(4R),
    e_d=|theta| gamma W/R sum_(h=0)^(d-1) a^h b^(d-1-h).
For d=0 take identity. This follows by exact noncommutative telescoping
    z^d v=v g(z)^d + theta u gamma sum_h f(z)^h y_(n-1) g(z)^(d-1-h).
All coefficient masses in the scalar affine factors are computed exactly at R, divided by R^d. No commuting y_(n-1) with z. A matrix M_d has Euclidean operator norm <=1 whenever
    e_d^2 <= (1-a^(2d))(1-b^(2d)).
Indeed the determinant of I-M_d^*M_d is the right side minus e_d^2, and its bottom diagonal is positive for d>=1. This is a scalar majorant condition, not an assertion of a norm for the original operators.

For d=1 use S_1=1. For all d>=2 use S_d<=a+b: S_2=a+b and S_(d+1)=b S_d+a^d, with b(a+b)+a^2<=a+b for the three parameter pairs below. The RHS determinant threshold increases with d, so it suffices to check d=1,2:
    Q = theta_max^2 (27/16)(W/R)^2
    Q <= (1-a^2)(1-b^2)
    Q(a+b)^2 <= (1-a^4)(1-b^4).
The following rational triples satisfy these inequalities strictly:
    R=3, W=7/6, theta_max=21/20;
    R=4, W=3/2, theta_max=9/8;
    R=8, W=17/6, theta_max=5/4.
The included exact checker verifies the scalar inequalities, recurrence induction hypotheses, bounded finite instances and failing larger-radius controls.

## 2. Transfer on arbitrary positive-only neutral words

Fix a monomial input word and cross its first positive letter right-to-left through the preceding coordinate prefix. At every intermediate stage the unprocessed prefix is the SAME monomial prefix on every branch of this input. Thus each next original gap has a common fixed degree d, and its two-letter mass vector is dominated componentwise by M_d. It is legitimate to multiply these common majorants. It would be invalid in general to replace a mixture of different input degrees by a single matrix whose columns were separately maximized over degrees. Here we apply the argument to each monomial input separately, then use the weighted l1 triangle inequality over inputs. All newly inserted coordinates are in the processed suffix and are not crossed again in the same step. Each original active coordinate has the normalized C030 two-letter preserving matrix with norm <=1 (the common active weight W cancels, also when y_n is output since its coefficient mass is W). Terminal gaps are contractive by section 1. Deletion of branches for a boundary peak cap A can only lower the scalar mass estimates; the cap is imposed after the whole crossing, as in the pinned peak-active theorem. A surviving positive is rotated by KMS with scalar two-component vector (t,t^2), t=(sqrt(5)-1)/2; its Euclidean norm is <3/4. Therefore the full preserving map has weighted l1 norm <=3/4 for every |theta|<=theta_max, not merely in a disk of radius O(1/B).

Consumption can occur only at an original active coordinate of the prefix. Combine signed linear-minus-quadratic v terms into the common output y_(i+1) multiplied by
    (A_(i+1)/A_i)[i a_(i+1)-c_i a_n (4n/3+8nz/3)].
In the radius-R coefficient norm its constant is bounded in absolute value by max(21n/16, n sqrt(a_i c_i)) <=21n/16, since the two terms being subtracted are nonnegative. Its linear term costs <=Rn because its z coefficient has magnitude 2n sqrt(a_i c_i)<=n. The u consumption coefficient has magnitude <=3n/4 by the pinned normalized row identities. Replacing the active input by an active output, or by y_n, costs the same W. Thus the Euclidean consumption-vector majorant, after removing delta, is
    n C_R, C_R = sqrt((21/16+R)^2+(3/4)^2).
For a cap A, the sum of consumed mass is <=n C_R A times the input mass, by the preceding contractive products and summation over at most A original active positions. Signed coefficients inside a combined multiplier are not separated before taking its constant coefficient norm. In particular the bound accounts for deactivation without a reciprocal penalty: y_n and every active coordinate have exactly the same weight.

Fix initial token budget B (active count + terminal polynomial degrees + positive count). Preserving and consuming operations never increase B; the coefficient spaces are finite at each remaining positive count l. At l=0 neutrality leaves only terminal coordinates, whose monomial moments have magnitude <=1 from the terminal moment law on [0,1]; evaluation is bounded by our coefficient norm because R>=1. The finite preserving resolvent has norm <=4. Induction on l gives normalized moment-functional norm <=(4 C_R n A)^l, bounded respectively by
    (18 n A)^l for R=3;
    (22 n A)^l for R=4;
    (38 n A)^l for R=8.
The statement applies to every fixed token budget and cap, including the full untruncated construction by taking A=B, within the original positive-only neutral alphabet. It is not a statement for arbitrary x_i* words. The exact polynomial rewrite transports the original marked path functional for |theta|<=1 (absolute convergence at fixed B from the pinned peak-active proof). Uniqueness follows from the finite preserving contraction, inductively in l. Equivalently the two analytic functions agree near zero by the exact polynomial identities and hence throughout their common disk. The new resolvent extends it analytically past 1, since all finite matrices are polynomial in theta and the norm bound is uniform on the closed disk. This is an actual bound at theta=1 and an analytic continuation of the activation-count generating function, not a construction of operators at theta outside the original value.

## 3. First-wrap coefficients and remaining obstruction

For odd n=2k+1, the pinned first-wrap K starts from two terms with one coordinate and at most k positive letters. Previously their prefactors sum to at most 16n in the y normalization. Our input coordinate weight is W, so for the peak-A marked K_A,
    sup_(|theta|<=r) |K_A(theta)| <= 16n W (L n A)^k,
where (r,L,W) are (21/20,18,7/6), (9/8,22,3/2), (5/4,38,17/6).
Cauchy's coefficient bound gives
    |[theta^q] K_A| <= 16n W (L n A)^k r^(-q).
For a coefficient of the full K one can choose A=min(q+1,floor(2(k+1)/3)), since q activation events cannot create more than q+1 active coordinates, and the previous neutral token-count bound applies at recursive boundaries. For k>=1 this cap is positive. Also the sum of absolute values of coefficients with q>=Q is <=16n W (L n A)^k r^(-Q)/(1-1/r) for a fixed cap A. This improves the former Cauchy marker factor (32(k+1))^q to a geometric decay with fixed radius >1; the prefactor and L depend on the chosen radius. It does NOT bound the full root by O(n) because A can grow linearly with n. The geometric decay alone does not offset A^k for q proportional to k. No universal exponent improvement or new catalogue record follows; the remaining challenge is reducing the active-position consumption factor or obtaining cancellation between distinct active positions.

## 4. Verification and scope

Run node check.js (BigInt rational arithmetic, no dependencies). This checks the exact determinant thresholds, induction conditions and finite d controls, consumption constants, and failing theta=2 controls. The universal proof is the analytical argument above; the finite checks are supplemental same-agent controls, not independent/native execution. Prior C030 full theorem remains public provisional catalogue 2* (PR681 merged Dec 11 2026), established unstarred 4; Röhrig PR803 is still open, claims exponent one, not the exact O(log) endpoint. No additional A-eligible result. Native priority remains independent source-specific admission and measured authorized full-project host for C100/C039 five-target theorem and C048 negative controls, with included allowance confirmed. No native receipt or Governor release is claimed.
