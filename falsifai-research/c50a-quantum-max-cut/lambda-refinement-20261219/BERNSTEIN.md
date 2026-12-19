# Compact exact polynomial certificate for the 0.62578 supplement

19 December 2026 — Zach Sparks, falsIF.ai; GPT-6.2 author-side arithmetic. No new endpoint. This replaces the large interval tiling in the high-correlation region by a five-cell exact algebraic certificate, while preserving the original two alternative interval checkers and all theorem dependencies.

Put t=sqrt(z) in [0,1], y=lambda t^2, x=(1+2t^2)/3, lambda=3081/50000. Let a=94024011015621/100000000000000, b=351055551159641/1000000000000000. Alternating Taylor at -lambda through degree 15 gives exp(-lambda)>=a; b^2<=2lambda by exact rational comparison. Then

C_low(t)=a sum_{j=0}^5 y^j/j! <= exp(-lambda(1-t^2)),
D_low(t)=b t (1-y/2+5y^2/24-y^3/16) <= sqrt(1-exp(-2lambda t^2)).

For the second inequality, write q(y)=1-y/2+5y^2/24-y^3/16. On 0<=y<=lambda<1/16, q>=1-y/2-y^3/16>0. For y>0 the even Taylor upper bound of degree six for exp(-2y) gives (1-exp(-2y))/(2y) >= 1-y+2y^2/3-y^3/3+2y^4/15-2y^5/45. Subtract q(y)^2: the exact difference is y^4(79/2880-53y/2880-y^2/256), nonnegative for y<=1/16 by direct rational comparison. At y=0 the sine inequality holds by continuity or both sides zero. This avoids a singular square-root endpoint.

With U,T,R the exact inherited lower polynomials, define
p(t)=1+C_low(t)^2 U(x)+C_low(t) D_low(t)(T(x)+R(x))-(62579/100000)*2(1+t^2)-1/1000000.

The attached pure rational BigInt verifier expands p(t) to degree 62. On every accepted cell [a_i,b_i], expand p(a_i+(b_i-a_i)s)=sum_j A_j s^j. Its exact homogeneous Bernstein coefficients are B_k=sum_{j<=k} A_j binom(62-j,k-j). Therefore p(a_i+(b_i-a_i)s)=sum_{k=0}^{62} B_k s^k (1-s)^(62-k). Every B_k>0, so p>=0 on the whole cell. Inverse expansion back to the A_j was checked exactly for all 315 coefficients. The five closed cells tile [0,1]: [0,1/2], [1/2,5/8], [5/8,11/16], [11/16,3/4], [3/4,1]. Exact direct polynomial evaluations at 33 rational points also agree with the generated expansion. Raising alpha to 62580/100000 makes the sufficient polynomial negative at t=0, a control on this lower expression only, not an upper bound on the algorithm or C_50.

The ideal numerator margin in the high-correlation region is consequently at least 1/1000000 by a completely rational polynomial argument. The other regions and finite-bit transfer remain proved by the preceding supplement. Reproduce with `node bernstein.cjs` and compare BERNSTEIN_RESULT.json (all coefficient numerators and denominators retained). Actual execution was author-side V8, not Lean or native falsIF.ai. A separately reviewed native plan can target these five polynomial identities; this proof does not certify the complete algorithm in a kernel. The two independently implemented interval checkers remain valid and do not depend on this optional simplification.
