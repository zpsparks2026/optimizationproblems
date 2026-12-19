# Full-head one-shot cancellation for the real Grothendieck constant — conditional research note

Zach Sparks, falsIF.ai. December 19, 2026. Exact arithmetic research by GPT-6.2; no new native falsIF.ai admission, full Lean certificate, independent physical replay, or Governor release is claimed. **Category C, not a catalogue-record submission.** The result is a rigorous numerical implication of the explicitly named upstream physical head and derivative premises below. Those premises are not independently authenticated/closed in this campaign. No third-party arrays or code are redistributed.

## Statement

Let D be the scaled odd rounding kernel of G. Du (pinned proof below), with coefficient sequence d_k and its degree-2403 extension by Devin Wright (NIGHTFALL). Assume:

1. D is a valid scaled rounding correlation: for every finite collection of unit vectors on the two sides, (2/pi)D of their inner products is a joint sign-correlation matrix. D has its odd power series on the closed disk.
2. The pinned 2404 dyadic intervals enclose a sequence of approximate head coefficients whose total absolute error against the true degree-2403 coefficients is at most 10^-15. In particular each coefficient error is at most 10^-15. If the intervals directly enclose the true coefficients, this weaker assumption also holds.
3. The pinned 2048 panel upper endpoints u_m actually bound the modulus of the fourth angular derivative of D on the uniform partition of [0,pi/2]; the angular fourth derivative exists in the L2 sense needed by Parseval (or the equivalent radial-limit proof establishes the weighted coefficient estimate).

Under these premises, the result of the accompanying exact integer calculation is

    W(R) >= 0.882635229546468293592324125011...
    pi/(2W(R)) < 1.779666473999719897903
    K_G^R < 1.77966647401.

The December 18 catalogue benchmark is Tiruviluamala's 1.7796664745*, with a reported tighter numerical certificate ceiling 1.7796664744144. Our conditional target is lower than both. No independent claim about the older proofs' correctness or priority is implied.

## Construction and transfer

For x>0, put a(x)=x/A on (0,A), 1 on [A,B), v on [B,C), and 1 on [C,infinity), with a(0)=0 and odd extension. Choose exactly

    A=423/1000, B=163/50, C=38223/10000, v=1/4,
    p=774264019/10^15.

The profile is measurable and bounded by 1 in absolute value. Define L(t)=(pi/2) E[a(X)a(Y)] for a standard Gaussian pair of correlation t. Given one shared standard Gaussian vector, independently randomizing the left and right signs with conditional mean a of their projections realizes (2/pi)L for every finite system. A shared Bernoulli choice realizes R=(1-p)D+pL. This is the one-shot construction introduced by Nakul Tiruviluamala on December 18, not a novelty claim for the construction itself.

Mehler and oddness give nonnegative odd coefficients l_k=(2*pi/k!)*m_k^2, with m_k the integral on [0,infinity) of a(x) He_k(x) phi(x) dx. Parseval gives L(1)=(pi/2) E[a(X)^2], finite. Writing I(t)=integral_0^t phi(x) dx, integration by parts using (phi He_{k-1})'=-phi He_k gives

    m_1=I(A)/A+(v-1)(phi(B)-phi(C)),
    m_k=-phi(A) He_{k-2}(A)/A
        +(v-1)(phi(B)He_{k-1}(B)-phi(C)He_{k-1}(C)), k>=3 odd,
    E[a(X)^2]=2(I(A)-A phi(A))/A^2+1-2I(A)
                +(v^2-1)2(I(C)-I(B)).

The formula for k>=3 uses He_{k-2}(0)=0 and the jump contributions at B and C. No jump occurs at A.

Define W(F)=f_1-sum_{odd k>=3}|f_k|. For every certified negative head coefficient d_k<=-A_k<0, the identity |x+y|=|x|+y-2 min(-x,y) for x<=0<=y, and the triangle inequality for all omitted k, give

    W(R) >= (1-p)W(D)+p(2l_1-L(1))
               +2 sum_{k in S} min((1-p)A_k,p l_k).

The checker uses all certified negative odd coefficients through 2403, not just those through 221. There are 579, with last index 2245. It subtracts the full E_head once from the head W lower bound and conservatively uses E_head again separately for each negative-coefficient certificate. This does not assume that all coefficients attain their individual adverse errors simultaneously.

For the tail, Parseval and quadrant symmetry give sum k^8 d_k^2 <= (1/2048) sum u_m^2 = C4^2. Cauchy-Schwarz bounds the odd tail by C4 sqrt(sum_{k>=2405 odd} k^-8). The first 2048 terms are enclosed directly; convexity of x^-8 and Jensen over each width-two cell centered on a remaining odd integer give an upper bound on the remaining sum by 1/[14(2404+4096)^7]. This is an upper bound, not a fitted tail. The actual pinned parent RMS upper is enclosed by 827160.453903695815957126327854601498, below the inherited cap 847012311/1024.

To conclude the universal Grothendieck inequality, normalize any finite real matrix so its maximum sign bilinear value is at most 1. Validity of the rounding gives sum a_ij (2/pi)R(t_ij)<=1. Each t_ij^k is an inner product of tensor powers of unit vectors; hence the absolute value of its bilinear sum is at most K_G^R (finite by the classical theorem). Absolute convergence permits the signed coefficient expansion and yields (2/pi)r_1 K_G^R <= 1+(2/pi)(sum_{k>=3}|r_k|) K_G^R after taking the supremum. Rearranging with W(R)>0 proves K_G^R<=pi/(2W(R)). No finite-dimension restriction is introduced.

## Exact numerical implementation

Run Node.js on the independent script. All numerical enclosures and comparisons use BigInt with scale 10^60 and outward signed Euclidean floor/ceiling, including rational dyadic parsing, Machin arctangent intervals, alternating exponential and Gaussian-integral series (160 terms with a bound on the first omitted term), square root and interval division. The Hermite values at rational A/B are generated as exact integers H_n=B^n He_n(A/B) via H_{n+1}=A H_n-n B^2 H_{n-1}; positive sqrt(k!) is bounded using integer square root before normalizing signed values. Integer indices and string lengths use JS Number, not approximate real arithmetic. The numerical discovery pass used floating point only to select rational parameters; the final certificate does not. All 2404 head rows and 2048 parent panel rows are parsed and guarded. The independent checker core executed against the exact fetched input bytes; both SHA-256 digests matched. Seven planted-error controls were rejected (wrong F, nonzero parity row, reversed interval, duplicate panel, negative radius, inflated panel, degraded first coefficient). The first implementation attempt had an integer/Number accumulator type mismatch; it was repaired before the completed run. The standalone Node command has not been separately executed in an OS environment during this invocation.

The exact result in result.json is the authoritative output. Rounded presentation above is not used for the endpoint inequality.

## Source-linked replay (do not redistribute the inputs)

Obtain the two original JSON files from the public pinned source links; the script checks their SHA-256 before parsing.

- Head: https://github.com/theslyprofessor/real-grothendieck-c10a/blob/83b3035a648c7351fb87e0da286871b6cf574eaa/nw_cert/head_2403.json (SHA-256 0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203).
- Parent tail: https://github.com/theslyprofessor/real-grothendieck-c10a/blob/83b3035a648c7351fb87e0da286871b6cf574eaa/du_cert/c10a_v2_tail.json (SHA-256 97e5cbb5763ee63fc257b5a99d2eef6cd8c28afb6e4d06649d97eec4cc876eb9).
- Execute: node verify.mjs head_2403.json c10a_v2_tail.json

These are the same publicly cited head and parent tail source data as the preceding one-shot certificate. Matching the input hashes and evaluating the interval consequences does NOT independently prove that the head intervals and panel bounds are physically valid. To close that obligation, authenticate the source-matched original high-cutoff computation or separately valid fresh head enclosures, including the global analytic head error; establish the parent fourth-angular-derivative bound and its universal analytical transfer, or obtain a matching qualified receipt. Wright's published submission replay explicitly did not rerun the separate recompute_head.sh; our campaign has preserved that gap rather than claiming it closed. Existing reserved computations are not duplicated.

## Attribution and sources

- G. Du, December 2026, exact Mehler and periodic-trigonometric Loewner upper bound, https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/blob/ed68015ea7e61bdfcbac35adeb7af9b971d92245/PROOF.md (kernel, tensor rounding, angular Parseval).
- Devin Wright (NIGHTFALL), December 16, 2026, higher coefficient cutoff, https://github.com/d3lefts/d3lefts/tree/48ea993beb8a38dcec575664af9aea521b6c5704/research/optimization-constants/2026-12-16/10a (head and replay provenance).
- Alex Gu, December 14, 2026, renewal rounding on Du's kernel (as cited in the catalogue).
- Nakul Tiruviluamala, December 18, 2026, one-shot mixture and piecewise-affine profile, https://github.com/theslyprofessor/opt-certs-2026-12/tree/059163751e408b5b9ebebb0ce750ddda023480d0/C_10a_v2 (prior proof, profile, parameters and benchmark).
- Prior Ren/Peng and Braverman–Makarychev–Makarychev–Naor analytic lineage as cited by Du. Catalogue: https://teorth.github.io/optimizationproblems/constants/10a.html.

Our work is a parameter retuning, full-head cancellation extension, sharper exact midpoint Parseval summation, and independently written integer transfer checker. It is not a claim of invention of the underlying Gaussian or one-shot method, full independent verification, formal certification, or new accepted record.
