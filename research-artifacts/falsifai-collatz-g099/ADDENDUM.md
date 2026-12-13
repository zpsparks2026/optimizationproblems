# G099 addendum — fixed-family local information budget

Zach Sparks · falsIF.ai · GPT-6.2-assisted conventional deduction · December 13, 2026.

**Conditional scoped extension, no new amplitude bound, catalogue claim, native certification, or record.** The source-independent logarithmic-window result is in README.md. The polynomial-length variants below have additional expressly stated uniform separation hypotheses. In particular, a published lower bound restricted to actual integer cycles is NOT imported as a theorem about arbitrary smaller clock pairs.

## General fixed-family theorem

Use the primitive rank clock, narrow cap B=floor(87m/200), and a=2m-k of G099. Consider any fixed finite list of N polynomials Q_j(Z) in Z[Z] of degree at most D, with Q_j(1)=0. Assume each can realize each of the four values -8,-6,6,8 as a subset sum of its coefficients. This is just a property of its coefficients and is easily checked for the Thue-Morse stencils in the main note. Let L>=1 and W0=2L. Assume:

1. Every circular distance |tk-mS|, with 1<=t<=2L-1 and S the nearest integer to tk/m, exceeds D.
2. The center interval has size B-a-D-1 > W0(D+1)+2N W0^2(2D+1).

Then there are at least 2^(B-1-2N W0(D+1)) distinct physical rational masks supported on 1..B-1 passing both bounded-crossing CRT tests of G099 §3 for every Q_j and every window length <=L, provided the displayed exponent is nonnegative. When the corresponding weighted traces are between 0 and 1, these are precisely the same necessary local tests as in the main note.

Proof: use the greedy window argument from G099 §4 with N in place of H. For each of the 2N directional patches, choose center i in [a+D+1,B-1]; its preceding rank and center are both in [D+1,B-1]. Avoid low ranks [0,D] in each window, and all circular rank distances <=D to previously used sites. Assumptions 1 and 2 guarantee disjoint rank tap intervals. At each patch choose g_i=+/-2, all other states zero, hence q_prev=+/-8 and q_i=-/+6. A zero target uses the empty subset; the four nonzero targets are available by the coefficient assumption. The constant forcing contributes Q_j(1)=0 away from the seam. Fill touched intervals according to the selected subsets. All other eligible bits are arbitrary. At most 2N W0(D+1) eligible positions were touched. The exact rational lift and bounded-window proof are as in G099. This does NOT handle an adaptive list of stencils selected after seeing the mask, a global compatibility condition tying the patch states together, or a stencil for which the coefficient subset-sum premise fails.

## Two optional polynomial-length variants

For the full original stride family N=H=floor(m^(1/9)), D=1+(2^17-1)H<=2^17 m^(1/9), with J=floor(log2 m)>=32768 and all other original G099 clock hypotheses, the center interval exceeds m/100. For W0=2L and L<=m^ell the forbidden-center budget is at most
    W0(D+1)+2H W0^2(2D+1) <= 8H W0^2 D <= 2^22 m^(2/9+2ell).
It remains <m/100 in the two cases below. The tap footprint is smaller still, so the free-mask and nonintegral-count conclusions remain unchanged. The original tiny-trace estimate is independent of L.

**Variant U14:** additionally ASSUME |S ln2-t ln3|>(2t)^(-14) for every smaller clock t used here and its nearest integer S to kt/m. This is a uniform assumption, not merely the condition Lambda>(2m)^(-14) at the large clock. Take L=floor(m^(1/20)). With t<=2L and Lambda<1 the circular rank spacing exceeds
    m/(2t)^14-t >= 2^(-28) m^(3/10)-2m^(1/20) > D.
Indeed 2^(-28)m^(3/10)>2^19 m^(1/9) since m^(17/90)>2^47, and t+D<2^18 m^(1/9). The greedy budget is <=2^22 m^(29/90)<m/100 since m^(61/90)>2^29.

**Variant G072:** alternatively ASSUME the exact uniform theorem claimed by [G072](https://github.com/zpsparks2026/optimizationproblems/tree/dbd3ca58e1116e3785ad9e5836487f564f2b18ce/research-artifacts/falsifai-collatz-g072), namely |S ln2-t ln3|>t^(-25/6) for all t>=2 and integers S. Its independent/native full-project qualification is outstanding; no use is made of an unqualified claim as an established external theorem. Take L=floor(m^(1/6)). For t>=2 and t<=2L the spacing exceeds
    m/t^(25/6)-t > 2^(-5) m^(11/36)-2m^(1/6) > D,
since m^(5/36)>2^24 implies 2^(-5) m^(11/36)>2^19 m^(1/6), while t+D<2^18 m^(1/6). For t=1 use the exact a>=83m/200>D. The greedy budget is <=2^22 m^(5/9)<m/100 since m^(4/9)>2^29.

All scalar comparisons follow at J>=32768 by monotonicity, with the integer exponent guards in audit_addendum.cjs and audit_addendum.json. These are same-actor local exact arithmetic guards, not native receipts or validation of U14/G072. The ordinary proof supplies the construction; no astronomical enumeration is attempted.

The substantive conclusion is that, conditional on the explicit uniform smaller-clock separation, even polynomial-length two-sided local windows at every stride in this fixed family leave exponentially many physical rational masks. This rules out the idea that merely making the same local tests longer necessarily provides a universal integer-cycle exclusion. A globally compatible state/certificate, a genuinely different mask restriction, or independent full-project qualification of the existing frozen amplitude result is needed. The original two exceptional periods remain unexcluded and divergence is not addressed. No new record or catalogue increment.
