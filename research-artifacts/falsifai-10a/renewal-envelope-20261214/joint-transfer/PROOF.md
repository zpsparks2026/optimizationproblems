# Joint signed-head/cancellation functional (2026-12-14 US / 2026-12-15 UTC)

Zach Sparks / falsIF.ai; analytical derivation and exact replay GPT-6.2. Category C only: a conditional transfer theorem, **not** a completed Grothendieck bound, catalogue submission, independent external verification, native receipt, or Governor release. Credit G. Du for the base kernel, Gu for the Gaussian continuation construction, Bo Peng and Junyu Ren for the Fourier rounding. No original third-party data redistributed.

## 1. Universal joint functional

Use the realizable kernel D of Du (pinned ed68015ea7e61bdfcbac35adeb7af9b971d92245), and Gu's stopping-rule identity R=(1-p)D+p(L+CR), with slope s=159/50, p=8183/10^10, a=1-p, r=s^2/(1+s^2), L(t)=arcsin(rt), C the joint-continuation probability. Both L and C have nonnegative coefficients; C is even, c=C(1)<1. See Gu's proof at https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/blob/d94d46aded5a78898a771ecf8aef09ceafa775fb/real-grothendieck-constant/PROOF.md and Du at https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/blob/ed68015ea7e61bdfcbac35adeb7af9b971d92245/PROOF.md .

Write x=R_1=(a D_1+pr)/(1-pC_0)>0, T=R-xt and H_k=p(L_k+x C_(k-1)) for odd k>=3. For any 0<=h_k<=H_k, the identity T=a(D-D_1t)+p(L-rt+xt(C-C_0))+pCT gives
(1-pc)||T||_1 <= sum_(k>=3)|a D_k+h_k| + p(L(1)-r+x(c-C_0)) - sum h_k.
Consequently
(1-pc) W(R) >= a D_1 + sum_(k>=3)(h_k-|a D_k+h_k|) + p(2r-L(1)-2x(c-C_0)).
Take h_k=0 outside the finite odd head. The scalar functional f(d,h)=h-|a d+h| is nondecreasing in h>=0, is a-Lipschitz in d, and equals -a|d|+2 min(a max(-d,0),h). It is concave piecewise linear in d; its minimum on a closed interval occurs at an endpoint. Thus for approximate head centers in intervals [l_k,u_k], with total l1 error epsilon against true D, the entire head functional is bounded below by
G=a l_1 + sum_(3<=k<=1603,odd)[h_k-max(|a l_k+h_k|,|a u_k+h_k|)]-a epsilon.
The same epsilon is charged ONCE, not once to W and again to each negative magnitude. It is not necessary to certify the sign of every individual coefficient independently. The true linear coefficient used to enclose x is taken from the separately reconstructed low tensor interval, enlarged by E_head. The positivity of x and c-C_0 makes the constant term's outward direction explicit.

## 2. All continuation coefficients without alternating large sums

Let lambda=(1+s^2)/2, d(z)=1-|2 Phi(s z)-1|, He_n the probabilists' Hermite polynomial. Integration by parts using d'(z)=-2s sign(z) phi(sz) gives E[d(X)He_(2j)(X)]=-s B_j/(pi lambda), where
B_j=2 lambda integral_0^infinity He_(2j-1)(z) exp(-lambda z^2) dz.
The identity He_n=z He_(n-1)-(n-1)He_(n-2), integration by parts of the first term, and He_(2j-2)(0)=(-1)^(j-1)(2j-3)!! give B_1=1 and B_j=(-1)^(j-1)(2j-3)!!-(2j-2)r B_(j-1). Set v_j=(-1)^(j-1) B_j/(2j-2)!!. Then v_0=0, v_j=r v_(j-1)+binom(2j-2,j-1)/4^(j-1) for j>=1. Therefore C_(2j)=s^2 v_j^2 [(2j-2)!!]^2/(pi^2 lambda^2 (2j)!). The factorial ratio starts at 1/2 and updates by (2j)^2/((2j+1)(2j+2)). All normalized recurrence quantities are nonnegative. L_(2j+1)=binom(2j,j)r^(2j+1)/(4^j(2j+1)). Evaluate all 801 h_k as dyadic lower bounds using pi_upper and x_lower.

For the tail, sum the first 4096 odd reciprocal eighth powers starting at 1605 with outward Q120 ceilings. The remainder is bounded by 1/[14(1604+8192)^7] by the midpoint convexity integral. The resulting upper weight U is <0.9999963729273784 times 1/(14*1604^7). If the actual fourth angular derivative RMS of D is at most C4, Cauchy-Schwarz and Parseval give ||D_tail||_1 <= C4 sqrt(U). Insert -a C4 sqrt(U) into G. The proof uses the previously established global C4 regularity and actual repaired derivative magnitudes still outstanding.

## 3. Actual exact arithmetic and frozen targets

Inputs: independently reconstructed SIGNED_HEAD_RESULT.json SHA256 f8f401468de57dd9063cddaa1ee5fd7146efb0e98b17be4e6a2a92c10513b8bc and REPAIRED_LOW_TENSOR_RESULT.json SHA256 749aa92e1315e2e1799a8c84c9ad77f620d28ef3e52db7dd8654c834ef5e7ae2, in the owner-held signed-head archive 10a_signed_head_replay_20261215.zip (SHA256 44473c12cdf943f9fb103b6a8742558a5a4f97244fafcb0dfe7212e633ffc1ce). See source-linked signed-head and correction notes at https://github.com/zpsparks2026/optimizationproblems/blob/48e42d769d3357eac64eaa13cd0423fef07858c7/research-artifacts/falsifai-10a/renewal-envelope-20261214/head-primitives/SIGNED_HEAD.md and https://github.com/zpsparks2026/optimizationproblems/blob/6b0eaf680d066cdb8c9fb814f6f2f014d76f3b38/research-artifacts/falsifai-10a/renewal-envelope-20261214/head-primitives/CORRECTION.md . Raw retained pair archive not mounted; no pair replay. Reproducible source inputs must be reconstructed lawfully from pinned source. The exact numerical head includes its previously derived aggregate error; E_head=2e-15 is added once. Total epsilon <3.574e-12.

Actual local exact rational calculation and an alternative normalized recurrence agreed on every one of 801 shifts and the joint objective. Direct finite Hermite sums and binomial coefficients checked the first 20 recurrence positions, and 10,000 exact rational stress cases checked the identity, Lipschitz and monotonicity; negative shift and insufficient cap controls rejected. The separate compact replay.py (SHA256 de6e1d7ceb71894feaaf1bb21c5298c895d23040a2894278d4c910b80bc33348) ran locally on the authenticated arrays and reproduced all three integer thresholds. The all-degree objective increases by >1.75809e-9 over six-degree joint cancellation.

| Frozen target | Sufficient integer C4 cap | Next integer fails this sufficient gate |
| --- | ---: | --- |
| 1.7796685580 | 828604 | 828605 |
| 1.7796685552 | 827745 | 827746 |
| 1.7796685465 | 825077 | 825078 |

With Du's original numerical cap 847012311/1024 the first two targets now pass the exact conditional gate. Gu reports a repaired child RMS less than 824519; if a source-matched actual certificate establishes that, all three frozen targets pass this conditional gate. Neither reported number is treated as newly verified actual derivative evidence. Current catalogue 1.77966891*, Gu PR #815 open, its effective expression approximately 1.779668558033519, checked 14 December 2026. No additional digits proposed.

## 4. Reproduction and release boundary

Extract the two owner-held authenticated JSON files next to replay.py and run python3 -I -B replay.py (assertions enabled). This is a downstream exact checker, not a generator of the physical inputs or proof of the derivative cap. For end-to-end replay use the previously published feature-custody, corrected primitive and signed-head source instructions. No unlicensed raw upstream material is included. All actual source/profile assumptions and derivative evidence remain separately reviewable. A-eligibility remains C pending source-matched 102 moments and repaired derivative-panel magnitudes, final numerical-profile and physical transfer review. Preserve the independently reserved derivative work; no repeat pairs or derivative production. Native and external independent review, Governor disposition and full formal certification remain separate from initial starred publication.
