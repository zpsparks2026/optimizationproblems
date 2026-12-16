# A mixed weighted disjoint-edge inequality for five-dimensional kissing codes

15 December 2026 (Central). Zach Sparks, falsIF.ai; GPT-6.2-assisted discovery and exact local verification. Supplementary universal necessary condition for a hypothetical 43-point code; not an unrestricted upper bound, novelty assertion, or catalogue entry.

Let C be 43 unit vectors in R^5 with distinct inner products at most 1/2. For the thresholds (60,65,70,72,73)/100 define j(t) as the number of strict inequalities t < -a satisfied. For any nonnegative weight vector w of length five let h_w(j)=sum of the first j entries (h_w(0)=0). Define e_j as the number of unordered edges of class j, and d_jk as the number of ordered pairs of disjoint unordered edges (e,f) of classes j,k. Thus d_jk=d_kj and all entries are nonnegative integers.

**Theorem.** For u=(0,0,2,1,0), v=(2,1,0,0,0), the integer mixed moment sum over ordered disjoint unordered edges of h_u(j(t_e)) h_v(j(t_f)) is at least 2032.

The earlier weighted-subcode method (https://github.com/zpsparks2026/optimizationproblems/tree/cbed94e2ed851a2fd6ea2fb15f672e1af1ff123d/research-notes/tao-029-weighted-subcode-sturm) yields lower bounds by multiplying a 43-point weight bound by a 41-point complement bound. This note couples the two orientations and all anchor classes simultaneously. The previous in-campaign direct product for these particular weights was 1242 (27*46); that is a comparison to the earlier method, not an external record comparison.

## Proof

Write W_w(C)=sum over unordered edges of h_w(j(t)). The normalized Gegenbauer polynomials for S^4 satisfy P0=1, P1=t and (k+3)P_(k+1)=(2k+3)t P_k-k P_(k-1). The classical spherical addition theorem (P. Delsarte, J. M. Goethals and J. J. Seidel, Spherical codes and designs, Geometriae Dedicata 6 (1977), 363–388) gives sum over ordered x,y of P_k(x·y)>=0. If f=sum c_k P_k, all c_k>=0, and f(t)<=h_w(j(t)) for t in [-1,1/2], then on any N-point code W_w(C)>=ceil(N(N c_0-f(1))/2). The seven certificates in verify.py prove the following exact integer lower bounds:

N=41: weights (0,0,1,1,1):9; (1,0,1,1,1):61; (1,1,1,1,1):76; (0,0,1,2,0):9.
N=43: weights (0,1,1,1,1):67; (1,0,1,1,1):82; (0,0,1,0,2):27.

For any fixed first edge of class j, removing its endpoints leaves 41 code points. Applying W_w>=B there and summing over all first edges of that class gives sum_k d_jk h_w(k) - B e_j >=0. The corresponding 43-point row is sum_j e_j h_w(j)>=B. Symmetry identifies d_jk with d_kj but leaves the diagonal unchanged.

Take the following nonnegative linear combination:
- 9/4 times the 41-point row of weights (0,0,1,1,1), class 2;
- 9/4 times (1,0,1,1,1), class 5;
- 237/304 times (1,1,1,1,1), class 3;
- 159/152 times (1,1,1,1,1), class 4;
- 5/4 times (0,0,1,2,0), class 1;
- 9 times the 43-point row (0,1,1,1,1);
- 45/4 times the 43-point row (1,0,1,1,1);
- 75/4 times the 43-point row (0,0,1,0,2).

In the 27 nonnegative variables e_0,...,e_5 and d_jk for j<=k, every coefficient of this combination is at most the coefficient of the claimed objective (verified exactly in verify.py). Its right-hand side is 8127/4, hence the integer objective is at least 2032.

## Exact reproduction and four-point transfer

Run python verify.py with SymPy. The code checks all seven rational polynomial minorants using endpoint signs and exact Sturm root counts on all 42 closed intervals; the lower weight at a strict threshold is checked by the interval to its right. Then it checks the 27 rational coefficient inequalities and exact right-hand side. No sampled grid or numerical SDP result is used in this proof.

For each unordered quartet, its contribution to the mixed moment is the sum over its three complementary edge pairs of h_u(j(e))h_v(j(f))+h_u(j(f))h_v(j(e)). Each ordered pair of disjoint edges belongs to one quartet, so averaging this function on a normalized unordered-quartet measure gives at least 2032/binom(43,4). This is a linear four-point cut for a threshold-refined measure. This does not claim pointwise positivity of any optimized continuous dual. All such cuts follow from the stated weighted complement rows, so are redundant if those rows are already imposed exactly; aggregate cuts can be useful in a smaller model.

The original discovery used local numerical LP followed by exact rational dual reconstruction and Sturm verification, not native falsIF.ai execution. Native admission, theorem-linked execution, Governor disposition, external review and full Lean certification remain outstanding. This result assumes only a hypothetical 43-point code and does not contradict its existence. The Tao catalogue still lists 40–44; Tomar's October 27, 2026 preprint reports an upper bound of 43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/). No upstream submission or new unrestricted bound is claimed. The prior weighted subcode data are generated in this research campaign, not redistributed third-party data.