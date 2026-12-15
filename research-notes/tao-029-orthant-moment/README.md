# Normal second-moment constraint from four exact antipodal pairs
Zach Sparks, falsIF.ai; mathematical generation and internal exact regression by GPT-6.2. 2026-12-15. Supplementary scoped research theorem; not an unrestricted bound, catalogue record, novelty claim, or native-certified result.

Let C be a unit spherical code in R^5 with pairwise distinct inner products at most 1/2, containing four distinct antipodal pairs ±u_i. Let U have these four unit columns and G=U^T U >= lambda I, with 7/8 < lambda <= 1. Choose a unit normal e to span(U) and set h_x=|e·x|. For each residual point x, t_x=2U^T x has coordinates in [-1,1]. Partition residuals by the 16 signs of t_x (zero assigned plus). Then:

1. Any two distinct residuals in the same anchor sign orthant satisfy h_x^2+h_y^2 >= S0=3-21/(8 lambda).
2. At most two residuals per anchor orthant have h_x^2 < T=3/2-1/lambda, by the previous codimension-cap argument (reproved below).
3. Consequently for N=|C|, the full normal second moment satisfies
   sum_{x in C}(e·x)^2 >= (3/2)(N-8)-(N+2)/lambda.
   In particular for N=43 and orthogonal anchors this is >=15/2. The same-orthant pair cut at lambda=1 is sharp, 3/8.

## Scalar lemma
For 0<=s<=3/8 put f(s)=[floor(4s)+(1-sqrt(1-(4s-floor(4s))))^2]/4. This is continuous and increasing; its value is 1/4 at s=1/4. If d_i in [0,1], sum d_i <=4s, the convex increasing function g(d)=(1-sqrt(1-d))^2 has sum g(d_i)<=4 f(s). Indeed increasing deficits to the allowed sum cannot decrease the objective; shifting mass between two fractional deficits toward an endpoint cannot decrease the convex sum, leaving at most one fractional deficit.

For A,B>=0 with A+B<=3/8 define H=f(A)+f(B)+(sqrt(A)+sqrt(B))^2. We prove H<=1. Put p=4A,q=4B. If p,q<=1, expand H=1-(sqrt(1-p)+sqrt(1-q))/2+sqrt(pq)/2. The desired inequality sqrt(pq)<=sqrt(1-p)+sqrt(1-q) follows by squaring: write u=1-p,v=1-q. Since u+v>=1/2 and 0<=uv<=1, 1-2(u+v)+uv<=2 sqrt(uv). If p>=1 (or exchange p,q), q<=1/2 and H=3/2-(sqrt(2-p)+sqrt(1-q))/2+sqrt(pq)/2. For fixed p, the required inequality sqrt(2-p)+sqrt(1-q)>=1+sqrt(pq) is hardest at q=3/2-p. Write p=1+r, 0<=r<=1/2. By concavity, sqrt(1-r)+sqrt(1/2+r)>=1+sqrt(1/2), while (1+r)(1/2-r)<=1/2. This proves the second case. Moreover H<=1-(3/8-A-B): increasing either A or B to attain sum 3/8 increases H by at least the increase in the sum (f and sqrt(AB) are increasing).

## Transfer to real spherical codes
Write x=v_x+n_x in anchor span and normal components. The identity ||v_x-v_y||^2=(t_x-t_y)^T G^-1(t_x-t_y)/4 holds because U has independent columns. Thus ||t_x||^2>=4 lambda(1-h_x^2). For A'=1-lambda+lambda h_x^2 and B'=1-lambda+lambda h_y^2, coordinate deficits of t_x and t_y sum to at most 4A' and 4B'. In a common anchor orthant, coordinate differences are differences of the nonnegative numbers 1-|t_{x,i}| and 1-|t_{y,i}|; their squared sum is at most the sum of the two squared deficit-distance totals. If A'+B'<=3/8 the scalar lemma gives ||v_x-v_y||^2 <=(f(A')+f(B'))/lambda. Also ||n_x-n_y||^2 <=(sqrt(A')+sqrt(B'))^2/lambda since A'>=lambda h_x^2, B'>=lambda h_y^2. If h_x^2+h_y^2<S0, then A'+B'<lambda-5/8<=3/8, and
||x-y||^2<=H(A',B')/lambda <= [5/8+A'+B']/lambda <1,
contradicting distinct-point separation. This proves 1.

For equal normal signs, let a=h_x,b=h_y. The coordinate inequality (s-t)^2<=2-s^2-t^2 for s,t in [0,1] yields
||x-y||^2 <= 2/lambda-2+2(a^2+b^2-ab) <= 2/lambda-2+2 max(a^2,b^2).
If both squared heights are <T, the upper bound is <1. Therefore each anchor sign orthant has at most one low point for each normal sign (zero assigned plus), proving 2.

An orthant containing m residuals contributes at least T(m-2)+S0 to the squared-height sum: if two are low use 1, if one or zero are low use >=(m-1)T or >=mT; empty or singleton cells satisfy the inequality as S0<=T. Sum over all 16 orthants and note that the 8 anchors have zero normal height. The lower bound is T(N-8)-16(2T-S0)=(3/2)(N-8)-(N+2)/lambda, proving 3.

Sharpness of pair cut only: at orthogonal anchors ±e_1,...,±e_4 take x=(0,1/2,1/2,1/2,1/2), y=(1/2,sqrt(1/8),1/2,1/2,-sqrt(1/8)). Both unit, both satisfy the anchor caps and share the same anchor orthant with zero assigned plus. Their dot product is exactly 1/2 and squared-height sum 3/8. Thus the pair cut cannot be made strict. This example is not a 43-point code or global sharpness claim.

## Reproduction and scope
Run node verify.js for exact integer grid, algebraic-ingredient and boundary checks; results.json is actual internal execution output. Finite tests are only regressions, not the continuous proof. The square root in the grid generator is used only to propose an integer and its square is checked exactly. The convex deficit argument is inherited from our five-frame and codimension-cap notes, especially https://github.com/zpsparks2026/optimizationproblems/blob/229982d5adfd1058c73dd4f9652014cf7f13dbe6/research-notes/tao-029-codimension-cap/README.md. No third-party data redistributed.

Tomar 2026-10-27 preprint (https://www.mefyi.com/papers/kissing-numbers-five-seven/) reports unrestricted tau5<=43. Nyam-Osor 2026-11-20 (https://aixiv.online/abs/2611.02115) reports a kernel-verified upper bound of five exact antipodal pairs in a 43+ code. This note only imposes a necessary moment constraint for four sufficiently conditioned pairs, does not show all codes have such anchors, and is not compared exhaustively with all existing conditional SDP cuts. No catalogue record, external verification, actual native execution or Governor disposition claimed.
