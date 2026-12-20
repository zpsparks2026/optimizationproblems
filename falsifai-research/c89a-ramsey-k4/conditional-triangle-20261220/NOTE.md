# A conditional local-triangle certificate for monochromatic K4 density
20 December 2026 — Zach Sparks, falsIF.ai; GPT-6.2-assisted mathematical drafting and author-side arithmetic.

**Conditional research note only. No record claim, no catalogue submission, no independent verification, no Lean/kernel proof and no native falsIF.ai/Governor release.** The numerical hypothesis below is deliberately not asserted as a publicly reproducible witness. The underlying source-use determination and named human contributor review remain outstanding. This note contains independently authored mathematics and aggregate conditional arithmetic, not an upstream graphon matrix, amplitude archive, code, or reconstructed source. No permission to use or redistribute upstream materials is asserted.

## A sufficient local criterion

Let a finite weighted step graphon have positive normalized class weights r_i and symmetric red probabilities p_ij in [0,1]. Its monochromatic K4 density F is the sum over four independently sampled ordered labels of the product of six red probabilities plus the product of their blue complements. Repeated labels are included.

Split each class into equal twins, assigning each sampled vertex an independent sign s in {-1,+1}. For an undirected amplitude matrix b supported only on the three edges of a triangle of distinct classes i,j,k (zero diagonal), replace p_uv by p_uv+b_uv s_u s_v; require |b_uv| <= min(p_uv,1-p_uv). Different triangles may be used provided their class sets are disjoint.

For one triangle define

- P = r_i r_j r_k |b_ij b_ik b_jk|;
- E = sum over its three unordered edges uv of r_u r_v b_uv^2;
- T = sum over all classes x of r_x [p_ix p_jx p_kx - (1-p_ix)(1-p_jx)(1-p_kx)].

If the amplitude product is negative, the density change is at most -24 P T + 6 E^2.

Proof: expand the six factors in the two colors and average over the four independent signs. A selected perturbation-edge subset survives precisely when every trial-vertex degree is even. Besides the empty subset, the only such subsets of K4 are its four triangles and its three 4-cycles. Each triangle has six assignments of its three distinct support labels; red and blue contribute with opposite cubic signs. Summing over the fourth label gives exactly -24 P T. For a fixed 4-cycle, the product of the four amplitudes is nonnegative: a length-four closed walk on a loopless three-vertex graph traverses each of its used edges an even number of times. The two remaining probabilities contribute the multiplier xy+(1-x)(1-y), between zero and one. With A_uv=sqrt(r_u r_v) b_uv, the resulting upper bound for all three 4-cycles is 3 tr(A^4). Write the three distinct off-diagonal entries as a,b,c; direct multiplication gives tr(A^4)=2(a^2+b^2+c^2)^2=2 E^2. This proves the criterion, including repeated class labels in cycle contributions. For disjoint triangles, every surviving nonempty subset is connected and therefore lies within one support component; corrections add exactly. No assumption about equal weights is used.

An integer lower bound on T can use a half-grid: for D even, probabilities n/D, l=floor(2n/D), the function f(x,y,z)=xyz-(1-x)(1-y)(1-z) is coordinatewise nondecreasing on the unit cube (each partial derivative is a sum of two nonnegative products). Thus f(n1/D,n2/D,n3/D)>= [l1 l2 l3-(2-l1)(2-l2)(2-l3)]/8. This inequality is valid at boundary values as well. A finite coloring transfer follows by independent class labels and independent conditional edge colors: every 4-subset is monochromatic with probability F, hence the minimum density is at most F for every n>=4, and the limiting Ramsey constant is at most F.

Balanced sign refinement and triangle/four-cycle expansions are established techniques, not a novelty claim. See the prior constructions and credits in the public [Tao catalogue #89a](https://teorth.github.io/optimizationproblems/constants/89a.html), in particular Van Seters–Jothimani, Du, and Tiruviluamala (v2, 18 December 2026).

## Conditional numerical implication (not a witness)

Suppose a parent graphon of density at most 0.0301388300636932 exists with eight disjoint translated triangles satisfying the above capacity and negative-product assumptions. Suppose, further, the weighted integer contractions for each triangle have the following aggregate values or bounds, in the notation D=2^24, total integer mass M=8*503316504, normalized weights r=w/M and amplitudes b=a/D:

- P_int = product of the three integer weights times the absolute amplitude product = 176841329834702864390806555644166144;
- E_int = sum of w_u w_v a_uv^2 = 945218644801023788699136;
- T >= S/(8M), where S >= 3806952.

These are hypotheses of this conditional statement, not a distributed input certificate. They imply the eight-triangle density correction is at most L/H, where H=M^4 D^6 and L=24 D^2 (2 E_int^2-P_int D S). Direct exact integer arithmetic yields
L = -64230264033463801303734782794137963136323766108121010940258811904
and H = 5861975635722120544913642717342061059113235655640519920652958217361478537095151616.
Adding this negative rational to the stated outward parent endpoint and rounding upward gives the conditional inequality C_89a <= 0.03013883006369318905.

Reproduce the arithmetic using any Python 3 interpreter:
```python
D = 2**24
M = 8*503316504
P = 176841329834702864390806555644166144
E = 945218644801023788699136
S = 3806952
H = M**4 * D**6
L = 24*D**2*(2*E**2-P*D*S)
assert L < 0
pn, pd = 301388300636932, 10**16
n, d = pn*H + L*pd, pd*H
upper = (n*10**20 + d-1)//d
assert upper == 3013883006369318905
assert upper*pd < pn*10**20
```

The arithmetic establishes the implication only. Actual parent identity, capacity and weight binding, translation symmetry and the lower contraction hypothesis must be independently reviewable from lawfully accessible pinned inputs before this numerical implication is eligible as an established reproducible improvement. This public conditional note is not a substitute for that witness or for human contributor review. The stronger private frozen candidate is not claimed by this note. No NSF record count follows.
