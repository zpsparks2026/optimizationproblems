# Integer-lattice rounding for weighted disjoint-edge cuts (Tao #29)

Zach Sparks, falsIF.ai. 15 December 2026 (Central US). Candidate generation and local exact checks by ChatGPT (GPT-6.2); native falsIF.ai admission/execution and independent external review pending. This is a supplementary mathematical method note, **not an improved unrestricted kissing-number bound or a catalogue record**. The prior mixed-weight note is at commit f1a1459a7d42f20fc0307b64c012bb9695831211. Classical Delsarte/Gegenbauer positivity and elementary integer-lattice rounding (Chvatal–Gomory style) are inherited; no priority claim.

## Statement

Suppose C consists of 43 unit vectors in R^5 with all distinct inner products at most 1/2. Thresholds are -0.60,-0.65,-0.70,-0.72,-0.73, all strict. For nonnegative integer vector w of length five define W_w(e) as the sum of weights of thresholds crossed by edge e, and M(w,z) as the sum W_w(e)W_z(f) over ordered pairs of vertex-disjoint unordered edges e,f.

The exact certificates below give
- M((0,0,2,1,0),(2,1,0,0,0)) >= 2034 (previously 2032 in our own note);
- M((2,1,0,0,0),(2,1,0,0,0)) >= 2964 (previous local bound 2960).

These are necessary conditions, not a contradiction or construction.

## Complete transfer and rounding

Label an edge by j in {0,...,5}, the number of strict thresholds crossed. Its weight is u_j = sum of the first j entries of w. Let E_j count category-j edges and D_jk count ordered disjoint edge pairs with categories j,k. Swapping the two edges proves D_jk=D_kj, and D_jj is even because swapping has no fixed point on disjoint pairs. Use 27 nonnegative coordinates (six E_j and 21 D_jk with j<=k). The coefficient of D_jk in M(w,z) is u_j v_k+u_k v_j for j<k and u_j v_j for j=k. Consequently M is divisible by the gcd g of these off-diagonal coefficients and twice the diagonal coefficients (take g=1 if all zero). Any rational lower bound q strengthens to g ceil(q/g). This is exact integer rounding, not a claim that rounding is valid on a fractional pseudo-measure.

The polynomial minorants in public_compact.json have nonnegative rational coefficients in the normalized S^4 Gegenbauer basis P_0=1, P_1=t, P_{k+1}=((2k+3)t P_k-k P_{k-1})/(k+3). By the spherical harmonic addition theorem, sum over all ordered x,y in a code of P_k(x·y) is nonnegative. If f=sum c_k P_k <= W_w(t) on [-1,1/2], summing over distinct ordered pairs gives W_w(C) >= n(n c_0-sum c_k)/2. The checker verifies all six closed interval polynomial inequalities, strictly at both endpoints and with no intervening roots by exact Sturm arithmetic; this is safe at a strict threshold from both adjacent intervals. It rounds the edge-count lower bound upward. For n=43 it produces sum u_j E_j>=b; for n=41 apply the lower bound to C with the two vertices of any fixed edge removed. Summing over all category-j anchor edges gives sum_k u_k D_jk>=b E_j. These are the exact input rows.

Each listed nonnegative rational combination is checked coefficientwise against the desired objective (all coordinates are nonnegative), giving lower bounds 2529/4, 2889/4 and 2960/3 for cuts 61,158,486, respectively. Integer/lattice rounding gives 633,723,988 (the last objective has even lattice). Then the combination 3/2 times each of cuts 61 and 158 is coefficientwise dominated by the first target objective, giving 2034. Three times cut 486 is coefficientwise dominated by the second target, giving 2964. All 27 coefficients are checked exactly. This proves the two stated necessary conditions over continuous geometric coordinates. Rational rounding and the lattice divisibility are essential; unrounded aggregate rows can be redundant but rounded rows need not be.

## Reproduce

Use Python 3 and SymPy. In this directory run python verify_rounding.py. Expected output: 10 polynomials, 60 exact Sturm intervals, 3 first-round cuts and 2 second-round cuts: 2034, 2964. No third-party numerical solver archives or restricted data redistributed. This package contains exact inputs and the full transfer for the highlighted claims. No full native/kernel certification, catalogue submission, Governor release or external independent verification is asserted. Tomar's reported unrestricted 43 bound (October 27, 2026 preprint, DOI 10.5281/zenodo.23638108) remains the comparison; these inequalities do not improve it.
