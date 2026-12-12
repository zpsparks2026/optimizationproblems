# Integer mass transfer and record-local uniform loss — 12 December 2026

Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side proof supplement. **Source-dependent candidate, not an accepted or submitted catalogue record, independently verified result, Lean certification, or Governor release.** Credit ZeHua Lu (arXiv:2611.30110v1, Lemma 5.1 and §5.1), Jack Linge (27-row synchronized gadget), Alexander LaVerdi (certificate development), Romera-Paredes et al. (base alphabet), and earlier GPT/Claude work. This supplement adds a precise integer transfer and resolves the shared-filter composition concern; it does not re-distribute any third-party data.

Use the pinned [public reproducibility package](https://github.com/zpsparks2026/optimizationproblems/tree/38925cff71b511f6d6e9205df4f210da30fd31fe/falsifai-research/c4a-cap-set), especially PHYSICAL_RECORD_TRANSFER.md, FROZEN_MASS_INTERFACE.md, FINITE_WITNESS.md and ordinary-short-replay.py. The ordinary proof invokes Lu's published grouped-node theorem and actual fiber geometry as prior results, rather than claiming to reprove Appendix C independently. Human review required by the catalogue is outstanding.

## 1. Record-local filling gives a uniform constant, not a polynomial loss

Fix one round and a seed loss L≥1: for each g a genuine seed cap of size ≥z^g/L exists. Fix the four strict prices s,v,p,q and choose one sufficiently large even chain length d for all four. This d is independent of any outer depth or record. For pure b-node chains, place length-d chains on all complete blocks of (b−1)d leaves. Use one independent common map and sign per node/edge and one translate of the seed cap per layer, common to all scalar words of this particular record. For a given raw accepted word the translate fraction is ≥(z/3)^g/L on a layer of g nodes; take the product after fixing the full raw sample. By independence across disjoint raw subtrees and linearity of expectation, one sample attains the lower mass. Equal-sum recovery makes its surviving scalar words a cap, since all roots are nonzero. Every unused leaf is fixed to a nonzero sign with weight 1/2. The loss relative to prices in [1,2) is at most a factor 4 per leftover.

The pure 252 and 641 chains have ≤d nonempty layers and <251d and <640d leftovers, giving inverse prefactors L^d 4^(251d) and L^d 4^(640d). The mixed chains use the two literal rays (273,13),(9,353). For a pair in the closed cone, round its two nonnegative ray coefficients down to multiples of d. The two residual counts total <648d, and all bottom nodes share one layer while the main chains share d layers, irrespective of their two different arities. The mixed inverse prefactor is at most L^(d+1)4^(648d). These estimates also cover empty pools: an empty cap is not needed, since the singleton in dimension zero suffices.

The 29-point signed fiber is obtained by pulling the weighted pure-252 scalar cap back through the star coloring and summing over isolated-letter placements. For each physical sign class this costs the pure-252 prefactor once. The 83-point signed fiber uses the pure-641 scalar cap, two separate 29-fiber pools and isolated placements. Its inverse prefactor is L^d 4^(640d) times (L^d 4^(251d))^2. The outer marked alphabet uses both signed 83-fiber pools and the zero fiber (loss L); the ordinary active fibers are already caps. Inserting the mixed scalar cap therefore gives a genuine filler in the actual open coordinates of a record with counts A,B, of size ≥X^A Y^B / C where

    C = L^(7d+2) 4^(2932d),
    X = (48+2(12+44s)v)p,    Y = 128q.

Indeed 7d+2=(d+1)+2d+4d+1, and 2932=648+2·640+4·251. This constant depends on the fixed round and seed only. Every record may choose its own finite sample, translate dimensions, fiber caps and ordering: the outer synchronization theorem forces a zero-sum triple to have the same record before recovering its open positions. Repeated triples establish disjointness. Thus finite choice over all in-cone records and union of their disjoint caps is legitimate. There is no need to pigeonhole a common composition, or to choose a single sample across different records, and no polynomial-in-depth loss is charged.

## 2. Exact integer scaling of the physical inequality

Write K(X,Y) for the nonnegative matrix with entries Σ_k c_ij,k X^k(64+Y)^(164−k) using the independently reconstructed Linge coefficients. Let K0 be the unrounded main, and KA,KB the two unrounded cone tilts (X t^(−353),Y t^9) and (X t^13,Y t^(−273)), t=1000001/1000000. For any n, the disjoint in-cone filler union of cardinality N_n in dimension 1180n gives

    (K0^n)_00 ≤ (KA^n)_00 + (KB^n)_00 + C N_n.

A record violating a cone inequality is inflated by the corresponding tilt; adding the bad mass twice is conservative. All coefficients are nonnegative, and 64 is not tilted.

For each matrix u=0,A,B choose positive rounded rational weights x_u=a_u/b_u, y_u=c_u/d_u. The main rounds both weights down, tails round both up, so K(x_0,y_0)≤K0, KA≤K(x_A,y_A), KB≤K(x_B,y_B) entrywise. Write D_u=(b_u d_u)^164. With numerator entries

    S_u,ij = Σ_k c_ij,k a_u^k b_u^(164−k)
                  (64 d_u+c_u)^(164−k) d_u^k

we have S_u/D_u=K(x_u,y_u) exactly. Put D=D_0 D_A D_B, and write the target in lowest terms T=P/Q. Let H=Q^1180 D and J=P^1180 D. Define the three integer matrices I_u=Q^1180(D/D_u)S_u. Thus I_u/H=K(x_u,y_u) and J Q^1180=H P^1180 exactly.

For nonnegative matrices entrywise order is preserved by every matrix power: induction follows by summing products of nonnegative entries. Scalar multiplication commutes with powers. Substitution into the above physical inequality and multiplication by H^n therefore gives

    (I_0^n)_00 ≤ (I_A^n)_00 + (I_B^n)_00 + C H^n N_n.

This is precisely the integer constant-loss premise needed by the strict finite extraction bridge. The same argument works at n=0. The public directed interval proof is an alternative spectral comparison using the same physical weights; it need not be repeated to derive this integer transfer.

## 3. Scope and status

The ordinary transfer is derived relative to Lu's published grouped-node/geometry facts and the verified literal synchronizer/count certificate. No new endpoint is asserted: the preferred six-round candidate is Lambda > 2.2296496060029718, and the four-round competitive candidate is Lambda > 2.229649606000. The latter can start at the 9-point seed and need not assume Linge's numerical endpoint. Both remain author-side candidates pending actual contributor review. This supplement is not a native receipt, independent verification of Appendix C, kernel proof, human attestation, catalogue submission, or NSF record count. Exact formal source-law/recovery binding, physical integration and independently admitted native execution remain pending. No third-party source dataset is included.
