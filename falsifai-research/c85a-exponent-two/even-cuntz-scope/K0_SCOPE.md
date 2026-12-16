# Odd unit-class torsion and the intrinsic two-color obstruction

Zach Sparks (falsIF.ai), derived with GPT-6.2, December 16, 2026. Companion to NOTE.md, conditional on its inherited path-balanced/TAIL bounds. No new catalogue result, independent verification, kernel certification or Governor release.

## A positive corollary using standard projection theory

Let A be a nonzero unital purely infinite simple complex C*-algebra. If the K0 class of its unit has finite odd order p (including order one when the class is zero), then A has a complete family of m=p+1 isometries, with m even. Indeed the unit is properly infinite, so choose m orthogonal isometries, and retain the first m-1. Their ranges are orthogonal, and q=1-sum_(i=1)^(m-1) S_i S_i* is nonzero because it contains the reserved last range. Its K0 class is

    [q]=[1]-(m-1)[1]=[1].

By the standard nonzero-projection equivalence theorem in purely infinite simple C*-algebras (Cuntz, K-theory for certain C*-algebras, Ann. of Math. 113 (1981), 181–197; see also Rørdam, Larsen and Laustsen, An Introduction to K-Theory for C*-Algebras, Exercise 5.7), q is Murray-von Neumann equivalent in A to 1. Thus there is S_m' with (S_m')*S_m'=1 and S_m'(S_m')*=q. The first m-1 isometries and S_m' form the required complete family. Apply NOTE.md to obtain the same conditional O_p(s(log s)^2/log log s) bound in A. No nuclearity, UCT or separability is used. Conversely, a complete even family implies (m-1)[1]=0, so in this class the criterion for existence of some complete even family is exactly finite odd order of the unit class. This is a consequence of standard projection theory, not a new K-theory result.

## Intrinsic obstruction to the two-color graph, even without full matrix amplification

Let P,Q be complementary projections of a nonzero unital C*-algebra. Suppose there are d partial isometries from P to Q with orthogonal ranges exhausting Q and d from Q to P exhausting P (initial projections P and Q, respectively). This is exactly the two-color child-range relation in the interlaced cylinder graph, before using any full matrix embedding.

In K0(A) one has [Q]=d[P] and [P]=d[Q]. Adding gives

    (d-1)[1]=(d-1)([P]+[Q])=0.

For d=2K even this annihilator is odd. Hence no such exhaustive two-color realization exists in an algebra whose unit class has even finite order or infinite order. This includes the odd-arity O_m (m>=3 odd) and O_infinity with their canonical units, respectively. The matrix-source parity obstruction in NOTE.md is therefore not an artifact of embedding the finite color factor M_2: even if one implements the graph in corners without full matrix units, its regular exhaustive child relations impose the same odd torsion constraint.

The obstruction is to this exact graph only, not to the near-logarithmic bound in any algebra by another method. A future broader extension requires changing the regular child relation or including other projection classes and actually proving the nonlinear coefficient matching and norm transfer on the changed graph; dropping a defect projection is not allowed. The earlier general properly infinite exponent-two construction remains the defensible fallback. No novelty, independent priority, native execution or external proof verification is asserted.
