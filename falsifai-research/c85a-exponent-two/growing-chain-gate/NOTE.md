# Polynomial range gates and obstruction to growing partial-isometry deflation chains

Zach Sparks (falsIF.ai), 15 December 2026. Developed with GPT-6.2. Scoped analytical research note, not a new catalogue bound, independent certification, or Governor release. Claim-specific native execution pending. Original finite algebra checker is supplementary.

## 1. Polynomial range criterion (arbitrary bounded operators)

Normalize a nonzero source X so ||X||=1, rescaling D reciprocally. Put E=[D,X]-I, eps=||E||, P=||D||. For any complex polynomial p(z)=sum a_j z^j define L_p=sum_{j>=1} j |a_j|. The Leibniz rule gives exactly

    [D,p(X)] = p'(X)+R_p,
    R_p = sum_{j>=1} a_j sum_{i=0}^{j-1} X^i E X^(j-1-i),
    ||R_p|| <= eps L_p.

Let K=ker p(X), and let Q be the orthogonal projection onto ker p(X)*, i.e. the complement of the closure of ran p(X). Then Q[D,p(X)]P_K=0, so

    ||Q p'(X) P_K|| <= eps L_p.                        (1)

Also ||p'(X)|| <= 2P ||p(X)|| + eps L_p. For any unit f,g the more robust approximate range version is

    |<g,p'(X)f>| <= P (||p(X)f||+||p(X)*g||) + eps L_p. (2)

No closed-range or finite-dimensional premise is needed. For p(z)=z^k the range condition is ||Q X^(k-1) P_ker X^k|| <= eps. This detects obstructions distributed along a whole chain, rather than a single residual block. It is a necessary screening condition, not a sufficiency theorem.

## 2. Growing deflation chain

For any nonzero Hilbert space H, integer n>=2, and contraction Y on H, let S=(I-Y*Y)^(1/2). On H^n let e_j be the isometric inclusion into block j and define

    V e_1 = e_1 Y+ e_2 S,
    V e_j = e_(j+1) (2<=j<n),
    V e_n = 0.

All nonzero column maps are isometries with mutually orthogonal ranges, so V is a partial isometry of norm one. No commutation between Y and S is assumed. The candidate Y and n may both vary with eps.

Write W=V^(n-1)e_1. Its rows are Y^(n-1), S Y^(n-2), ..., S. The Gram matrix telescopes:

    W*W = (Y^(n-1))*Y^(n-1)
           + sum_{j=0}^{n-2} (Y^j)*(I-Y*Y)Y^j = I.

All other columns of V^(n-1) vanish. In particular V^(n-1)e_2=0, V^(n-2)e_2=e_n (also for n=2). Thus Q=I-WW* is the projection onto ker(V^(n-1))* and

    e_n* Q e_n = I-SS* = Y*Y,
    ||Q e_n|| = ||Y||.

Apply (1) to p(z)=z^(n-1), and restrict the kernel input to e_2 H. For every bounded D,

    eps >= ||Y||.                                      (3)

The apparent high-order factor Y^(n-1) in the top row does not control the full terminal leakage: the other rows retain the first-order defect.

Moreover V^n = W Y e_1*, so ||V^n||=||Y|| and ||V^(n-1)||=1. The norm inequality for p(z)=z^n gives

    n <= 2||D|| ||Y|| + n eps.

Combining with (3), for every 0<eps<1,

    ||D|| ||V|| >= n(1-eps)/(2eps).                    (4)

If Y=0, eps>=1 from the same power inequality. Equations (3)-(4) are uniform in all n, Y, H, D and allow noncommuting coefficients. In particular no increasing length of this simple one-feedback deflation chain yields polylogarithmic cost. This strengthens the fixed-source obstruction only for the specified geometry; it is not a universal bound on varying partial isometries.

## 3. Near-chain redesign

For any normalized source X (||X||=1) on the same space with ||X-V||<=delta, and P=||D||, the error for V is at most eta=eps+2P delta. The derivations above give ||Y||<=eta and n<=2P||Y||+n eta, even if eta>=1. Therefore

    eps+2P delta >= n/(2P+n).                         (5)

If P<=C n for a fixed positive C and eps tends to zero, any such normalized redesign must be at operator-norm distance at least order 1/n from the chain. Explicitly delta >= [1/(2C+1)-eps]/(2 C n) when the numerator is positive. This is a necessary condition and does not construct the desired logarithmic witness.

## 4. Reproduction, comparator and limitations

Run node check.js, exact arithmetic in F_1009. Rational orthogonal rotations and distinct Pythagorean pairs produce noncommuting Y,S. The checker tests actual powers, Gram and terminal projection identities, the general polynomial commutator identity on arbitrary D, and rejects wrong-isometry and false terminal-inclusion controls. Finite-field checks are algebraic regression, not operator-norm or independent proof certification.

The polynomial Leibniz rule is classical (cf. Wintner–Wielandt and Tao, *Commutators close to the identity*, JOT 82 (2019), https://arxiv.org/abs/1805.11131); no priority claim for these elementary consequences. The direct precursor is our [partial-isometry note](https://github.com/zpsparks2026/optimizationproblems/tree/e11eabb4c9cb0ec3dcc1445c7a0e4b49d602a110/falsifai-research/c85a-exponent-two/partial-isometry). The catalogue as rechecked December 15 lists our exponent 2* (historical PR681), and unstarred bounds 1 and 4: https://teorth.github.io/optimizationproblems/constants/85a.html. Röhrig's open PR803 claims exponent one via fixed K bounds 1+2/K; its exact O(log(1/eps)) endpoint remains open: https://github.com/teorth/optimizationproblems/pull/803. This note neither improves the catalogue exponent nor establishes the endpoint. No third-party source code/data redistributed.

Next: investigate feedback distributed across internal columns, rather than lengthening the isolated shift chain. Apply (1)-(2) before undertaking expensive optimization; avoid a mere small perturbation of this chain at linear cost. Continue independent native admission/replay of the historical exponent-two proof.
