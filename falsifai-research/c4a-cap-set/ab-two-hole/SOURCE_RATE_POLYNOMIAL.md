# Denominator-free source-rate transfer for the two-hole cap-set candidate

Zach Sparks / falsIF.ai; GPT-6.2 derivation and local exact replay, 2026-12-14 UTC (December 13 Central). Scoped mathematical supplement, not an independently verified record or a full native receipt. No new capacity digits.

## 1. Universal rate monotonicity including the normalized bottom-node ratio

Fix positive rational z,s,v,p,q, beta=z/3, D=12+44s, N=48+2Dv, x=(4+4z)/N, y=1/16. For a node b let e_b and B_b be the one-zero and all-nonzero acceptance lower bounds, respectively. From Lu's equation (A.1) the strict price test at positive h,t is equivalent to positivity of

    beta e_b t h + beta^2 e_b B_b - h^2.

This is nondecreasing in each nonnegative acceptance-rate coordinate, for fixed t,h. The first three tests (arities 252,641,144) therefore pass with the actual source rates whenever they pass with their printed floors.

The mixed second-ray test (arity 182) appears to have a complication: its input uses the normalized bottom-node ratio B_183/[e_183(3x+180y)], which is NOT nondecreasing in e_183. One cannot replace the two rates by floors in this ratio and claim a lower bound on the ratio itself. The correct argument avoids that inference.

Put U=beta e_183(3x+180y), V=beta B_183 and K=p^9 q^718. The source comparison is K/U^3 < H_182(3V/U+178y), where H_182 is the positive characteristic root from Lu's Section 5.3. Since U>0, multiply (A.1) by U^6. The exact equivalent condition is

    K^2 < beta e_182 (3 V U^2 + 178 y U^3) K
          + beta^2 e_182 B_182 U^6.                  (P)

Every coefficient of the right-hand side as a polynomial in the four acceptance rates e_182,B_182,e_183,B_183 is nonnegative. For fixed positive prices and seed, it is coordinatewise nondecreasing by monotonicity of nonnegative multiplication and addition. Therefore any strict positive margin obtained with the printed floors remains strict for all actual rates above those floors, even when the normalized ratio decreases. This proves the source-rate substitution for all four price comparisons without assuming a global affine coloring or a separate inequality on R0. It is an ordinary universal algebraic proof, not extrapolation from a sample.

This also isolates the source's two simultaneous bounds: the same randomized node law must deliver both lower rates. The argument does not permit combining two incompatible laws or replacing an unproved alternate law by the original one.

## 2. Strict slack and pooled-length lower bounds

The source uses all-length cap estimates at strict rates, with a constant independent of length. If an endpoint convention in the nested fiber merging is in doubt, the four strict inequalities have an open neighborhood in the positive variables. Choose s'<s and v'<v sufficiently close, define D'=12+44s', N'=48+2D'v', and p'=Np/N', q'=q. Then N'p'=Np=X and 128q'=128q=Y exactly. All four strict inequalities persist by continuity of the displayed rational expressions on the positive domain. If needed, choose further arbitrarily small discounts to the component fiber lower bounds, compensating p in the same way. The strict chain tests allow a slightly greater intermediate rate, so product padding supplies a positive uniform constant at the chosen strict lower rate. No changing of the certified X,Y, transfer matrix, or target is needed. The constant depends on the fixed prices/seed, not on outer length or record order. This addresses a strict-versus-endpoint use of the source result; it does not independently establish the source node law.

## 3. Exact replay

The primary first round uses z=2.229206468135 and target 2.2296877; the second uses z=2.229673076 and target 2.2296884. The source's final theorem establishes a strict bound above 2.229206468135675727981404, and the second seed is below the first output. Lu's Table 2 gives the five printed floors used here. See https://arxiv.org/html/2611.30110v1, Lemma 5.1, Proposition 5.2, Theorem 1.1 proof and Appendix A.2. The actual frozen prices and existing transfer inputs are taken from our pinned alternating_exact.py at 7fd9c9f918e18bc9d8dc9eaca20f16383e0f3898; no competitor code or source tables redistributed.

Run:

    python3 price_polynomial_check.py > replay.json
    cmp replay.json price_polynomial_results.json

Eight strict price tests pass, and exact rational equality between the normalized and denominator-cleared fourth margins is checked in each evaluation. Eight inflated-price controls and two bottom-nonzero-rate shrink controls reject. The latter detects the invalid inference that an increased ratio V/U alone suffices. The 2,048 rate-corner checks check componentwise order only, NOT 2,048 independent full price computations; the universal polynomial argument proves monotonicity. An initial attempt to recompute all huge fractions at every corner timed out after 45s; the redundant computation was replaced by the direct algebraic proof and exact base/negative controls. Clean standalone replay then completed in 1.64s and reproduced the JSON byte-for-byte.

Executed checker SHA256 2280ef4dd932b0f8691e3c60520c25ebf666bbd9f935b6adb6b10a43e8ad5d95; result SHA256 7c977b70a7aa5279ef55af153ca11cecf026574f71551f8ec028cc19d97fe94d. Git blobs 290eeba887e895c721e7732659b1230d7604bf44 and ae6dc0bfa3182657f0905585d3698a9700961cbb. Local arithmetic is not a native falsIF.ai receipt, independent review, or Lean proof.

## 4. Immediate human-review route

The shortest competitive citation-relative proof is the first round; the second is a linked application. Read the pinned PROOF.md for the actual row definitions, compatible closed triples, complementary two-hole path proof, binary-word-to-physical gluing, positive transfer matrices and tilted tails. This supplement explicitly resolves the source-floor substitution and endpoint concern. Review the exact code and source assumptions, especially Lu's Proposition 2.3(1), Lemma 5.1 and Proposition 5.2, and check the actual source credit and comparisons. The cited theorem supplies a uniform filling lower bound on the physical alphabet conditional on the established strict prices and synchronized records. Independent reconstruction of the entire source theorem and kernel checking remain higher-assurance work, not automatic ordinary-proof prerequisites. The separate walk and physical workers are preserved; this supplement does not independently verify their native proofs.

Current catalogue checked December 13 Central: 2.22967738323 starred, 2.229671139787 unstarred (https://teorth.github.io/optimizationproblems/constants/4a.html). The primary and first round remain numerically competitive, as does the alternate 2.2296864 candidate; the alternate has its own grouped-node rate dependencies. The old 2.2296496060029718 candidate is overtaken. The upstream contributor policy requires actual human review of AI-provided information and references; no such attestation is known, so do not submit or claim acceptance on behalf of a human yet. This is a public scoped proof supplement, not a catalogue entry, record claim, new NSF record count, Governor release, or completed native verification. Source credit: Lu, Linge, LaVerdi, DEGKM and deletfsi, as in the pinned proof.
