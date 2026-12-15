# Exact physical record generating polynomial and cardinality transfer

Zach Sparks / falsIF.ai, GPT-6.2 assistance. December 14, 2026 Central (December 15 UTC). Ordinary mathematical proof supplement and local exact computation. Neither target 2.2297185 nor 2.2297192 is asserted to be independently verified, natively admitted, kernel-certified, Governor-released or submitted to the catalogue.

## Exact record count, not a numerical spectral search

Let K(t) be the 2 by 2 matrix whose (s,u) entry sums t^m 2^j over admitted numbered 28-row closed walks with erased inlet s and complemented erased outlet u. Here m is the number of marked retained seven-dimensional sites and j is the number of ordinary scalar sites. The 28 rows have exactly 138 retained seven-dimensional sites and 28 scalar sites: two of 140 seven-dimensional sites are erased. Let c_{su,m} be the coefficient of t^m. The two internal roots are summed separately; they do not produce multiplicity of a physical record, because the first numbered row determines the internal root. The previously proved two-hole synchronization ensures injectivity of the retained layout of a whole chain of macros with external state 0 (take two copies of one layout and one of the other). The code does not assume a macro with free external ports is injective.

For n macros set a_A=[t^A](K(t)^n)_{00}. Each path with A marked sites has exactly 138n-A ordinary sites. For a fixed ordinary active count B, choose the B active positions; each of the other ordinary sites has 64 isolated labels; each ordinary scalar has two labels, already included by 2^j. Therefore the exact number of records in that composition is

    R_n(A,B)=a_A * binomial(138n-A,B) * 64^(138n-A-B).

Proof: expand the product over ordered paths, then the independent choices of ordinary isolated versus active positions and their labels. Scalar marked slots have a single fixed value. Active and marked seven-dimensional slots are open and are not counted by their possible fillings here. Distinct complete records have distinct physical layout/tag pairs under the pinned record-recovery theorem. Consequently their separately chosen filling caps are pairwise disjoint and their union is a cap. If every in-cone record has a filling of size >= c X^A Y^B, for a uniform c>0 independent of A,B,n, then there exists a genuine cap C in F_3^(994n) satisfying

    |C| >= c * sum_{9B<=718A, 6A<=137B} R_n(A,B) X^A Y^B.

This is a finite cardinality sum, not an assumption that a maximum in some composition must be shared among the different records. It needs the actual pinned filling and recovery theorems, not merely the coefficients.

Summing over B gives the exact unrounded transfer matrix with entries sum_m c_{su,m} X^m(64+Y)^(138-m)/f^994, with f=5573/2500. For the complement of the cone, multiply X,Y by t^-718,t^9 or t^6,t^-137 respectively, t=100001/100000. In either excluded half-plane the corresponding multiplier exceeds one. Use unrestricted closed paths for these two upper matrices. All coefficients are nonnegative, so entrywise lower and upper rounding preserve the inequalities for all powers. This identifies the actual weighted record sum with the already published outer spectral argument; no new price selection.

## Exact computation

record_poly.cpp uses a forward score-state DP and packs the entire marked-count polynomial in one integer with radix 2^192. Each step shifts by 192m bits and then by 0 or 1 for its scalar multiplicity. At any stage, there are at most 27 row choices and 2 scalar choices per step; every coefficient (even after summing the two internal roots, since the first row determines the root) is <=54^28<2^192. Hence no carries contaminate coefficients. Blocked paths occupy a separate absorbing state and all remaining closed paths are filtered by their original two score thresholds. The packed recurrence is an exact generating-function identity, not interpolation or probabilistic recovery. The output has eight arrays of 139 nonnegative coefficients (admitted and unrestricted, all four cells); both executions were byte identical.

verify_record_poly.py independently computes backward modular transfers at two evaluation points for each of eight cells (16 checks). Those are corroborating tests, not by themselves proof of coefficient equality. For both previously frozen price tuples, it also independently bounds the actual unrounded entries by directed interval products, using floor/ceil on denominator 2^96 for each of the 138 seven-dimensional and 28 scalar factors. It verifies all four admitted entries strictly above the previously rounded-down entries, and all eight unrestricted tilted entries strictly below the previously rounded-up entries. All 24 exact cross-multiplications have positive integer margins. This confirms the orientation, normalization and outer transfer interface without rerunning the price search. Four controls reject port swap, removed admission, omitted scalar multiplicity and shifted scalar normalization. Small in-cone count tests at n=1,2 have 8055 and 32220 nonzero composition pairs; the universal count identity is proved above, not extrapolated from them.

Reconstruction inputs:
- alternate_standalone.py at https://github.com/zpsparks2026/optimizationproblems/blob/8e361dfc6896ddfbefcf2c4627e0a6d675da811d/falsifai-research/c4a-cap-set/ab-two-hole/self-contained-review/alternate-standalone/alternate_standalone.py ; SHA256 ab5b197715bed54ed58ad65565af1e43a4c905fbb43eadd89638ea6673e17cb0
- gu_results.json: generate with python3 frontier_check.py > gu_results.json (put it beside the hash-pinned alternate_standalone.py). The pinned checker, not its output file, is at https://github.com/zpsparks2026/optimizationproblems/tree/2fa4a2238703e58c1476b89f1d4107f36be10d8a/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer ; SHA256 b58b84815b1a42aa59c81d9e80e8f660f5a00b239b151deb142dbb6bc65f98bc.

Use Python 3 with assertions enabled and a C++17 compiler with Boost multiprecision headers. Run:
    
    python3 -c 'import ast; t=ast.parse(open("alternate_standalone.py").read()); print(*next(ast.literal_eval(n.value) for n in t.body if isinstance(n,ast.Assign) and any(isinstance(x,ast.Name) and x.id=="ROWS" for x in n.targets)))' > rows.txt
    g++ -O3 -std=c++17 record_poly.cpp -o record_poly
    ./record_poly < rows.txt > coefficients.json
    python3 verify_record_poly.py alternate_standalone.py gu_results.json coefficients.json > verification.json
    sha256sum coefficients.json verification.json

The exact expected SHA256 values are 37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840 and 78b44f634d95d6fd68fa2cf9794486675b8b00674ff8b53893996550daa725d2. The compiled C++ executable is not redistributed; the prior row source and original third-party source tables are not copied. This source-specific supplement should be read with the record-gluing note at commit e3ae2cb5b281ada96afe16a7f4b1e2331c5f4102 and the forest-transfer note at afd29cf4b5cb7eed8ae15129e2dbfe56f8503c33. Credits: Lu (geometry/filling), Lin/LaVerdi/DEGKM (row gadget), Wu/deletfsi (alternating scores/flag table), Alex Gu (simultaneous node law), Zach Sparks/falsIF.ai with GPT-6.2 (two-hole construction and exact transfer certificates). This is C-route conditional evidence. Current comparator 2.229710563*; unstarred 2.229671139787. A human contributor must review and verify AI-provided information before upstream submission, per https://github.com/teorth/optimizationproblems/blob/main/CONTRIBUTING.md#ai-use-policy. No such attestation exists. Independently admitted native kernel work remains outstanding.
