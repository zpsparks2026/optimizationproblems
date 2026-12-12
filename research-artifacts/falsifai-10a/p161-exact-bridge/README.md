# P161 exact arithmetic bridge — conditional research note, 2026-12-12

**No new Grothendieck upper bound or record is asserted.** Zach Sparks, falsIF.ai; GPT-6.2 assisted. The currently catalogue-listed comparator is G. Du's 1.77966891* (Tao #10a, PR #717). Our earlier 1.779706022902 conditional candidate is numerically overtaken. This new degree-161 P candidate uses the threshold credited to Junyu Ren by Bo Peng, arXiv:2610.24417v1 (CC BY 4.0). The polynomial and arithmetic subroutines here are our own research outputs; no competing source data were copied.

The package gives a conventional universal rounding-transfer proof, exact bounded integer aggregation and polynomial composition with compiled synthetic controls, and exact rational conditional scalar and primitive-error gates. The public predecessor is the [conditional tail note](https://github.com/zpsparks2026/optimizationproblems/tree/70dd5b95a1e6218049b0fb59de3c713868097a73/research-artifacts/falsifai-10a/preprocess-tail), including exact candidate161.json and the conditional N1401 tail 0.000000306526838703. The full production primitive arrays, pair FFT output, all authenticated shard manifests, actual Hermite matrix and outward head have NOT been obtained by this package. The underlying energy and source-binding premises remain to be independently reviewed. Internal source pin descriptions in the mathematical notes specify the necessary interfaces; they are not a public claim that the upstream production program is fully available or executed.

## Reproduce the actual scoped tests

Requires GCC 14.2 or compatible signed __int128 C++20 compiler, Boost multiprecision headers, and Python 3.13 (stdlib). Run in this directory:

    g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all compose.cpp -o compose
    g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all aggregate_driver.cpp -o aggregate_driver
    python test_compose.py
    python test_aggregate.py
    python primitive_bridge.py
    python closure.py

Actual sanitizer-enabled builds and tests were performed locally; test timing is host-dependent. Composition: 56 independent Fraction cases, full synthetic N1401 shape (492102 entries), four prefix and two full sparse checks, eleven malformed inputs rejected. Aggregate: 60 Fraction cases, 61 shard invariance checks, six-pair synthetic N1401 shape, 957 Fraction cell checks, four prefix controls, ten malformed inputs rejected; synthetic aggregation-to-composition pipeline passes. Four exact scalar one-unit threshold controls pass. These are tests of finite subroutines, not a production certificate.

The scaled composition error is <1.129e-13 for any admitted input matrix; normalized primitive-to-matrix error <1e-10 is a conditional analytical interface, not an actual receipt; scaled FFT plus aggregate budget <4.1133e-8 is conditional on the stated actual pair and norm guards. Read PROOF.md, AGGREGATE_PROOF.md, PRIMITIVE_BRIDGE.md and TRANSFER.md. Native falsIF.ai validation, independent human review, full Lean/kernel certification and Governor release are not obtained for this candidate. No catalogue submission or NSF record count. This is a Category C research note, not a complete reproducible bound under the asterisk route.
