# P161 cross-process shard custody — conditional research note
December 12, 2026. Zach Sparks, falsIF.ai; GPT-6.2 assisted. **No new upper bound, catalogue submission, or independent verification is claimed.** Current comparator: G. Du's catalogue-listed 1.77966891* (PR #717). Our historical 1.779706022902 conditional candidate was overtaken. This work extends the [P161 exact arithmetic bridge](https://github.com/zpsparks2026/optimizationproblems/tree/e74ebc569b028e2c0cfa2b637fd6a41e97dbd655/research-artifacts/falsifai-10a/p161-exact-bridge) for the five-variable threshold attributed to Junyu Ren by Bo Peng (arXiv:2610.24417v1). The new adapter and synthetic test data are our own work; no competing data redistributed.

The arithmetic bridge originally had in-process shard merging but no independently replayed cross-process transport. This supplement binds the actual consumed ordered V records and A,C,lin profile to exact byte commitments, enforces complete ordered coverage and cell/width/mass guards, rounds only after aggregation, and emits the pinned composition parser's required header. A separately reviewed, externally pinned manifest and source-matched executor are still necessary. Hashes establish custody relative to that pin, not authenticity by themselves or correctness of the FFT or production matrix.

## Reproduction
Retrieve aggregate.hpp (Git blob 8c90d8f1b6cd15ffcf75e424c90ee16a97c81da5) as kgagg.hpp and compose.cpp (blob db99667b60f13d2c2019a66aeaf687b85c6856b7) from the linked public arithmetic bridge; both byte identities were verified. Then run:
```sh
g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all fixture.cpp -o fixture
g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all compose.cpp -o compose
python test_os.py
python test_compose_os.py
g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all bound_fixture.cpp -lcrypto -o bound_fixture
python test_bound_os.py
python test_stream_shape.py
node test_merge.js
```
All OS commands except the final standalone JS unit-test script were actually run locally; the final script was executed as the equivalent JS isolate body, with 61 synthetic controls and 20 rejected invalid inputs. See individual receipts for precise scope. Actual bound adapter run: 27 synthetic cases, 69 separate producer shards, 493982 retained cells, 10 rejected controls, and byte-identical output against monolithic pinned C++ aggregation and composition. Actual full-dimension structural test: N=1401,M=2100, 492102 cells, eight deliberately fabricated cancelling accumulator inputs, 120747982 profile bytes and 112201764 shard bytes, late corruption rejected without stdout; 15.09s and 903712 KiB peak RSS. **The 2208151 pair count is structural coverage only, not computed pair evidence.** The OpenSSL dependency was locally tested, not admitted natively.

Production primitive/FFT arrays, actual pair arithmetic, independently admitted receipts and underlying 70-energy/tail validity remain unresolved. No complete production head, new numeric bound, native falsIF.ai certification, Governor release or NSF record count. Category C only.
