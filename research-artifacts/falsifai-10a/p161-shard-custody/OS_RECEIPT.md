# OS integration receipt, 2026-12-12

Independent transport only, not a production head calculation. The pinned C++ aggregate header and P161 compose source were reconstructed byte-identically after raw.githubusercontent.com DNS failure; Git blob identities 8c90d8f1b6cd15ffcf75e424c90ee16a97c81da5 and db99667b60f13d2c2019a66aeaf687b85c6856b7, SHA256 0906a7b9d540e395d26abdd9fc9ab5592887873e3b98cede2559ab449832b014 and 4a5a3688d6c45ef7f2df608ceba471fd9596e0f8f3ba0ce6b34bf88253a6f410. Retrieve those exact blobs as kgagg.hpp and compose.cpp; do not substitute source. The prior JS core and rows-only CLI were reconstructed with matching SHA256. The actual composition parser needs N and retained count before rows; merge_compose_cli.js adds this required header, leaving prior rows-only CLI unchanged.

Commands (GCC 14.2.0 Debian, Node v22.16.0, Python 3.13.5):
```
g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all fixture.cpp -o fixture
python test_os.py
g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all compose.cpp -o compose
python test_compose_os.py
```
Actual exit 0 all four. compile 4.94s / 482584 KiB; first test 2.73s / 168184 KiB; compose compile 1.55s / 120936 KiB; integrated test 3.65s / 169932 KiB. Each test exercised 27 synthetic configurations, 69 separate producer shard outputs and 493982 retained cells, including N=1401,M=0 with 492102 slots. Eight red controls per test rejected without stdout. Monolithic pinned C++ finish and independent JS merger output matched byte-for-byte; direct composition outputs matched in all 27 configurations. No claim of M=2100 production execution or independent evidence admission. The exporter accepts external hash strings; it does not hash/attest the actual computation stream itself. The fixture derives its actual input bytes separately from deterministic test data, NOT a production executor. A genuine reviewed executor must bind the actual ordered pair stream and source-matched A,C,lin, executable, and receipts to independently pinned manifest. The locally constructed test pin is not independent admission. No native, Governor, record or resource claim.
