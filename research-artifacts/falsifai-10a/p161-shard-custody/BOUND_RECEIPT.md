# Bound pair/profile custody adapter (local diagnostics; not native)

The original exporter took an externally asserted pair digest. The new BoundShard constructs the exact canonical JSON pair stream incrementally from each successful add(i,k,V), computes SHA256 using OpenSSL EVP, and cannot export a partial or poisoned shard. The profile digest is computed from the actual A,C,lin, with zero-mode/parity/width guards. The profile object must remain alive and immutable during the call chain; execution and source provenance, actual FFT accuracy, source-bound production matrices, independent executable identity and manifest review remain outside this adapter. The expected pair hash in the fixture is independently recomputed from deterministic synthetic input bytes by Python, never copied from the output. Producer executable hash is independently computed by the driver. This establishes byte custody, not a mathematical proof of production coefficients.

Local compile: GCC 14.2.0, OpenSSL EVP pkg-config 3.5.7, node v22.16.0, Python 3.13.5:
```
g++ -std=c++20 -O3 -Wall -Wextra -Werror -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all bound_fixture.cpp -lcrypto -o bound_fixture
python test_bound_os.py
```
Both exit 0; compile 5.66s/508532 KiB, test 4.20s/169356 KiB. All 69 separate shard records across 27 synthetic configurations passed independently computed profile/pair digest checks; 493982 cells match the monolithic pinned C++ output, and composition matches byte-for-byte. The N=1401 case uses M=0; no M=2100 production execution. Ten red controls rejected without stdout, including poisoned ordinal and false pair digest. Same full-degree synthetic output SHA256 as prior. OpenSSL dependency is not independently admitted in native environment. No new paid compute, publication claim, native receipt or release. 
