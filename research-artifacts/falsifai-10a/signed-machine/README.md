# Signed-machine arithmetic: actual C++ compiler diagnostic, 11 Dec 2026 local / 12 Dec UTC

Zach Sparks · falsIF.ai · GPT-6.2 assisted.

Scope: P3/P4 primitive integer arithmetic of our conventional producer, not an independent regeneration of any energy row, a complete Lean theorem, native falsIF.ai receipt, or release. Frozen candidate unchanged: K_G^R < 1.779706022902 (C, conditional).

## Exact source custody

Source commit e6899677c7873604a19d02739eaa3164f0e6ab73, path research-artifacts/falsifai-10a/conventional/integer_p4.cpp, Git blob 3915ddcb8e9b116e43f86b2458b52ff791e0620a. Extract the prefix before the literal I arctan( and the block from Z fromW( until vector<vector<C>> local(). The two segments concatenate to exactly 1949 ASCII bytes; independent Git SHA-1 recomputation of the full source and excerpt agreed with the connector and local git hash-object respectively. Excerpt 0a2a9eea4da3a697266a0bb1fa8e6da6568c1736; SHA-256 c3f31b8b68162dc62bd34fa6694e9427772de87178f543016d9c9288e06fe832. The harness Git blob a6228fbf7653e4a08bb683fc9f1ccd4af1428deb matches the actually compiled local file.

## Universal arithmetic argument (not inferred from tests)

Let S=2^80, U=2^56, T=S/U=2^24. Endpoints l,h represent the closed real interval [l/S,h/S]. For positive integer d the GMP floor q satisfies dq<=a<d(q+1), including a<0, and ceil(a/d)=-floor(-a/d). Thus rat encloses the exact rational; signed quantization q=floor(z/T) gives qT<=z<(q+1)T. Addition and subtraction are exact extrema; products of two bounded intervals have their minimum and maximum at the four endpoint products, and division by an interval not containing zero likewise uses endpoint extrema (negative denominator reduced by negating both operands). Floor and ceil are applied after scaling. The square has minimum zero precisely when the interval contains zero, otherwise the nearer endpoint square, and maximum the larger endpoint square. For the nonnegative root use the integer floor sqrt(l S), and ceil sqrt(h S), with the latter incremented iff the square is strictly less than h S. Both are outward.

For shift, write the signed C++ quotient q0 by positive U using truncation toward zero, remainder r0 with |r0|<U. When x<0 and r0!=0, the Euclidean floor is q0-1; otherwise q0. The subtraction cannot overflow a signed 128-bit integer: U>1, so |q0| is at most 2^71 and the increment in magnitude is at most one. The returned long is guarded by LONG_MIN<=q<=LONG_MAX. This implements floor(x/U) without assuming arithmetic right shift of signed values. For fromW, negative x uses -(x+1), which is representable even for x=-2^127, then adds one in unsigned 128-bit arithmetic; the result is exactly |x|. The two uint64_t words are its base-2^64 expansion, least significant word first, native endian within words, no nails; mpz_import reconstructs |x| exactly and the sign is restored. No sign-conversion overflow occurs for this function. The earlier source-matched global range proof ensures actual partial dot sums and recurrence inputs are inside signed 128-bit range; this diagnostic does not repeat those calculations.

A generic domain issue remains: powi has a signed int exponent and no explicit nonnegative assertion. Negative n is outside the repeated-squaring proof domain and on this compiler arithmetic right shift can make the loop nonterminating. The actual call sites use exponents in the pinned nonnegative keys and Bell arrays (profiles.inc blob 07c2e2f9e516786f821223895fb7db1c1e0f2e86) or literal 3, so this is not a counterexample to the frozen candidate. Recommend assert(n>=0) at the next independently reviewed source revision; do not silently modify the pinned production code. Tests intentionally keep assertions enabled.

## Actual compiler execution

Linux x86_64 LP64, GCC 14.2.0, libgmp-dev 6.3.0. Compile and execute:
```sh
g++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all test.cpp -lgmpxx -lgmp -o test
/usr/bin/time -f 'elapsed=%e max_rss_kib=%M exit=%x' ./test
```
The independent oracle uses exact mpq_class rational comparison, integer square tests and two independently constructed decimal limbs for 128-bit conversion. Baseline exited 0, elapsed 0.04 s, max RSS 2544 KiB, no UBSan diagnostic. All five separately launched invalid-domain processes aborted with SIGABRT (-6 in Python): zero-spanning denominator, negative square-root argument, signed-long shift overflow, signed-long quantization overflow and negative floor denominator. No full producer was compiled or run in this diagnostic. The tests complement the mathematical proof, do not prove the entire implementation or the full candidate. No fresh native admission or computation, new expenditure, or catalogue submission. No third-party data redistributed.

## Reproduction limit

Raw GitHub download of the full offline bundle still failed DNS in the local container; the complete downstream filesystem wrapper has not been run in one environment. No exhaustive pair replay or energy production was repeated. Qualified full-project native compiler feedback remains outstanding, distinct from this local GCC result. Human review required by Tao CONTRIBUTING.md remains outstanding; the prior scoped native receipts are not full-theorem certification.

The 100 local-key exponents and 48 Bell-array exponents were separately extracted from the pinned profiles.inc; all are integers between 0 and 8 inclusive. Credit Ren, Peng, Uyar and Pinho for the underlying rounding and certificate work, as detailed in the [conventional proof packet](https://github.com/zpsparks2026/optimizationproblems/tree/e6899677c7873604a19d02739eaa3164f0e6ab73/research-artifacts/falsifai-10a/conventional). This is a conditional supplement, not a new record.
