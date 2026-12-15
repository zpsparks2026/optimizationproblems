# Exact physical input binding — Tao #10a, 15 December 2026

Category C, scoped reproducibility supplement, not a bound or native receipt. Zach Sparks / falsIF.ai; GPT-6.2 implementation. G. Du's underlying physical profile and verifier are pinned at https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245. Alex Gu's listed 1.77966856* remains the external comparator.

The prior capture wrapper preserved observed input hashes but did not require independently known hashes before launching the executable. Let G(t)=sum_{j=1}^{10}(a_j/2)(t^j-t^{-j}), D the least common denominator, and A(t)=D t^10 G(t). For m=1,...,60, B=A^m. Besides direct integer convolution, the identity A B'=m A' B gives b_0=a_0^m and n a_0 b_n=sum_{j=1}^{min(n,20)} ((m+1)j-n)a_j b_{n-j}. Because a_0 is nonzero, this recurrence determines the integer coefficients; each division has zero remainder. Serialize b_n/(D^m m!) at shift n-10m, omitting zeros and m=0 (separate in the original engine). Both algorithms agree at all 36,660 positions, 36,630 nonzero. All powers satisfy reflection parity and zero sum. Source MPFR integer precision has at least 228 bits of slack. P has 80 nonzero terms, exact l1 norm 1. Q=-z.

Source-linked physical JSON blob 047483ec8440c8ce7e9f420874a43bdddf065df3. Exact reconstructed input bytes:
- rat_params.txt: 2488 bytes, SHA256 c90d9e01cd1e632ff2b24196b532858a3c39e95a9466282f22c16dce8e72ddb0.
- laurent.txt: 28540381 bytes, SHA256 11805c7722feb6decaac3f10c530eda27ba0e3d76aefb54f025a2aff9f871907.

The inputs matched a local direct transcription of the pinned serialization byte-for-byte; upstream original Python was not itself executed in this test. Eight malformed actual-file controls rejected. Correct source-bound files reached a mocked pre-subprocess boundary, and both single-byte corruptions failed before subprocess invocation. A modified capture wrapper is rejected. No actual engine launch. This guard does not authenticate a historical run or guard against malicious concurrent filesystem changes.

Gunzip each independently authored .py.gz. Retrieve the source JSON lawfully from the pinned commit; no upstream data is redistributed. Run python3 -I -B bind_inputs.py PHYSICAL --selftest; add --check EXISTING_DIRECTORY to compare existing inputs read-only or --write NEW_DIRECTORY to reconstruct. For the prior capture_head.py (SHA256 66198f292fe81d06c99f1d828f24d800fed00fa349cd9cd737392b48187aba2b), run python3 -I -B attach_input_guard.py capture_head.py capture_bound.py. Patched SHA256 145249f8c1bfeed2c8ee49ea28f24a426726e5ee2b87e020051c0f49ab443988. test_guard.py expects generated/ and the two local capture files; it mocks subprocess calls.

Uncompressed code SHA256: bind_inputs.py 8704ce98bc05f516c030e8ad96f42bc14f13e7d9079e48ff6cc8285c8546f516; attach_input_guard.py 6792ca286518bb3dab27e9e0e396ea6fe49a7a303e3fc0b84ce040a48f6b216a; test_guard.py b5e1d4a85f1216d08cb7f57c428aa697f27a61c19ef6fd6fea5110b1d9fe08a9.

Strongest frozen conditional bound remains 1.7796685465. Actual source-matched head execution evidence remains absent. Do not duplicate the exhaustive pair or derivative jobs. No new native receipt, admission, Governor release, spending or catalogue submission. Existing reservations preserved.
