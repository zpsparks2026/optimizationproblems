# G100: Exact global compatibility of bounded Collatz rank lifts

**Zach Sparks — falsIF.ai — 2026-12-13.** GPT-6.2 assisted conventional derivations and local exact-arithmetic checks. Scoped research note, not an unconditional cycle-amplitude bound or a solution of the Collatz conjecture. Native falsIF.ai certification, independent review and any Governor release are not claimed.

## Scope and results

Take coprime positive integers m,k, 3m/2<k<2m, with 0<Lambda=k ln(2)-m ln(3)<1. In rank coordinates let rho(i)=(i-k) mod m and d_i=(k+rho(i)-i)/m. The unique rational periodic lift solves 2^d_i y_rho(i)=3y_i+f_i. Its denominator divides R=2^k-3^m, which is coprime to 6. A physical binary mask has f_i=1+e_i, e_i in {0,1}, e_0=0, and e_i=0 for i>=k-m, as in G099. Signed filtered forcing is allowed in the verifier. A valid height bound is a hypothesis, not something inferred from passing the verifier. The rank-lift transfer to physical cycles is inherited, not independently certified here.

* [A: bounded all-site CRT feasibility](DERIVATION_A.md). Necessary and sufficient integrality, not existential local crossings. Under the explicit main-clock separation Lambda>(2m)^(-14) and a zero tail of length 15, the unimodular fifteenth twisted difference has height <2^14 m and forcing <=2^14, rather than the unfiltered O(m^15) bound. The signed bound applies also to rational lifts. The zero tail follows from the stated support when k/m<=317/200 and m is sufficiently large.
* [B: paired compressed states](DERIVATION_B.md). For floor(log2 m)>=2^31, the same explicit main-clock floor gives two coprime rank-return shifts and filters with height and forcing below m^(1/25) and m^(69/100), respectively. The paired filters preserve exact integrality. This does not require the external stronger *smaller-clock* separation hypothesis; the optional fixed-order extension to both caps m^(3/10) explicitly does. All bounds are conditional on the displayed clock hypotheses; no actual exceptional clock is exhibited.
* [C: sparse, two-block dyadic verification](DERIVATION_C.md). Under valid state and forcing bounds H,F, select a block size b<=m satisfying 3*2^b>9H+4Fb. At each block anchor require a bounded representative of the forward two-block dyadic residue. All anchors pass if and only if the complete lift is integral, including every intermediate state. This gives a streaming verifier of a **given** forcing sequence, with O(m) affine coefficient updates, floor(m/b) modular inversions and O(b+log(F+1)) working bits excluding input generation, filter evaluation and output. It is not an all-mask search, a complexity bound for generating the masks or a feasible exceptional-scale computation.

In A the past and future residues are those of the actual rational state, because its denominator is prime to both moduli. In C the bound on the normalized endpoint error uses the balanced rank clock rather than a worst-case product of powers of two. Together these make the sufficiency statements global, even though each check is short.

## Reproduction

Run with Node.js (no external dependencies):
```sh
node audit_A.cjs
node audit_B.cjs
node audit_C.cjs
```
Compare each JSON output with its corresponding object in [audit_results.json](audit_results.json). These are same-actor local BigInt controls, not independent verification or native receipts. A compares 74,847 residues to direct rational calculations and performs 3,468 complete checks. B tests 41,532 exact filter identities and retains a single-filter denominator-hiding counterexample. C compares 15,745 sparse anchor residues of each type, with 3,057 complete partition checks. All three suites retain adversarial negative controls. The astronomical height bounds are mathematical deductions, not brute-force tests at exceptional periods.

## Attribution and limits

This builds on our earlier G083 root decoding, [G087](../falsifai-collatz-g087), [G088](../falsifai-collatz-g088), [G098](../falsifai-collatz-g098) and [G099](../falsifai-collatz-g099) rank-lift, filter, trace and residue constructions. Related approaches include Lagarias, *The set of rational cycles for the 3x+1 problem*, Acta Arith. 56 (1990), and the rank/difference framework reported in [aiXiv:2612.00005](https://aixiv.online/abs/2612.00005). The uniform smaller-clock floor in the optional extension is stated as an additional hypothesis, not inferred from a cycle-specialized floor. No third-party code or data are redistributed.

No universal elimination of masks, new competitive amplitude endpoint, native validation, or independent certification is established. Both exceptional-period candidates and the divergence problem remain open. This is not a catalogue record.
