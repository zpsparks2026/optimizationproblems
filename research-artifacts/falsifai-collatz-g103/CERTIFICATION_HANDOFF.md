# G103 explicit Bézout certificate and certification handoff

Date: 2026-12-13. Scope: conventional scoped research; not native execution, independent certification, Governor release or a catalogue record.

The determinant proof of simultaneous denominator recovery in README.md can be replaced by two explicit integer polynomial identities. Run:

```sh
python3 audit.py > replay.json
cmp audit.json replay.json
python3 bezout.py > bezout.json
sha256sum bezout.py bezout.json
```

The generator is Python standard library only. It reconstructs coefficient vectors A2,B2,A3,B3 and independently checks each convolution identity before output:
A2 H+B2 H(X^2)=c2;
A3 H+B3 H(X^3)=c3.

c2 = 1412904911562726037545610287341934896866873680737330251453065142749669090157056

c3 = 6076160301430431379854687771335671814064382240249593906433695709054168961323765795401973147810392306254025818320922185521067988170749712364894572162738587303936

gcd(c2,c3)=33219072=2^9*3^6*89. Therefore a common root over a prime field with characteristic coprime to 6 could exist only at 89. The exact enumeration of H over F89 in audit.py has root set {1}. This is incompatible with w^m=2. The certificate does not require a determinant theorem or a symbolic elimination library in the proof kernel: only the generated integer coefficient equalities, polynomial evaluation, the small finite field check, and universal arithmetic transfer.

Observed same-actor local execution: 1,124,950 and 2,666,600 exact elimination divisions; coefficient arrays of lengths (100,50) and (150,50); two full convolution identities checked. Generated output 48,264 bytes, SHA256 cb13f339b23c4833ea288c4f8dc435ff8065da68df74fdfacb01abfdf134bd7d. Generator SHA256 605c775ee55886043aedb212c48a7b999b0361c4043f8c9998b6c11d56fdbe04. Output reconstructs from pinned sources; the generated JSON itself is not included here. Initial rational symbolic gcdex timed out; initial replacement back-substitution used an unintended float and overflowed. Corrected to exact Fraction arithmetic and replayed successfully. Neither failed attempt is evidence of a mathematical obstruction.

For authorized native intake: bind exact challenge and theorem scope; regenerate and independently verify the coefficient identities; certify the mod-89 finite root set, the universal gcd/lcm denominator transfer, disjoint-support/sign and weighted-mass bound, and all-state ternary mass equivalence. Review the original rank-to-physical-cycle bridge as a separate theorem, not an implicit assumption. Use measured scoped imports and exact-source full-project review/CI as appropriate; retain native validator observations, independent admission, evidence and Governor status distinctly. No fresh native dispatch or receipt was obtained here. This certificate-generation step is not Lean compilation.

Primary remaining mathematical obligation is a uniform lower bound for at least one of the three global residue sums over every surviving admissible mask, or another independent exclusion. The current verifier does not establish such a lower bound and neither residual period has been excluded. The nonparallel rational moment system in ADDENDUM.md also remains open beyond its exact excluded subfamilies. No new amplitude bound or record claim.
