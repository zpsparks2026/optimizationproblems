# Reproduction

Run from this directory on Python 3.10+ and Node.js 18+ (standard libraries only):

```sh
python3 exact.py
python3 independent.py
node verify.cjs EXACT_RESULT.json
```

exact.py regenerates the original directed enclosures and 288-cell certificate. independent.py computes independent Fraction moment intervals and a ternary partition (373 cells). verify.cjs computes a third independent 256-bit interval replay, which should produce RESULT.json. All decisive comparisons are exact integer or rational interval comparisons; display-only decimals in Python output are not used for acceptance. The third replay was executed on December 10, 2026: 33 enclosures, 288 cells, min margin floor 46499837/10^15, middle margin floor 1439396777/10^15 and overshoot rejection at 0.62571. The conventional proof in PROOF.md connects these certificates to actual state preparation using standard polynomial-time ellipsoid and Solovay-Kitaev theorems. No claim of a complete independent human, native or Lean/kernel proof. This package contains original research artifacts only; no competing repository code is redistributed. Cite Zach Sparks, falsIF.ai, and Lluis Eriksson's inherited construction as specified in the manuscript. This standalone evidence package is not intended for merging into the catalogue repository.
