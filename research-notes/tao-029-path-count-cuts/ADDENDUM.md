# Strongest same-scope internal comparator — December 14, 2026

After the initial public posting, the previously published 36 K-dependent inequalities were recovered in addition to the 51 older cuts. The initial README comparison is explicitly against 51 only and must NOT be represented as the incremental improvement over the complete prior model. Using all 87 previous certified polynomial rows, the 18 added rows give:

- 753 of 3,178 abstract projected (K,B,C) caps strictly improved, maximum reduction 37063879/500000000 = 0.074127758.
- 121,648 of 6,554,900 abstract joint full-bin profiles have a strictly smaller cap.
- Projected branch 3 retained counts 1084 -> 1083; branch 4 unchanged at 1667.
- Full-bin branch 3 retained counts 3,221,147 -> 3,221,132 (15 additional exclusions); branch 4 unchanged at 579,173. Other branches unchanged, branch 5 already empty.

The strongest actual incremental comparison is modest. These are exact integer relaxation profile counts, not 43-point configurations. No global separating dual was obtained. For direct reproduction, download inherited_coefficients.json (blob 20edcf1aa890b3834e3bfed75d3674d8090f2117) and weak_coefficients.json (blob 6785767a2d4f60fb7c7a4eb9183fb1e82282027f) from the pinned public predecessor https://github.com/zpsparks2026/optimizationproblems/tree/2d48b4d2a6a7be346f6294e4f01ee6a9a7e277bb/research-notes/tao-029-full-bin-profile ; place them beside compare87.js and certificates.json. Run node compare87.js. The arithmetic uses a common exact denominator 500000000 and safe-integer bounds. The observed computation is from an equivalent direct JS execution against the fetched immutable source data, not an external or native falsIF.ai execution. The source includes a safe-integer check added for the standalone replay. Predecessor attribution: Zach Sparks / falsIF.ai; prior 36 rows and path-forest theorem as documented in the pinned predecessor. No priority claim or independent external verification.

The polynomial theorem itself is unconditional for the stated 43-point code hypotheses; the profile count impact uses the predecessor's graph and C<=19 conditions. No catalogue entry or unrestricted bound is claimed.
