# Actual local results, 2026-12-13

Same actor local exact arithmetic, not native or independent external validation.

audit.py:
{
  "centered_controls": 16000,
  "centered_positive_control": 1,
  "degenerate_V": 24,
  "integral_V_valuation": 108258,
  "moment_identities": 80000,
  "negative_V_valuation": 36976,
  "sum_two_squares": 20000
}
degenerate_V is a subset of integral_V_valuation.

centered.py: 1024/729 mod8 and mod 2^14 survivors [1,295,1753,517135], all eight survive mod 3^9; accepted projective residues 9824 and 33136 respectively. 729/512 all sixteen survive mod 2^14 and 3^9; accepted residues 39296 and 66272. 4/3 both classes survive; accepted residues 6000 and 5478.

descent.py:
1024/729 64 -> 24 (2^11) -> 20 (3^7) -> 10 (5^2) -> 8 (59^2) -> 8 (1753), rank <=1; good counts 7:8,11:8.
729/512 128 -> 64 (2^11) -> 64 (3^7,7^2,17^2,31^2,73^2), rank <=4; good counts 5:8,13:8.
3/2 16 -> 4 (2^11) -> 4 (3^7,5^2), rank 0; good counts 7:8,11:8.
4/3 16 -> 8 (2^11) -> 8 (3^7,7^2), rank 1 with explicit point; good counts 5:8,11:16.

quartic:
d=295 N=10000 pairs=100000000 mod256=100000000 allmod=3219 primitive=1752 hits=0
d=295 N=50000 pairs=2500000000 mod256=2500000000 allmod=77956 primitive=43606 hits=0
d=1753 N=30000 pairs=900000000 mod256=225000000 allmod=19047 primitive=7289 hits=0
(The 10000 run is a subset of 50000; do not sum as unique candidates.)

norm/core:
ratio 6/1 widths 8,9,1,12
ratio 4/3 widths 15,16,9,20
ratio 9/2 widths 27,40,5,48
ratio 16/1 widths 128,231,7,264
ratio 27/8 widths 143,324,39,352
ratio 32/3 widths 399,1408,36,1463
ratio 9/8 widths 1040,2079,896,2145
ratio 128/9 widths 1024,2145,65,2376
ratio 729/16 widths 1064,2187,21,2432
L=4000 rows=8002000 equal_norm_core=647 primitive=9 ratios=9 inband=0

Raw local SHA256:
42c411434fd7a83f145aeef015c6cc658802dea8d75c038a731c7ed86297a315 audit.py
765ca4ec7f7ea89b2519afd0f39fbc33a87ffa7e9fe8b88d0777e8643ad5090d audit.json (regenerate from audit.py)
ed34abbcc35c8b34d44d2ed561c0371483f4343e8230685728b7807c34b9af4a centered.py
cda16a09327826d2b5b45e10b938130e72165cc5c0b95220c540b0a25e2ecbac centered.json (regenerate)
6470823a29fec184ebfb1a72225aa3a8e8d20417d1855e1de85c8685ba43007b descent.py
14df8a7db083f1675727450c71c25c5b182f421cedaf664b7787e9bca29d1e91 descent.json (regenerate)
25c3fe6c0636ff6a11a5e6321aff011d0513706e58435efb90d8933c85895070 quartic.cpp
dc6f1e7da17a4402c8c490d68f3b1d027c7e8f98ba08a3275b5aa677b08d8c28 norm_core.cpp
a60864626fe0d19efd69a1f7adb9495d277222555d9d5f173b4c8c99fa6265da quartic295_10000.txt (regenerate)
cc6cf8da47fa3e207b731f3eb7d88177865749fedfc1f5b55ff828fff9a6ca51 quartic295_50000.txt (regenerate)
bee9e8b847795c3de4cd39d2a33d298ccabee2f5a5e43c9d8140922694e2bc63 quartic1753_30000.txt (regenerate)
d1f277ec7f49253979647a76d18eba63b9a2e55b50f28c00b7dc151635ba7068 norm4000.txt (regenerate)
