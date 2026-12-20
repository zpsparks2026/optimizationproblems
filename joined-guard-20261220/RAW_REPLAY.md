# Raw source replay completed — 20 December 2026
Same actor GPT-6.2, local Node v22.16.0 and Python 3.13.5. This supersedes the earlier "raw standalone wrapper unexecuted" statements for the original geometry/rate wrappers and the joined guard. Direct DNS access to raw.githubusercontent.com failed, so the two pinned source files were read through the GitHub connector and reconstructed in a private local directory. Initial tables reconstruction failed SHA-256 because upper-star arms were sorted ascending; corrected by preserving original descending order. Both exact raw SHA-256 and Git blob hashes now match the upstream inputs. No external source files or encodings of their contents are redistributed.

## Inputs (file | Git blob | SHA-256)
tables.json | d8ab188b7e425dcc09719b8be9857bd4403b2031 | d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f
c4a_v3_cert.json | 92a0bc0c3877f113d5c90440c4bd3b289ce3c15e | 7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17
CHECK_SPECIAL.cjs | c85b81d911bb35110a0671c54c03f213fdd8001a | cb20ea3f986de419246fb6c498c3bbc181032138eda86b24efcbc5241a2bae9e
physical_window_check.cjs | a7370266087c7e74f037efdd08ebc4e0134d6357 | 3805e95738daa72020fc8a86aee4d2b030372f611d6e85e8670c700d8f7ab376
check_joined_guard.cjs | bc7557d5550a5e38195780cf4a826b35a75d1e44 | d535c24adcfda8859216fd561f2178bee8a4c6c005fe6aecf191fea8adc57059
verify_rate.py | 77dab761c771eef63316986f62d4169b3effe72f | 9cda68af792ff3c9a8a120ed186463f72d467d9252c81a6c2c8f3eac20409b4e
verify_support.py | 5d506c1c0a4bc4fde9b29637c0ccbae35f92c4f4 | 8440dab9f89f9d2603e70e91a8674863b1d047f4b2acce90f8d6e4aaa51d950c
packet2tag.py | 75654182e5770e45716a797265a5c806751f8b30 | f732d35fe91bb157f3986c508b5fcd7f37dc9fb98ff823b6b9a2a3ec5501e189
packet2tag_result.json | 06fdd4d9b4d4f2a7f5d7358c4a63f5abc9cfe136 | 6c3f8ecee5a30e3e51698e4cb3efef7729d68b98ccf2489b5b180c381f110348

Original scripts at f6680074b0938a4e4277363f0073d8ab125160e1; new guard at 6c4e202759b995b79c61ec45e34a232134b6b873. Source inputs pinned in PROOF.md. The first rate attempt reported missing imported packet2tag.py, then the exact previously archived script and verified support script were restored; rerun succeeded. No arithmetic or proof statement changed.

## Actual commands (each completed with exit zero)
- node CHECK_SPECIAL.cjs tables.json: 75-point alphabet, 132 lines, 104 transversal; counts as originally reported. Output SHA-256 a006f035a1a63b5d1ec2d25ebeaffa6fb1249772a9ff58ea9db5cfe7b7fb6885.
- node physical_window_check.cjs tables.json c4a_v3_cert.json: 423 edges, expected six intersections at each k=8,9,10,12,16,24; guard errors=[], adjacent=129, dyadicWeightEqual=true. Output SHA-256 6ebc5dc5c0ece4d04c19d2ec796a3016bd351c05d8b3efe635b9713f2a148503.
- node check_joined_guard.cjs tables.json: same exact result as V8 check; 219 class patterns, 165 residue-eligible, 54 rejected; 16,348 cross comparisons. Output SHA-256 0b97733eb3b7658022b6126c1ec75f68639ef18d24decd6b5ae17959d47e67ad.
- python verify_support.py: 166375 ordered triples, 166320 nonconstant, negative control rejected. Output SHA-256 abd1911bbf53598325ecfed9b538e1defd8f6746f339aad7accc0d8b650fb256.
- python verify_rate.py tables.json c4a_v3_cert.json packet2tag_result.json: raw source mode (not compact extraction); target 5576081/2500000 exact positive margin 716596765850049900770748524633694975925284985314266564383913132517866167750575829/448225665566085632908982938764284107920865808310236671377408000000000000000000000000000; higher 11152163/5000000 negative margin. Output SHA-256 0781331f708e7df98df3ecc5900890fc26ecebd44e6fbc5fe50d876986e529d1.

The full packet generator was not repeated; this run consumed the previously published packet result and independently authenticated raw source inputs. This is a same-actor local replay, not an independent referee replay, full kernel proof, native receipt or Governor decision. No new endpoint or record count. The newly established finite guard proof remains conditional on the source's physical star-cycle classification and other imported construction lemmas. Original full theorem remains a modular proposal under independent review.
