# Independent recurrence and direct admitted-count supplement

Zach Sparks / falsIF.ai, GPT-6.2 derivation and local computation, 2026-12-14. Supporting evidence for the frozen 2.2296877 and 2.2296884 citation-dependent candidates only. Not an upstream submission, independently human-verified bound, native receipt, or Governor release. No new digits.

The existing certificate is pinned at ff8bffd07ca0f8b5a731f3cb2a5ca042d814fb99 (self-contained-review/results.json, SHA256 999f03e6523e99d35ca40830e2a2653599897467a90f60a919773ae943048089). We read this as comparison data and did not import or execute the old checker. Same row masks credited to Linge/LaVerdi/DEGKM and score method credited to deletfsi, same physical prices and source theorem credited to Lu (arXiv:2611.30110v1). No ancillary tables are redistributed.

## Backward recurrence
For fixed inlet/outlet and root port r, let F_j(a,g) count the integer weight of suffixes starting at position j with input port a, ending at root r, and total integer score g. At j=28 the only nonzero state is F_28(r,0)=1. Recurrence F_j(a,g)=sum over admissible row edges a->b of w_e F_(j+1)(b,g-score_e). Each row is counted with its own multiplicity. Conditioning on the first row only at the last combination permits evaluation of its exact score threshold without propagating head types. The two lower/upper port holes are enforced separately on rows 14 and 27, with the latter complemented. For rejection counts, remove the blocking row and accept only the strict score failure at the first row's threshold. Row weights are rounded once outward; all recurrence operations are exact integers.

This produces every one of the 24 existing matrix entries exactly and all six spectral signs. Two different controls per round (wrong outlet polarity, one-unit threshold shift) produce different counts. This is a separately implemented count recurrence, not an independent third-party confirmation.

## Direct admitted count
A second recurrence keeps both scores for suffixes without a blocking row, and a single total for suffixes with a blocking row. Write P_j(a,g,h) for the former and B_j(a) for the latter. A nonblocking row shifts both scores in P and transfers B unchanged except for the row weight. A blocking row transfers the sum of P to B and also transfers B. At position zero, blocked suffixes are always accepted; plain suffixes are accepted if the head is blocking or both scores including the head reach their thresholds. These classes partition the admissible closed walks by existence of a blocker and by the exact pair of scores. Induction on suffix length proves this counts exactly the admitted walks with rounded-down row weights, without subtracting failures or double-counting any overlaps. Because each rounded weight is no greater than its true normalized weight, this is a direct lower matrix after dividing by (2^48)^28.

All eight direct lower entries are strictly above their corresponding old conservative lower entries, while each is at most its unrestricted lower count. Both frozen targets pass using the unchanged upper tilted matrices. Largest number of score states observed in a suffix layer was 16,281. No optimization or increased capacity threshold was attempted. Direct and reverse programs share decoding and weight helpers; they are not separate independent implementations from one another.

## Reproduction
From this directory, run (with assertions enabled):
    python3 reverse_check.py ../results.json > reverse_results.json
    python3 direct_count.py ../results.json > direct_results.json

Executed source SHA256:
- reverse_check.py: 8be46fe693822f70b6a0a81cae1bf2358d7ec3c33bb3d05d2b4dcab6fd3c157f
- direct_count.py: 37dfd293776867fe2d0ef154155748ec091822f7ba671ddcf8bd2c81481e002d

Output SHA256 (two byte-identical local replays):
- reverse_results.json: a0184f60a3bcefeb5999338e9bd1938e0e931623fa4ebd74ced0aa5546ce19df
- direct_results.json: 07c7f9d747af6fe6f2f21fc72fb9785bc52c4d08fcae22484d6d57438adab9a8

Measured initial runtime 1.94s and 4.18s, peak RSS 96,400 and 106,456 KiB respectively. No full source price proof is redone; these scripts intentionally consume fixed prices, not a proof of their physical validity.

## Release status
The primary source Proposition 5.2 applies to arbitrary integer cone-compatible record counts and actual positions. Lu's published theorem and five simultaneous rate floors are legitimate citation dependencies for ordinary mathematics; this count supplement is not an independent proof of them. Tao's current contribution policy requires actual human contributor review of AI-supplied information, not just an AI replay. The Qian catalogue entry illustrates that a human-reviewed ordinary proof importing Lu can be accepted without Lean; it does not waive that requirement for this contribution. The shortest candidate is 2.2296877, using the first round only. The second round is sequential and the alternative 2.2296864 uses a different node law and is not evaluated here. The historical 2.2296496060029718 is overtaken. The catalogue comparator checked on 2026-12-14 remains 2.22967738323* (2.229671139787 unstarred). No new upstream entry, native certification or NSF record increment. 
