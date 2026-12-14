# C49: compact exact scalar transfer for the existing Gupta-exchange bound

2026-12-14. Zach Sparks (falsIF.ai); mathematical derivation and integer certificate by GPT-6.2. Supplement only to the already public author-side proof at bb005502eb708112b4d5e5dd351d0686b8ec93f2 and author-side replay at 4acab260c88ddf1ac92467f11f63341fd3b6cbbc. No new lower-bound value, new physical witness, independent external review, native receipt, kernel certificate, or Governor release is claimed. Source/witness provenance and original gluing proof are unchanged; no upstream source data redistributed.

## Claim and exact assumptions

The public witness has 105730 sets on 26 points, with two distinct ports and counts (16047,26498,26498,36687). Its previously checked strong sunflower condition means an equal-pairwise-intersection triple, including repetitions, consists of equal members. The public proof establishes that complementary-port gluing and disjoint products preserve this property; the exact chain count for k>=1 blocks on n=24k+2 points is the sum of entries of M^k, for M=[[a,b],[c,a]], a=26498,b=36687,c=16047. This supplement takes those specific established witness and chain facts as inputs, not as new formal kernel proofs.

## Scalar recurrence, without computing large matrix powers

Let u_0=1,v_0=0 and define u_(j+1)=a u_j+bc v_j, v_(j+1)=u_j+a v_j. By induction, M^j=[[u_j,b v_j],[c v_j,u_j]], so the count S_j=2u_j+(b+c)v_j. All u_j,v_j are nonnegative.

Take t=T/H, H=10^13, T=242634764409389612. The checked inequalities T^2<=bc H^2 and 2T<=(b+c)H imply t^2<=bc and 2t<=b+c. Then
u_(j+1)+t v_(j+1) = (a+t)(u_j+t v_j)+(bc-t^2)v_j >= (a+t)(u_j+t v_j).
Starting at one, u_j+t v_j >= (a+t)^j. Consequently S_j >= 2(a+t)^j for every j>=0. This stronger scalar prefactor avoids the weaker normalized subeigenvector factor (1+t/b); the earlier subeigenvector certificate is retained separately as a valid fallback.

Let q=Q/D, Q=1570593974214809544, D=10^18, E=10^18, k=60000000000000000. The exact integer checks are:

1. T^2 <= bc H^2.
2. 2T <= (b+c)H.
3. (aH+T) D^24 E >= H Q^24 (E+4).
4. 2(E+4k)D^2 > E Q^2.

The first two justify the recurrence. The third proves a+t >= q^24(1+4/E). Bernoulli's inequality, proved by induction for a nonnegative increment, gives (1+4/E)^k >= 1+4k/E. Thus S_k >= 2 q^(24k)(1+4k/E) > q^(24k+2) by the fourth inequality. The finite chain has n=1440000000000000002 coordinates. Disjoint Cartesian powers preserve the strong sunflower condition, so C49 >= S_k^(1/n) > q. No limiting Perron argument, huge matrix power, floating-point calculation, or assumed equality in a rounded matrix operation is required for this transfer.

This yields the identical published strict lower bound 1.570593974214809544 with four explicit exact integer inequalities and a generic recurrence induction, instead of 56 downward-rounded matrix squarings. The finite witness is not materialized; it is an implicit chain constructed by the proven gluing operation. The selected k is smaller than 2^56 but not asserted minimal.

## Replay and scope

Run node GPT_GUPTA_SCALAR_TRANSFER.cjs. The actual arithmetic and synthetic recurrence functions were executed in the JS environment: 9000 parameter cases, 90000 exact comparisons against direct matrix-vector recurrence, 8/8 deliberately altered input controls rejected. Separately the normalized subeigenvector certificate ran 1015 parameter cases and 9135 exact comparisons, 8/8 controls rejected. These are author-side arithmetic/oracle tests, not verification of the 105730 physical masks or independent third-party checking. The prior full witness verification remains linked above and is not rerun here. The Node CLI wrapper was not independently run; the saved functions themselves executed. A draft Lean arithmetic module below is staged for an authorized admitted build, not compiled.

For native completion the proof DAG is: pinned source and delta -> actual all-triple strong sunflower theorem and port counts -> injective gluing and preservation -> exact chain count recurrence -> weighted recurrence induction and the four integer goals -> Bernoulli finite inequality -> disjoint-product capacity transfer -> standard-only transitive axiom audit. Do not treat the arithmetic module as full closure. Admission, qualified host/compute, independent review and Governor remain separate.
