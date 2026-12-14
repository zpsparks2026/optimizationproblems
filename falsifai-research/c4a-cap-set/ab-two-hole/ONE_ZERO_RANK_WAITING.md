# Direct rank-waiting proof of the alternate one-zero node acceptance bound

Zach Sparks / falsIF.ai. Mathematical derivation and exact computation by GPT-6.2, 2026-12-14 UTC (December 13 US Central). Scope: pointwise acceptance of the pinned competing v2 grouped-node coloring at the already used eta, not its equal-sum recovery theorem, a new cap-set capacity digit, independent human confirmation, or a kernel/native certificate. Source attribution: deletfsi/cap-set-growth-constant, commit 31f13067357a8e237af064b931f5fd94bdba61dc, versions/v2/CapSetLowerBound. The source supplies the coloring, matching tables, reader law and its own formal proofs. This note provides an alternative ordinary probability proof and independent exact count; no matching data or source code are redistributed.

## 1. From a fixed word to a binary rank event

For a one-zero word, let s be the smaller of the numbers of positive and negative coordinates, so 2s<=b-1 for arity b. The source accepts the endpoint s=0 automatically. Otherwise its definition uses the columns for that smaller sign class and the column at the zero coordinate, in either G or its dual. The dual is an involutive bijection of GL(b,2), so its uniform distribution is unchanged. The selected s+1 columns form a uniformly random full-column-rank b-by-(s+1) binary matrix: every independent ordered list of columns has the same number of completions to an ordered basis. Write the selected matrix (A,c) with A of width s and c the last column.

A row r belongs to the leading pivot profile of im A exactly when that row of A is not in the span of preceding rows: existence of an image vector with zero entries before r and a nonzero entry at r is equivalent to existence of an argument annihilating the preceding row span but not the new row. The rank profile is therefore determined by successive row-rank increments. The additional column c adds exactly one pivot, at the first row d where the linear equations Ax=c on the prefix become inconsistent, provided the final A has rank s. Before that row the augmented prefix rank equals A's rank, and at/after that row it is larger by one; once inconsistent a longer system cannot become consistent. A first inconsistency occurs only at an A-dependent row. Thus the source's oriented-edge acceptance condition is exactly that d is the matching row prescribed for A's pivot profile. Reader evaluation then returns a nonzero color by the source definition; no assumption about the reader's color distribution is needed for acceptance.

Work first with an unconditioned infinite stream of independent uniform rows (a,cbit) in F2^(s+1). All accepted events constructed below give full column rank in the first b rows. Conditioning on full column rank can therefore only increase their probability.

## 2. Short rank and waiting-time decomposition

For s=1 the prescribed matching row follows immediately after the first A pivot. At a prospective pivot position p=0,...,b-2, require the preceding p two-bit rows to vanish, the next A entry to be one, and the following row to violate its unique solution equation. This disjoint event has probability 4^(-p-1). Its sum is (1-4^(-(b-1)))/3, a sufficient bound for all b>=144. The s=0 endpoint is accepted.

For s>=2 put (m,w)=(2,6) for s=2, (3,10) for s=3, and (4,10) for s>=4. Start a w-row window immediately after the (s-m)th A pivot (start at row zero if s=m); this is the pinned matching's anchor when the final A has full rank. Require prefix consistency up to that anchor. At rank deficit ell, each row is an A-pivot with probability 1-2^-ell; at a dependent row, consistency and inconsistency each have probability 2^(-ell-1). The probability of reaching the next pivot before any inconsistency is the geometric sum

    (1-2^-ell)/(1-2^(-ell-1)).

Multiply over ell=s,s-1,...,m+1. The factors telescope to

    F(s,m)=(1-2^(-m-1))/(1-2^(-s-1)).

This argument conditions on each finite prefix; the next row is still uniform, and rank deficit determines all three probabilities. Equivalently one may sum the disjoint possible waiting lengths at each deficit. This is a direct probability derivation, not an invocation of the source's pre-window martingale theorem.

At the anchor, the remaining solution space is affine of dimension m. Restricting a fresh random row to its direction subspace and subtracting the row's value at an affine origin gives a uniform (m+1)-bit row. This follows from surjectivity of the restriction onto the m-dimensional dual and the independently uniform cbit. It remains true conditionally on the entire prefix. Hence the probability of a matching hit in the next w rows is a fixed window rate W(m,w), independent of the initial s and the anchor position.

To make this an event on the first b rows, require the A rows among the first b-w rows to have full rank s. The failure probability is at most 2^(s-(b-w)): for each of the 2^s-1 nonzero vectors, the probability every one of those rows annihilates it is 2^(-(b-w)), and use the union bound. This one event ensures the anchor is no later than b-w and the final A has full rank; the full matching window fits, and its first inconsistency produces augmented rank s+1. Subtract this failure probability only once. We obtain the pointwise acceptance lower bound

    eta(b,s) >= F(s,m) W(m,w) - 2^(s-(b-w)).

The accepted events do not require the window to exhaust all remaining pivots: later pivots outside the window are allowed by the pinned mask rule. There are no earlier inconsistencies because of the prefix condition. Once the window closes, any later A pivots do not change the earlier anchor or matching row.

## 3. Exact direct count of each table entry

Use the two matching tables by pinned-source reconstruction, not redistribution. A table entry (H,t) specifies the exact A-pivot mask H in the window and the first inconsistent dependent row t outside H. At a row j with ell=m-number_of_prior_pivots, count effective (m+1)-bit row choices:
- if j is in H, there are (2^ell-1) 2^(m+1-ell) choices;
- if j is not in H and j<=t, there are 2^(m-ell) choices (consistent if j<t, inconsistent if j=t);
- if j is not in H and j>t, there are 2^(m+1-ell) choices.

The products over rows count exactly the event for that entry. Masks with popcount>m cannot occur. Distinct table entries prescribe disjoint events. Sum the integer products and divide by 2^(w(m+1)). This closed product evaluation does not execute the source recurrence. A second independently written forward state count with explicit mass conservation agrees. Recovered exact results:

| m | w | accepted count | total |
|---:|---:|---:|---:|
| 2 | 6 | 93248 | 262144 |
| 3 | 10 | 367422078976 | 1099511627776 |
| 4 | 10 | 364305053745152 | 1125899906842624 |

The 22- and 386-entry tables also pass independent checks of valid masks, lower and upper uniqueness, and absence of directed facet triangles (1336 directed edges and 4696 two-step paths). These are finite checks of the actual source tables, not a proof that their arbitrary-dimensional lifting or reader recovery is correct.

For s=2, b>=144 the bound is at least W(2,6)-2^-136; for s=3 it is at least W(3,10)-2^-131. For s>=4, use F(s,4)>=1-2^-5 and b-10-s>=63, obtaining

    eta(b,s) >= (344648946109 / 2^40) - 2^-63
               > 313456390457 / 10^12.

All four cases (including s=1) give the exact target. The last uniform bound is at least 0.313456390457758970 rounded down. It does NOT certify 0.313456390458. Independent arithmetic checks cover every s with 1<=s<=(b-1)/2 at each actual arity b=144,182,183,252,641 (697 rank cases); no failing case. Duplicate-key, occupied-target and injected triangle controls fail, as does the increased uniform target. No new capacity optimization is undertaken.

## 4. Reproduction and remaining scope

Retrieve the exact source file (not included): https://github.com/deletfsi/cap-set-growth-constant/blob/31f13067357a8e237af064b931f5fd94bdba61dc/versions/v2/CapSetLowerBound/WindowDPAndMatching.lean . Its Git blob SHA is 52d0b9b3399b6233ea815dc6f5838473f2ce62cf. Run `node one_zero_audit.js WindowDPAndMatching.lean`. The script verifies the raw Git blob hash before parsing; no external software or source execution is required. The exact checker function was executed against the pinned connector-provided source bytes decoded as UTF-8, using its returned blob identity; the Node file/hash wrapper is staged but was not executed because local network resolution failed. The expected results are included in one_zero_audit.json. Checker blob d3e4eca64ba734119d7ab77dd17de8dad9d209d4, output blob 04539cccf2e0024b8469ef6be91014ac848bc3d6.

Further source bindings: NodeColorAndMixed.lean (blob 51626cfdd918fd0d50ca0f4a7a8eec463d0fa13c) defines the oriented acceptance and dual orientation; BinGLFullRankAndS1.lean (95425d5699b3735d3f9647c175bb8ea64aed4838) defines MatchHit; PreAcceptSoundAndEta.lean (e128a197a6be455943ab6b23b5ad6aff75ef07da) supplies the original pointwise acceptance proof; WindowPreAcceptAndMartingale.lean (c3c41d33e1f9d7132d549da25427aabeb63f8a6d) supplies the original window/pre-window predicates. This proof rederives the probability bound directly from the source definitions rather than assuming the original probability theorem. The prior all-nonzero graph count derives B>=288788/10^6 for the same coloring and sign distribution. Thus both rate inequalities for the alternate construction have independent ordinary derivations; **the recovery/reader theorem itself remains a cited dependency**, as do Lu's physical geometry and the A/B synchronization and forest binding. No new native dispatch, admission, kernel execution, Governor decision, independent external review or catalogue submission is asserted. The frozen main 2.2296884 and alternate 2.2296864 candidates are unchanged. Human verification remains necessary under upstream policy.
