# Finite corroboration (13 December 2026 UTC)

The simpler rank potential for a triple of ports assigns rank 2 to sum 2, rank 0 to sum 1, and rank 1 to sums 0 or 3. Every compatible row triple in either layout weakly decreases rank (1,614 cases). Of these 930 strictly decrease and 684 keep rank. A closed walk can only use equal-rank edges; the exact score/head laws in PROOF.md hold on all such edges. Reproduce with python3 rank_law.py.

The two-score joint unweighted DP counts the exact macro records for each port state pair, accounting for the intersection of both rejection sets. The matrix of accepted records (row-major, first index inlet and second index complemented outlet) is:

    20395916902753262384555191204560  15393714789107567657282929933615
    23066870396460820061363135505999  17412321579039577388951960162371

The identity accepted = unrestricted - loss1 - loss2 + overlap was verified in every entry. Reproduce with python3 count_macros.py. These are abstract macro record counts, NOT physical cap cardinalities. They corroborate the path bookkeeping and do not replace the weighted and cone-filtered proof. The published strict target is unchanged.
