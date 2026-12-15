# Two typed-family eliminations by cross-count transfer (conditional)

December 15, 2026. Zach Sparks, falsIF.ai, with GPT-6.2 mathematical derivation and exact computational review. Kevin Li retains attribution for original typed and scalar certificates, Alexey Kravatskiy for inherited ridge geometry. This is a proof-dependency reduction for the existing single-share cubic candidate, not a claimed density record or catalogue submission.

For a verified source certificate with source cardinality M and covered radial types, put g_i=lambda_i(S_i-S(h_i)). The source's pair inequality contains (g_i+g_j)/(M-1). For N actual sites within the source's radial domains, require that every active target pair and triple label was verified in the source. The source's positive-semidefinite ordered-sum identity still holds, without a cardinality restriction. Summing the one-, two- and three-index inequalities yields

    U_N <= sum W - sum(beta - dp) + sum(kappa + dt)
                 + (M-N)/(M-1) sum g_i.

If N>=M and all *active* lambda_i>=0, the last term is nonpositive by cap monotonicity. It may be discarded. No change to the source polynomial or its relaxation dp,dt is required. The restriction to active labels is essential; in particular the all-near G25w a25 certificate does not authorize a wide site, and its inactive wide lambda is negative. For general signs a directed correction is necessary; we do not need it for the following three cases.

For the 26-inner branch, the omitted F27b a25 and a26 families are replaced as follows:

* 25 near, 1 compact wide: G25w a24 (24 near, 1 wide) on N=26, with the same active pair/triple label set.
* 25 near, 1 middle: G25w a25 on the 25 near sites; add the discarded middle cap, or use the existing coupled scalar bound.
* 26 near: G25w a25 (25 near) on N=26, with the same active labels.

In each case c=0,1,2 outer caps are handled by deletion or the coupled scalar inequality. The coupled middle coefficient -43/10000 remains valid for the non-core middle term; here all selected source cores exclude the middle site. Nine exact profile bounds are below the unchanged common crop ceiling L=278863530999534667/85899345920000000. The largest of the nine is 45473039135534793250153465928152552647/14073748835532800000000000000000000000. Consequently the original conditional single-share cubic upper endpoint <0.627821604210 is unchanged. Only the two source typed sign shards may be omitted *in an amended assembly which actually uses these substitutions*; the original collector and original assembly are not modified and do not by themselves establish the reduced route. This reduces the typed sign obligations from 192 to 186 and shared shards from 37 to 35. All retained continuous/PSD/one-body, scalar, direct geometry, exterior and universal transfer premises remain necessary.

The exact search on all 30 original typed sources and 157 profiles tested 4,710 source/profile pairs, rejected 831 missing-label cases, and found 184 covering edges. Of 126 profiles not covered by the tested scalar alternatives alone, 28 source families had exclusive profile witnesses. An exhaustive search over the two optional families (4 subsets) retained 28/30. This minimality is only within the tested source family/transfer/relaxation set, not a global lower bound on proof size.

Reproduce the short nine-profile check with Python 3 and a lawful Git checkout of Li's repository at the original commit:

    python verify_transfer.py /path/to/Felpix-Studios/sphere-packing

The script pins three original blob identities and reconstructs the original source relaxation schedule. No third-party coefficients are distributed here. Actual local Python Fraction execution used separately connector-fetched, transcribed original fields and 40 exact assertions; all nine results matched the exact independent V8 scan. The full Git-mode command was not executed locally because Git DNS resolution failed. This is a conditional component, not full native execution, a human-reviewed proof, a Governor release, or independent certification of the density result. Retain the existing full source-pinned replay and do not label omitted signs as verified. Public predecessor: https://github.com/zpsparks2026/optimizationproblems/blob/65cac4f83be5833c863974276393f7898b6e3509/research-notes/sphere-packing-4d/supplements/single-share-cubic/README.md .
