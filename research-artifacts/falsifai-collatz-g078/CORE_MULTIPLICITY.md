# G078 addendum — exponentially many distinct coprime-to-six gap cores
2026-12-11 UTC. Inherit the exact hypotheses and limitations of DERIVATION.md and the G077 conventional proof candidate. No native receipt. Use the same m,k,Lambda,A,X0; G077 finite exclusion puts every qualifying low-amplitude nontrivial ordinary cycle (via published Barina floor) in m>=2^32768. No dependence on the external Woods/Chudnovsky conjectural logarithmic advances. The following first bound imports the peer-reviewed classical Rhin cycle estimate, not the campaign's unverified G072.

## Individual-period multiplicity
For interior ranks i<j<=m-2, the ideal gaps g_i=C*2^(-i/m), C=X0*(1-2^(-1/m)), satisfy g_i-g_j >= X0*(j-i)/(8m^2), since C>=X0/(2m), 2^(-i/m)>=1/2, and 1-2^(-(j-i)/m)>=(j-i)/(2m). If G_i=G_j, the ideal difference is <=2m, hence j-i<=16m^3/X0. A single value therefore occupies at most floor(16m^3/X0)+1 interior ranks, plus at most one seam. Since X0>m/(2A Lambda), multiplicity <=16m^3/X0+2 <32A m^2 Lambda+2 <(776/5)m^(3/5)+2 <156m^(3/5), using Lambda<m^(-7/5), A<=97/20, m>=2^32768.
All odd gaps are positive; their values lie in an interval of ratio <2+2^-13100<3. Two odd gaps with identical coprime-to-six core h must be identical, since their ratio is an integer power of 3. Thus the multiplicity bound is also a bound on the number of odd gaps with any given core.

Let D be the number of distinct odd cores and H=(97/90)/Lambda+m. The proven odd-gap count r>=m/(1+floor(log_3 H)) gives the individual-period bound
    D >= r/(floor(16m^3/X0)+2)
      > m / [156*m^(3/5)*(1+floor(log_3 H))].
This supplies a genuine necessary constraint on the compressed gap system and a quantitative exclusion of low-core-complexity families, not a statement that such cycles exist or that all possibilities are excluded.

## Published logarithmic input: unconditional on G072, conditional on G077 candidate and usual published floor
Simons and de Weger, Acta Arith. 117 (2005), 51–70, DOI 10.4064/aa117-1-3, Lemma 12, p.61 (actual source text and PDF page 10 visually checked): Lambda>exp[-13.3(0.46057+ln K)] with K number of odd shortcut states, exactly our m. Their shortcut total K+L is our k, and their local-minimum parameter is NOT our m. Our X>=2^68 exceeds their historical verified minimum, and a nontrivial positive cycle has both parities. Since 0.46057<ln 2 (ln2>2/3), 13.3<14, get Lambda>(2m)^(-14). Consequently H<3(2m)^14. Put j=log2 m>=32768. From 3^12>2^19, 1+floor(log_3 H)<2+(168/19)(j+1)<9j, since 206<3j. Thus r>m/(9j) and
    D > m^(2/5)/(1404 log2 m) > 2^13081.
For the last inequality m^(2/5)/log2 m increases for j>=32768 (derivative in j proportional to (2/5)ln2-1/j>0); at the threshold numerator >2^13107, denominator 1404*32768<2^26. This theorem does not require G072, Woods or Chudnovsky, but still inherits the unexternally-certified G077 finite/tail proof and the published Rhin bound (not independently kernel replayed). The exponent is a lower bound on number of distinct cores in the hypothetical auxiliary gap orbit, not on original cycle length or the convergence frontier.

## Stronger separately labelled G072-dependent corollary
If the earlier public G072 separation candidate Lambda>m^(-25/6) is accepted, H<3m^(25/6), and 1+floor(log_3 H)<2+(50/19)j<3j. Therefore D>m^(2/5)/(468 log2 m)>2^13083, since 468*32768<2^24. Do NOT conflate this sharper dependency with the Rhin route. G072 public pin https://github.com/zpsparks2026/optimizationproblems/tree/dbd3ca58e1116e3785ad9e5836487f564f2b18ce/research-artifacts/falsifai-collatz-g072 ; native admission still pending.

No existing same-scope catalogue problem/record asserted. Prior related ordered-state gap complexity paper22 and paper259 cited in DERIVATION; this is a scoped candidate for review. The small integer mixed-gap counterexamples in audit.cjs show why amplitude and net forcing alone do not close the new route: even an alternating seam-sign example violates the reconstructed physical v>=1. Exact native full-project evaluation of G077 and the new gap/core derivations is still required. No claim of proof of Collatz.
