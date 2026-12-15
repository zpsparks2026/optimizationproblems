# Source-import transfer with non-strict alphabet capacities

15 December 2026 — Zach Sparks / falsIF.ai; GPT-6.2 mathematical derivation and exact arithmetic. **Conditional research supplement only; not a claimed record or submission, independent human verification, native receipt, or kernel certificate.** No third-party source data are reproduced.

## Imported result and exact scope

Alex Gu's proof of 14 December, [Sections 4–5 and printed prices in Section 7](https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/blob/f31ea166ae713a28124b59b8f9ae6d27719db3e9/cap-set-constant/PROOF.md) (blob c14a271c6da6bcf23fc3562569209aa025161328), states the actual seven-dimensional alphabet capacity estimates derived from the simultaneous weighted recursion. For seed z=2.229 its prices are X=161.66047314, O=192.70212832; for seed z=2.229709 they are X=161.66126071, O=192.70235619. Both price pairs are unchanged. We isolate the exact weaker imported proposition: the cap-product capacities of the actual Lu/Gu alphabets M,U are at least X,O respectively, and their stated pair exclusion holds. The inherited proof is not independently human-verified here. Gu's catalogue result is starred, and the prior source-bound D1/D2 reviews are not replaced by this note. Credits: Gu for the weighted theorem and prices, Wu for the flag/pivot constructions, Lu for the geometry, Linge/LaVerdi/DEGKM for the underlying gadget, Qian for an independently replayed optional seed.

## Finite transfer without explicit weighted recursion heights

For a nonempty finite alphabet A in a vector space over F3, write a_A(k) for the largest cap in A^k, a_A(0)=1. Direct product of caps is a cap, so a_A(k+l)>=a_A(k)a_A(l). In particular the capacity kappa(A)=sup_{k>=1} a_A(k)^(1/k) equals the limiting root. For any 1<R<kappa(A), choose a positive integer m with a_A(m)>R^m and a genuine finite witness. If k=qm+r, 0<=r<m, concatenate q copies of that witness and a fixed singleton on each remaining coordinate. This is a genuine cap for every k, including k=0. For R<256 its cardinality is at least 2^(-8m) R^k, since R^r<256^m. This proves uniform padding without a prescribed seed dimension or asymptotic extrapolation.

Set lambda=99999999/100000000. Even the non-strict imported bounds kappa(M)>=X and kappa(U)>=O imply lambda X<kappa(M) and lambda O<kappa(U). Applying the lemma gives positive witness dimensions m_M,m_U and one common loss L=8(m_M+m_U). For every pair of counts a,b, take the product of the padded caps in the actual marked and ordinary slots and permute coordinates as required. Its cardinality is at least 2^(-L)(lambda X)^a(lambda O)^b. No new loss occurs per macro or per path length.

## Exact interface to the two-hole synchronizer

The **remaining source-bound premise** is the actual macro/path synchronization and count theorem (D3 in the [single-round dossier](https://github.com/zpsparks2026/optimizationproblems/tree/f411c0808629915ad1626e13375c61c10313c5bf/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/single-round-review)). It must identify C_ij[a] with genuine admitted paths, prove exclusion/disjointness, and show that each macro contributes exactly 138 seven-dimensional slots plus 28 scalars (994 physical dimensions). With K_ij=sum_a C_ij[a] X^a O^(138-a), scaling both prices by lambda gives K'=lambda^138 K. Given that exact D3 theorem, independent fillings for each path yield a genuine cap in dimension 994n of size at least 2^(-L)(K'^n)_00. The uniform loss is once for the entire path.

Use the earlier exact matrix certificates without changing any digits. Their implication is (K^n)_00 >= t^(994n)(100001/100000)^n/2 for n>=1, for t=2.2297185 or 2.2297192 in the respective rows. The source of these certificates is the [direct finite proof](https://github.com/zpsparks2026/optimizationproblems/blob/098903126c261cec98a7427cac2140e9d5e5fd69/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/PROOF.md); this note does not re-execute or independently establish that matrix premise.

Bernoulli's inequality gives lambda^138 >= 1-138/10^8. The new exact margin is
(1-138/10^8)(100001/100000) - 200001/200000 = 18099931/5000000000000 >0.
Consequently the cap would have size strictly greater than
t^(994n) 2^(-L-1) (200001/200000)^n.
Choose n=200000(L+2). Since (1+1/200000)^200000>2 by the binomial theorem, the size is strictly greater than t^(994n). Direct powers of this genuine finite cap give C4>t. No knowledge of an optimal finite cap, finite-height weighted recursion, or explicit witness dimensions is required for this existence argument; the source theorem guarantees finite witnesses. This is not an enumeration of the large cap.

The shorter candidate uses Qian's independently replayed seed >2.229. The primary candidate can use Gu's starred >2.229710563 as an additional explicitly credited imported seed, or the shorter theorem if established first, since 2.2297185>2.229709. The latter route avoids dependence on Gu's final numerical endpoint. No circular inference is involved.

## Reproducibility and release boundary

Run python3 -I -B verify_padding.py and python3 -O -I -B verify_padding.py. Both local executions matched result.json. Two excessive-loss controls reject the asserted new margin; they are not claims that those alternative constructions are impossible. Only the new rational margin was computed here. No source-rate or coefficient DP was repeated. The note reduces what must be derived anew; it neither establishes the inherited source theorem nor dispenses with D3 or human review. No blanket Lean gate applies to initial publication, but no catalogue claim is made while actual mathematical and contributor verification is unresolved.

Comparator update: PR [#857](https://github.com/teorth/optimizationproblems/pull/857) merged 2026-12-15 16:32:06 UTC, raising the starred catalogue bound to 2.2297163382. Current catalogue page blob 509dc982b0b6b5a85083ff6f6c867ba056046114. The two conditional targets remain numerically higher. No upstream submission, new native admission, Governor release, NSF record increment, or new spending.
