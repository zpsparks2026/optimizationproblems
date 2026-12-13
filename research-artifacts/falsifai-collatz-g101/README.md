# G101: balanced-clock cancellation and global signed mass in an integral rank model

Zach Sparks, falsIF.ai — 2026-12-13. GPT-6.2-assisted source-level mathematics and same-actor local exact arithmetic checks. Scoped conditional research note; not a Collatz proof, not a catalogue record or a new numerical cycle-amplitude bound. No native validator receipt, kernel certification, or independent verification is claimed. 

## Model and results

Assume positive coprime integers m,k, a binary rank forcing f_i=1+e_i on ranks 0,...,m-1 with e=0 outside 1,...,B and B<=floor(435618001m/10^9). Let h=2m-k, rho(i)=(i+h) mod m, d_i=(k+rho(i)-i)/m in {1,2}, Lambda=k ln2-m ln3>0, and assume an integral rank lift y satisfying 2^d_i y_(rho(i))=3y_i+f_i. All statements below are implications within this model, not assertions of existence of an integer cycle or qualification of the physical rank transfer for every outstanding period.

T denotes the twisted backward shift: (Tv)_i=v_(i-1) for i>0, (Tv)_0=2v_(m-1). Thus T^m=2I, and the lift equation is T^k y=3y+f. Set lambda=2^(1/m), W(v)=sum_i lambda^i v_i, so W(Tv)=lambda W(v). Hence W(y)=W(f)/(lambda^k-3)<4m^2/(3Lambda) using W(f)<4m and exp(x)-1>=x. Every integer polynomial in T commutes with T^k, preserving integrality and the filtered lift equation. If a filtered state has W>0 and forcing bounded in absolute value by 2, then some state is a positive integer. Its successor is positive since 3g+q>=1. The permutation is a single cycle, so every state is positive.

* A: A balanced eighth-term signed stencil has sixth-order cancellation and a narrow-overlap crossing constraint, with simultaneous lower bounds on its positive and negative weighted masses. The explicit separation rate in A is stronger than the floor in B.
* B: Every dilation a<=m^(1/16) has a uniform linear forcing support lower bound, and the seventeenth twisted difference has positive and negative weighted masses each >m/10240 under the stated separation floor and large-clock assumptions.

Read DERIVATION_A.md and DERIVATION_B.md for exact assumptions, proofs, and limits. Run `node audit_A.cjs` and `node audit_B.cjs`; audit_results.json contains the actual local BigInt outputs. Toy clocks and binary controls are not actual exceptional periods, and rational states used in tests are not integer witnesses.

## Attribution and limits

Internal antecedents: G098 bounded-forcing sign rigidity and rank convexity; G099 signed crossing; [G100 exact modular verification](https://github.com/zpsparks2026/optimizationproblems/tree/79c8e8b0657f207796ddaa8686475705d0d8cdca/research-artifacts/falsifai-collatz-g100). Related signed-stencil work is reported in Woods, [aiXiv:2612.00005 v1](https://aixiv.online/abs/2612.00005); no claim of first discovery or exhaustive literature coverage. The proofs use independently authored algebra and no redistributed third-party data. No catalogue submission, no qualifying world-record increment, no claim that either exceptional period is excluded. The remaining global feasibility, physical transfer and analytic qualifications require separate work and actual reviewed native execution.
