# General subset-order form of the fixed-cardinality correction identity

December 14, 2026 — Zach Sparks, falsIF.ai research workflow; GPT-6.2 generator. Independent conventional algebraic proof and exact local checker. No novelty or improved kissing-number claim.

Let C be an N-element set, 2 <= m <= N. For each j, let h_j be a real function on the j-subsets of C. For a function f on (j-1)-subsets write D_{j-1} f(S)=sum_{T subset S, |T|=j-1} f(T). Set g_0=0 and g_m=0. The correction image consists of h_j=D_{j-1}g_{j-1}-(N-j)g_j for j=1,...,m (no denominator or g_m term at the final level).

**Theorem.** Put A=(N-1)(N-2)...(N-m+1), and w_j=(m-j)! (N-1)...(N-j+1), with empty products 1. Membership in the correction image is equivalent to the pointwise identities
    sum_{nonempty T subset S} w_|T| h_|T|(T)=0
for every m-subset S. The lower g_j are unique and recovered by g_j=(D_{j-1}g_{j-1}-h_j)/(N-j), j<m.

Proof: substitute the recovery recurrence repeatedly in D_{m-1}g_{m-1}. Every chain of intermediate subsets from a fixed j-subset T to an m-subset S has (m-j)! orderings, so after multiplication by A the final equation h_m=D_{m-1}g_{m-1} is precisely the displayed identity. The denominators N-j are positive for j<m; hence the converse follows using the recovered functions. Alternatively, each g_j cancels locally because w_{j+1}(m-j)=(N-j)w_j. Counting extensions, w_j binom(N-j,m-j)=A, so the global sum of the displayed left side over all m-subsets is A times the global sum of h_j. Pointwise membership implies global cancellation. The converse from global cancellation alone fails for m<N: assign h_1(+)=1, h_1(-)=-1, other values zero, and take an m-subset containing only the positive vertex. For m=N the single top identity is equivalent to global cancellation.

For N=43,m=4 divide the weights by 6, obtaining 1,14,287,11480 for the 1,2,3,4 strata. For invariant h_1 constant, its singleton lift is 4 h_1. This recovers the earlier exact polynomial membership test.

The arbitrary-function statement is combinatorial; its polynomial specialization requires exact coefficient equality on the labelled edge variables, not tests at selected Gram matrices. The recovery preserves the degree and symmetry of invariant polynomial strata because lifts, sums and scalar divisions preserve them. At Lasserre level 2, one must still independently bind B_k and P_k to the actual kernel and SOS matrices, verify their positivity over the true admissible domain, and check B_0<N. This note supplies none of those for a new candidate. See the companion proof of the level-2 transfer. This package covers exact equality and general subset order. These are standard double-counting identities, not claimed novel.

Exact independent replay: node general_subset.js. It checks the recurrence, all top identities, recovery, extension multiplicities and countercontrols over N=4,...,12, m=2,...,min(8,N). Executed in V8, not standalone Node; exact output in GENERAL_OBSERVED.json. No native full theorem receipt. Earlier exact four-stratum plan was transferred to independent native operator review; admission/execution not established. No new spending or record.
