# A stronger minimum bound throughout the nontrivial integer-cycle period range

Zach Sparks — falsIF.ai; GPT-6.2 assisted mathematical derivation and local exact checking. December 20, 2026.

This addendum strengthens the conventional proof in [README.md](README.md) and [ALL_PERIODS.md](ALL_PERIODS.md). It is an openly reviewable proof proposal; independent human review and native falsIF.ai theorem-linked execution remain outstanding. No Governor release, catalogue acceptance, certified record, priority claim, or proof of Collatz. The new argument needs no computer search; the all-period corollary uses published computational theorems, not a new verification run.

## Theorem

Let x_0,...,x_(r-1) be a least-period positive integer cycle of the odd-only map, 2^a_t x_(t+1)=3x_t+1, a_t>=1, with x_0=X the minimum, r>2^37, s=sum a_t, K_t=sum_{i<t} a_i, theta=log_2 3, delta=s-r theta>0. Suppose the published polynomial cap X<2^14 r^15/3 (derived below). Define U_t=s-ceil((r-t)theta) for 0<=t<=r. Then

**896 X (2^s-3^r) < 895 sum_{t=0}^{r-1} 3^(r-1-t) 2^U_t.**

Equivalently 3X(2^delta-1) < (895/896) sum_{t<r}2^(U_t-t theta).
At strict upper-error rungs with s=ceil(r theta) this becomes a factor 895/896 improvement over the sharp rational minimum bound. It also implies the same factor for the log-linear M3 target because delta ln 2 < 2^delta-1. The stronger factor supersedes 1023/1024 and replaces r>=2^256 by r>2^37. Outside strict rungs this is an improvement of a suffix envelope, not a claim that the envelope is the exact rational optimum.

## Proof

1. Positive suffix unrolling gives 2^(s-K_t)X=3^(r-t)x_t+C_t with C_t>0 for t<r. Thus s-K_t>(r-t)theta, so d_t=U_t-K_t>=0. At t=r set d_r=0. The base clock U_(t+1)-U_t is 1 or 2, since U_t=floor(t theta+delta) including endpoints. Consequently d_(t+1)<=d_t+1. When d_t=0 and t<r, x_t<2X. We use only windows within the period, not periodicity of U_t across its seam.

2. Write j=ceil(log_2 r), so j>=38, r>2^(j-1), and ell=10j. The polynomial cap implies 4X<2^(15j+16). Since 3^20>2^31, 3^ell>2^(15j+j/2)>2^(15j+16)>4X. Unrolling an ell-letter valuation word gives 2^S x_end=3^ell x_start+C(word), so its terminal integer is fixed modulo 3^ell. Two terminal states in (0,2X) for the same word must coincide. On a least-period integer cycle distinct positions give distinct odd states.

3. Let alpha be the fraction of t=0,...,r-1 with d_t>0. Assume alpha<=1/224. Uniformly sample cyclic start positions for ell-transition windows. The two endpoints exclude at most 2alpha of starts; the expected number of positive interior deficits is at most ell alpha, so the fraction with more than ell/160 positive interiors is at most 160alpha (Markov). Discard at most ell additional starts whose endpoint is at or beyond index r, avoiding any seam. Since 64*380<2^37 and 10(j+1)<20j, induction gives ell/r<1/64. Thus the fraction of surviving starts is >1-162/224-1/64=117/448>1/4. Each has both deficits zero and q<=floor(ell/160) positive interiors. Their terminal integers are distinct and <2X, so the valuation words are distinct by step 2.

4. The base mechanical words have at most ell+1 possibilities: the ell translated floor discontinuities cut the phase circle, with half-open intervals by right continuity. Given a support of q positive interior deficits, each consecutive positive run of length l begins from zero. Write c_i=1-(d_i-d_(i-1)) for its first l steps. These are nonnegative integers with sum l-d_l<=l-1, so there are binom(2l-1,l)<4^l possibilities (stars and bars, allowing even invalid runs only overcounts). The zero after each run is fixed. Multiplying across runs gives at most 4^q deficit strings per support. Base clock plus deficits determines the actual valuation word. Overcount supports by choosing q of ell positions. For z=1/1024 the count is at most

(ell+1) sum_(q<=ell/160) binom(ell,q)4^q
<= (ell+1) z^(-ell/160)(1+4z)^ell
< (ell+1) 2^(11ell/160).

The last step uses ln(1+1/256)<1/256 and ln 2>5/8 (e.g. integrate 1/t or use the series ln2=2(1/3+1/(3^3*3)+...)>2/3), hence log_2(1+1/256)<1/160. The phase factor satisfies 10j+1<2^(3j/13): at j=38, 381^13<2^114; for j>=38 the ratio (10j+11)/(10j+1) decreases and 391^13<8*381^13. Both base inequalities are direct integer arithmetic. Therefore the count is <2^(191j/208)<2^(j-3)<r/4, as 17*38>3*208. Contradiction. This proves alpha>1/224 without enumeration or a global amplitude restriction.

5. Full-period unrolling gives the exact identity 3X(2^delta-1)=sum_{t<r}w_t 2^(-d_t), w_t=2^(U_t-t theta) in (2^(delta-1),2^delta]. At each positive deficit the missing weight is at least w_t/2>2^(delta-2). With W=sum w_t<=r2^delta, total loss >alpha*r*2^(delta-2)>=alpha W/4>W/896. This proves the claimed inequality; multiplying by 3^(r-1) gives its integral form. All exponents U_t are nonnegative by d_t>=0 and K_t>=0.

## Published input and all-period corollary

Simons and de Weger, Acta Arithmetica 117 (2005), pp.59,61, Lemmas 8 and 12 ([DOI](https://doi.org/10.4064/aa117-1-3), [author PDF](https://math.deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf)), apply Rhin's lower bound to shortcut cycles. Their K=r counts odd steps and K+L=s counts shortcut steps, since one odd-only transition of valuation a contributes one shortcut odd step and a-1 even steps. Their nontrivial-cycle verification floor is subsumed by Bařina's published 2^71 bound; their m>=2 restriction is supplied by Steiner's classical exclusion of nontrivial 1-local-minimum cycles, as cited in the same paper. Their bound gives Lambda=s ln2-r ln3>exp[-13.3(0.46057+ln r)]>2^-14 r^-14, since 13.3*0.46057<7<14 ln2 and r>=1. Multiplying the positive integer cycle equations gives Lambda=sum ln(1+1/(3x_t))<r/(3X), hence the required cap. The argument does not use any proposed 2026 irrationality theorem or G105.

Hercher, JIS 26 (2023), Article 23.3.5, Corollary 29, printed pp.20–21 ([article](https://cs.uwaterloo.ca/journals/JIS/VOL26/Hercher/hercher5.html), [PDF](https://cs.uwaterloo.ca/journals/JIS/VOL26/Hercher/hercher5.pdf)) proves r>137500000000 when the verification floor reaches 3*2^69. The June 14, 2026 corrigendum concerns Theorem 21; Corollary 29 invokes Lemma 26 and its computational method, not the repaired Theorem 21. Bařina, J. Supercomput. 81 (2025), article 810, [DOI](https://doi.org/10.1007/s11227-025-07337-0), reports verification through 2^71, strictly beyond 3*2^69. Therefore, importing these published results, every hypothetical nontrivial positive integer odd cycle satisfies r>137500000000>2^37=137438953472 and the cap. The theorem applies to every possible nontrivial period with these published inputs. We did not independently rerun either external computational proof; the purely analytic theorem has its explicit cap and period hypotheses.

## Rung and rational countercontrol

For strict upper-error rungs, delta=ceil(r theta)-r theta lies in (0,1), and delta<ceil(t theta)-t theta for 1<=t<r. Hence U_t=floor(t theta) and W=B_r(delta_c)=sum 2^(floor(t theta)-t theta). Also floor(ts/r)=floor(t theta) for t<r since the positive shift t delta/r is smaller than delta. At coprime upper approximants s/r, the mechanical clock defines a positive rational odd cycle by the explicit formula in README.md: x_p=A(p)/(2^s-3^r), A(p)=sum_{t<r}3^(r-1-t)2^floor((ts+p)/r), p=0,...,r-1. The phase advances by s mod r; all A are odd, the denominator is odd and the recurrence gives the prescribed valuations, so this is a genuine rational Syracuse cycle. Monotonicity in p makes phase zero the minimum; coprimality forces least period r. Its d_t=0 on a strict rung and the unstrengthened inequality is equality in the exponential form. Infinitely many upper continued-fraction convergents are strict upper-error records with delta<1/r; there the ratio of the log-linear left side to B_r is delta ln2/(2^delta-1), tending to 1. Thus some rational cycles violate the strengthened log-linear bound as well. This is the integer/rational distinction in M3/R10, not a counterexample to Collatz.

## Attribution, status and replay

Polson–Sokolov, [2026 results index](https://vsokolov.org/books/collatz/results.html), M3 (p321), R10 (p360), and the sharp rational bound/Christoffel cycle construction. Closest counted-word/terminal-residue method: [aiXiv:2612.00005v1](https://aixiv.online/abs/2612.00005), Dec 1 2026, Woods-directed GPT/Gemini/Claude relay, sections 2.3,5,6. That paper reports a different discrepancy/excess bound with companion analytic input. This proof uses downward deficits from the suffix envelope and classical published inputs; no novelty or priority determination is asserted. M3/R10 still listed open at source review. Supplemental [check_constants.js](check_constants.js) is an exact local regression; it is not needed for the universal argument, not native execution and not an independent external verification. No third-party data or code redistributed.
