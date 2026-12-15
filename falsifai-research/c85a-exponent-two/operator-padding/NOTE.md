# Spectral obstruction to uniformly conditioned operator-valued leading padding

Zach Sparks (falsIF.ai), derivation with GPT-6.2, 15 December 2026. Scoped analytical note under amendment C, not a new catalogue or NSF record, universal lower bound, independent verification, native execution or kernel certificate. Inherits Tao's companion construction (arXiv:1805.11131), André Röhrig's matching method (PR803), and our fixed-block series (91ae66fa9ad1ad3551462ceaec6d293bd9e1041f), Laurent-pencil transfer (2313207842dd0a140f88afea265fff436df8e685), and [scalar leading-padding gate](https://github.com/zpsparks2026/optimizationproblems/tree/fede862c6f657812d710ca14cff63cc425a4e143/falsifai-research/c85a-exponent-two/leading-padding). No third-party source redistributed; standard module division and resolvent calculations are not claimed novel.

## 1. Operator-valued leading padding, including singular corrections

Use the preceding scalar note's actual n>=4 three-vertex system, tau=1/n, q=200, R=2, F0(t)=F(t/q), Pq=P(t/q), Wq=W(t/q). Recall F0(0)=I, ||F0||_R<=3, Pq(0)=Wq(0)=A, ||Pq-A||_R,||Wq-A||_R<1/10, and the original scaled defect E0 vanishes through degree n with ||E0||_R<7. All coefficient norms are the sum of weighted operator norms, not entrywise norms.

Let T be any bounded operator, potentially singular, and pad F_T=F0+t^n T. Preserving matching through n is equivalent to [A,T]=0: the extra coefficient at n is exactly [A,T], all others below it vanish. Assume B=[t^n]F_T is boundedly invertible, not necessarily T. Write F_<n=F0-t^n[t^n]F0, H=Pq T-T Wq, H1=[t]H, and

    G_T=F_<n B^(-1)(H-t H1)/t^2.

The differential term cancels the extra t^(n+2) T/q^2 term because tau n=1, hence E_T=E0+t^n H exactly. H(0)=0, and G_T is an ordinary polynomial. Right-module reduction by F_T (on the left) gives

    rem(t^(-2) E_T)
       = rem(t^(-2) E0)+t^(n-1)H1-rem G_T.

Proof: t^n H is congruent to -F_<n B^(-1)H; F_<n B^(-1)H1/t is congruent to -t^(n-1)H1. Multiplication by t and its inverse are module operations, not commutation of operator coefficients. The exact normalized Laurent transfer then gives the commutator error column as -n q^2 times the reversed coefficient vector of this remainder; all other columns are zero.

## 2. The actual first pencil coefficients are spectrally separated

One might hope to choose a non-scalar T which intertwines the two first coefficients so H1 vanishes. This cannot be done by uniformly invertible padding in this actual construction. The following bound also covers singular T.

The leading source of each center was t_(c,2)=-2 sigma_c, sigma=+1 on color zero and -1 on color one. If a is the center's cube-root label, the unscaled first-coefficient block M_sigma(a) has forward column (1,1) and return row (-sigma(a-a omega), -sigma(a-a omega^2)), where omega is a primitive cube root of unity. Thus

    M_sigma(a)^3=-3 sigma a M_sigma(a),    ||M_sigma(a)||=sqrt(6).

The norm is the maximum of the forward-column and return-row norms because their domains and ranges are orthogonal. Write P1=[z]P, W1=[z]W and beta=sqrt(3). The W1 block at a color-one center of label 1 has eigenvector (beta,1,1) for eigenvalue beta. In contrast every P1 block satisfies M^3=-3a M. The exact inverse formula is

    (M-beta I)^(-1)
      = -(M^2+beta M+(beta^2+3a)I)/(beta(beta^2+3a)).

Its norm is <=(6+sqrt(18)+6)/(3sqrt(3))<4, since |1+a|>=1. The uniform bound extends over the direct sum of all P1 blocks. Apply this resolvent bound to a unit beta-eigenvector v of W1:

    ||H1||=||P1 T-T W1||/q
         >= ||T v||/(4q)
         >= (1/||B^(-1)||-3*2^(-n))/(4q).

The final step uses T=B-[t^n]F0 and the actual coefficient bound. No inverse of T is assumed. Negative values on the right simply give a vacuous bound.

## 3. Quantitative global remainder-conditioning obstruction

Let L_n be the norm of rem on polynomials of degree <=2n, with coefficient l1 norms as in the scalar note, and eta the actual commutator residual norm for the normalized Laurent transfer. Since rem fixes degrees <n, L_n>=1. Also rem(t^n I) has constant coefficient -B^(-1), hence L_n>=||B^(-1)||. Assume ||T||<=M for some finite M. The coefficient norms satisfy

    ||H||_R <= M/5,   ||G_T||_R <= (3/20)M L_n.

The direct t^(n-1) coefficient of G_T has norm <=(3/10)M L_n 2^(-n), and the tail of G_T of degrees >=n has l1 norm <=(3/20)M L_n 2^(-n). The reduction of this tail costs at most L_n. Also ||rem(t^(-2) E0)||_1 <= (7/2)L_n 2^(-n), using vanishing through n. All reduced inputs here have degree <=2n. Taking the t^(n-1) coefficient in Section 1 and using Section 2 gives

    eta/(nq^2) >= 1/(4q L_n)
       - (3/(4q)+(3/10)M L_n+(7/2)L_n+(3/20)M L_n^2)2^(-n).

Multiplying by 4q L_n, using L_n>=1 and q=200, proves the explicit gate

    1 <= 4 L_n eta/(nq) + (2803+360 M) L_n^3 2^(-n).

In particular for eta>0,

    L_n >= min(nq/(8 eta), (2^n/(2(2803+360 M)))^(1/3)).

For eta=0 the second lower bound alone holds. Thus uniformly bounded operator-valued padding with exponentially small actual residual forces exponentially large worst-case remainder norm. This extends the scalar gate to arbitrary noncommuting operator coefficients T commuting with A, including singular T when B is invertible.

## 4. Bounded padding is forced by any linear-cost success within this transfer

One might object that ||T|| need not remain bounded if reciprocal scaling balances D and X. In the exact normalized transfer from the Laurent note the pencil has degree d<=n-1 and

    D=q^(-1)U+nq Y hat(A_0)+n hat(A_1)+n sum_(l=1)^(d-1)Y^(-l)hat(C_l),

with Y=J+C_f, f_1=-B, A_0=A and ||A||=1. In column n-1, row n, only the nq Y hat(A_0) term contributes, and that block equals nq A. Indeed Y^(-l)e_(n-1)=e_(n-1-l) for l<=n-2 by exact shift inversion before the terminal column. Therefore

    ||D||>=nq,   ||Y||>=||B||,   ||T||<=||Y||+3*2^(-n).

If ||D||||Y||<=C n for a fixed C, then ||T||<=C/q+3. Reciprocal scaling preserves the product and cannot evade this bound on the normalized pair. The gate of Section 3 therefore applies automatically to any scalar or operator-valued leading-padding construction that achieves linear product cost within this specific exact Laurent transfer. It does not rule out an exponentially ill-conditioned quotient whose actual source remainder is nevertheless small. It does not cover a redesigned terminal column, arbitrary approximate nonlast equations or other commutator constructions.

## 5. Reproduction and scope

Run node check.js. Exact noncommutative 2x2 arithmetic over F_1009 tests 330 padding and quotient identities (165 singular T), wrong multiplication order, derivative omission and noncommuting padding controls. Exact three-by-three arithmetic verifies the actual block cubic, resolvent polynomial identity and W eigenvector; the equal-sign negative control makes the beta-resolvent singular. Integer checks verify the cubic majorant constant. These are supplemental finite checks; the Hilbert-space operator norm and spectral arguments above are analytical. No independent reviewer, native validator execution or kernel proof was obtained.

The historical C030 exponent-two contribution remains 2* (PR681 merged Dec 11); PR803 claiming exponent one was open on Dec 15. The previously posted provisional O(s(log s)^2/log log s) remains unchanged. No stronger universal upper bound or new catalogue submission. No claim that the earlier leading coefficient was inherently singular. Next: source-specific reduction/cancellation, rather than a global remainder-map norm bound; if unavailable, change the terminal column or nonlast equations. Independently admitted C048 strict controls then C039 five-target comparator replay remain priority.
