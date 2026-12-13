# G104 — a 3-adic obstruction to noncentered order-six rank filters

Zach Sparks · falsIF.ai · GPT-6.2-assisted source-level mathematics and same-actor local exact arithmetic · 2026-12-13.

Scoped research note under publication policy v1.3 C. Not a new Collatz cycle-amplitude record, conjecture proof, native receipt, independent external verification or Governor release. This closes an entire rational stencil subfamily investigated in G103; the two exceptional clocks and arbitrary-mask feasibility remain open.

## 1. All-rational nonzero-first-moment impossibility

A signed 2+2 cluster is two positive and two negative rational nodes, with signed moments p_j. Suppose two such clusters satisfy p_j=eta p'_j for j=1,...,5, with eta a nonzero rational ratio having nonzero 3-adic valuation. Then p_1=p'_1=0.

Proof by contradiction. If first moments are nonzero, exchange the clusters if necessary so v_3(eta)>0. A common rational rescaling normalizes p'_1=1, p_1=d=eta. A common translation sets p_2=p'_2=0 since the second moments change by twice the translation times the first moments. The ratio and all five moment equalities are preserved. Set x=d^2; x is 3-adically integral and divisible by 3.

For a cluster with first moment D (either d or 1), write its positive nodes as z/2+D/4 +/- u and its negative nodes as z/2-D/4 +/- v. The condition p_2=0 gives u^2-v^2=-zD/2. Define the common V=4p_3/p_1 and M=p_4/p_1. Direct binomial expansion gives
    3M=z(V-D^2),
    144 p_5/p_1 = 5V^2+5VD^2-D^4+60 z^2(V-D^2),
    u^2=(V-D^2)/12+(z-D/2)^2/4,
    v^2=(V-D^2)/12+(z+D/2)^2/4.
Equality of the normalized fifth moments, multiplied by (V-x)(V-1) and using the first identity for each cluster, gives
    (x-1)[540 M^2+(5V-x-1)(V-x)(V-1)]=0.
Since x != 1, it follows that
    540 M^2=(x+1-5V)(V-x)(V-1).                         (E)
The multiplication, rather than division, ensures this identity includes the cases V=x, V=1 and M=0.

Use v_3(0)=+infinity. First suppose V is 3-adically integral. If M!=0, equation (E) implies 3+2 v_3(M)>=0, hence v_3(M)>=-1. If M=0 the same integrality conclusion for 3M holds. Choose D in {d,1} so V-D^2 is a 3-adic unit; this is always possible because x and 1 are distinct modulo 3. Thus z=3M/(V-D^2) is 3-adically integral. Both putative half-width squares have valuation -1: their term (V-D^2)/12 has valuation -1, the other term is integral. This is impossible for a rational square.

If t=v_3(V)<0, each factor of the right side of (E) has valuation t, since 5 is a 3-adic unit. Therefore 3+2v_3(M)=3t, forcing t odd. In the D=1 cluster V-1 is nonzero, and (E) yields
    (u^2+v^2)/2
      =(V-1)/12+9M^2/[4(V-1)^2]+1/16
      =[15V^2+(6x-24)V+5-x(x+1)]/[240(V-1)].          (A)
The three numerator terms have valuations 1+2t, 1+t, 0 respectively. The first is uniquely least since t<0 is integral. The denominator has valuation 1+t, giving valuation t for (A). But a nonzero rational sum of two squares has even 3-adic valuation: after extracting the smaller even valuation, either one or two square units remain, with nonzero sum modulo 3. Dividing by 2 does not alter this. Contradiction. This proves the theorem without a bounded denominator assumption, rational-point enumeration, analytic separation theorem or Collatz assumption.

In particular EVERY reduced 2,3-smooth positive ratio strictly between 1 and 2 has nonzero 3-adic valuation (otherwise it is a power of 2), so the entire nonzero-first-moment order-six two-cluster family of G103 is impossible, including nonparallel signed pairs and all in-band short returns. No implication for more than two positive/two negative atoms per cluster.

## 2. Exact reduction of the remaining centered family

If p_1=p'_1=0 then each cluster's positive and negative pairs have the same center c. Write the nodes as c +/- u and c +/- v. Their signed second moment is 2(u^2-v^2). If this vanishes, the two multisets coincide. Otherwise the ratios p_3/p_2=3c and p_4/p_2=6c^2+u^2+v^2 show that the two clusters have the same center and same sum of squared half-widths. The fifth normalized moment is 10c^3+5c(u^2+v^2), so it adds no restriction. For positive eta, reverse both clusters' signs if necessary so u>v>=0 and use positive product widths a=u+v,b=u-v. The analogous c',d' for the other cluster satisfy exactly
    ab=eta c'd',   a^2+b^2=c'^2+d'^2.
Conversely these equations give centered moment cancellation through degree five. Thus G102's centered-product system is the entire remaining nontrivial two-cluster 2+2 family, not merely a special symmetric ansatz. G102's positive control (a,b,c',d')=(15,16,9,20) at eta=4/3 remains valid; the 3-adic theorem does not cover it.

Take eta=A/B>1 reduced, put X0=a/c' and interchange paired widths if needed so 0<X0<1 (from the equal-norm identity either X0<1 or X0>eta; the other ratio is eta/X0). Rational widths exist iff (X0^2-1)(X0^2-eta^2) is a rational square. Indeed (c'/d')^2=(X0^2-eta^2)/(X0^2(X0^2-1)); either form gives the other with an explicit rational square multiplier. Set X=B^2 X0^2=s^2/t^2, gcd(s,t)=1, 0<s<Bt. With D0=A^2-B^2, there is a positive squarefree integer b|D0 such that
    B^2 t^2-s^2=b u^2,  A^2 t^2-s^2=b v^2.
This follows because the positive left sides have square product, and their gcd divides D0 t^2 and is coprime to t. All of the following are necessary, not sufficient:
- If one of A,B is even and divisible by 4, the other odd, then b is odd and b=1 or 7 mod 8. For s odd the even-coefficient expression is -1 mod 8, giving b=7. For s even t is odd; s=2 mod 4 would give b=5 mod 8 from the odd-coefficient expression but b=3 or 7 mod 8 from the even-coefficient expression after dividing by 4. Thus 4|s and b=1 mod 8. If v2(s) were below the even coefficient's valuation, divide its expression by 2^(2 v2(s)); the remainder is 3 or 7 mod 8, again impossible. Hence b=1 mod 8 implies full v2(s)>=v2(even coefficient), and b=7 implies s odd.
- If exactly one of A,B is divisible by 3, then b is prime to 3. If s is a unit, the divisible-coefficient expression gives b=2 mod 3. Otherwise t is a unit and the other expression gives b=1 mod 3; v3(s) below the divisible coefficient's valuation would force b=2 after removing the common even valuation. Thus b=1 mod 3 implies full v3(s)>=v3(divisible coefficient), and b=2 implies s a unit.

For 1024/729, D0=517135=5*59*1753: only b in {1,295,1753,517135} survive the mod-8 condition, four of eight classes. For 729/512, D0=269297=7*17*31*73: all sixteen survive. No universal centered exclusion follows.

## 3. Replace arbitrary rational-width scans by a finite 2-descent reduction

For eta=A/B let E: Y^2=X(X-A^2)(X-B^2). A centered width solution produces a non-2-torsion rational point with 0<X<B^2 and X a rational square by the preceding formula. Conversely for a nontorsion rational point P, 2P has all three square coordinates X, X-A^2, X-B^2 by the standard rational 2-descent map. Its X>A^2. Translation by (0,0) takes X to A^2 B^2/X, a positive rational square below B^2, reconstructing centered widths. Therefore for the four tested ratios, whose rational torsion is shown below to be exactly E[2], centered solutions are equivalent to positive Mordell-Weil rank. This is a precise elliptic-curve target, not a claim of solved rank.

For a nonroot rational point, the three signed squarefree classes b1,b2,b3 of X,X-A^2,X-B^2 have square product. Prime valuation at a nonintegral X is even since all three valuations coincide; at a prime not dividing the differences, a positive valuation of one factor forces the other factors to be units. Consequently b1 is a positive squarefree divisor of AB, |b2| of A D0, and |b3| of B D0; b2,b3 have the same sign. Clearing denominators in the two squareclass equations gives primitive integers U,V,W,T with
    b1 U^2-b2 V^2=A^2 T^2,  b1 U^2-b3 W^2=B^2 T^2.
For every prime p, at least one of U,T is a p-adic unit: otherwise both equations imply p^2 divides b2 V^2 and b3 W^2, hence p divides V,W too, contrary to primitivity. For modulus p^e, enumerate the two exhaustive charts T=1 or U=1,T=0 mod p, checking the independent b2 and b3 square residues. This is a rigorous finite necessary test, not a local-to-global assertion. The three roots and infinity have explicit classes (1,+/-1,+/-1) and (1,+/-sf(D0),+/-sf(D0)) with matched signs.

The standard injective Kummer map E(Q)/2E(Q) into squareclasses and Mordell-Weil theorem give 2^(rank+2) <= surviving count. See J.H. Silverman, The Arithmetic of Elliptic Curves, 2nd ed., VIII §1, X Prop.1.4 (complete 2-descent), DOI 10.1007/978-0-387-09494-6; no new general descent theorem claimed. Exact finite checks in descent.py give:
  ratio       initial classes  final  rank upper  two good-prime point counts
  729/512     128              64     4           (5,8),(13,8)
  1024/729    64               8      1           (7,8),(11,8)
  3/2         16               4      0           (7,8),(11,8)
  4/3         16               8      1           (5,8),(11,16)
The good-prime counts bound torsion by 8 by prime-to-p injection at two distinct primes. The four 2-torsion classes are distinct, so no nonzero 2-torsion point is a double; hence no 4-torsion and the rational torsion is exactly E[2]. For 3/2 (outside the intended disjoint-arc band) the rank-zero bound proves centered rational impossibility. For 4/3 the point (81/16,945/64) gives rank one and serves as positive control. For 1024/729 all eight surviving classes have b1=1, b2=b3 in +/-{1,295,1753,517135}. Rank positive is therefore equivalent to existence of a rational point in class (1,-295,-295) (if rank one the eight possible classes are exhausted). The upper bounds 1 and 4 for the two in-band ratios are NOT rank equalities. No Cassels pairing, saturation, generator, or complete higher descent is claimed.

For 1024/729 and b=295 or 1753, both b=1 mod 3, the preceding valuation proof gives 729|s, and also 729|u by the first equation. Write s=729s0,u=729u0. The first equation is s0^2+b u0^2=t^2. Parametrize this rational conic by s0/t=(p^2-bq^2)/(p^2+bq^2), u0/t=2pq/(p^2+bq^2), p,q positive coprime (signs may be changed since only squares are used). The second equation is equivalent to an integer-square test
    (D0/b)p^4+2(A^2+B^2)p^2 q^2+D0 b q^4 = square.
The new targeted tests in quartic.cpp are genuinely different from G102's direct fraction denominator bound: p,q<=50000 for b=295 and <=30000 for b=1753 generate rational conic denominators of quadratic size. Neither yielded a square. This is bounded negative evidence, not a rank-zero proof. Full positive-rank determination or a rational point is the precise next obligation; further blind width scans are not justified. If an in-band centered pair is found, it still requires exact disjoint-support geometry, order-six eigenvalue bounds, qualified physical transfer and separation hypotheses before excluding either exceptional clock.

A separate finite norm/core enumeration (norm_core.cpp) groups every unordered positive integer width pair <=4000 by its squared norm and its product with all factors 2 and 3 removed. Among the 8,002,000 rows there are 647 equal-key comparisons, nine primitive quadruples with nine distinct smooth ratios, including the exact 4/3 control. None lies in the conservative in-band interval (1.353,1.478). This does not cover unbounded width or ratios outside that narrow interval.

## 4. Reproduction, provenance, blockers

Use python3 audit.py, python3 centered.py, python3 descent.py; g++ -O3 -std=c++17 quartic.cpp -o quartic; ./quartic 295 10000; ./quartic 295 50000; ./quartic 1753 30000; g++ -O3 -std=c++17 norm_core.cpp -o norm_core; ./norm_core 4000. See RESULTS.md for actual output counts and input/source hashes. All code is newly authored locally; no third-party code/data redistributed. The initial finite residue guard in centered.py mistakenly required the entire 2-adic exponent even when the modulus could not distinguish a high valuation; corrected to the detectable exponent, no change to the conventional proof. The earlier exploratory descent extended to small primes through 97, with no further reduction; final script uses only necessary listed moduli. Bounded searches are not proof by finite extrapolation.

Internal predecessors G102 and G103 (pinned parent 69697181b53cf1bcf899cce856f5c80416342134); standard elliptic descent as cited; Woods-directed aiXiv:2612.00005v1 reported stronger discrepancy span (not independently qualified here), Cassian Mahler rStation paper 309. No novelty or all-literature claim. The proof of section 1 is elementary and independent of the external analytic cycle separation theorem. G060 independent amplitude candidate 167/50 shortcut and 167/25 ordinary with floor remains separate from G064/065 and later external-dependent candidates. No new same-scope numerical endpoint or matching catalogue slot; no qualifying record submission. All candidate experiments are local, not native falsIF.ai execution. For native certification, independently admit exact universal valuation and signed-moment lemma, with rational nonzero/zero branches, plus finite descent chart and witness-transfer theorem using the qualified S191/S192 or admitted full-project route. Need actual dispatch, logs, dual kernel checks, Governor scope and independent review. No native authority inferred. No arbitrary-mask global mass exclusion, no exceptional-period exclusion, no divergent-orbit theorem.
