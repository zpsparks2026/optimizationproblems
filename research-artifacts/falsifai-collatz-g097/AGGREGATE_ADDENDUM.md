# G097 addendum — aggregate factor-cost certificate

December 13, 2026 · Zach Sparks, falsIF.ai · GPT-6.2-assisted conventional source proof and exact local controls. Same conditional scope and disclosures as README. No new amplitude number.

## Attribution and scope refinement

G094 §3 already proves variable-length circular return selection and the complementary Hadamard estimate log2|Res(F,B)| <= r log2||F||_2 + d log2||B||_2. Its unit-coefficient contiguous-degree result at the astronomical clock floor covers a larger degree range than G097's simple d*h<=m/16 example. The latter is not an improvement on G094's unit-coefficient degree range. G097's additions are the root-product bound with exact max(A,C), its application to peeling the specific G096 obstruction factor, and the low-Mahler-measure certificate for dense polynomials. They are complementary norm estimates using standard resultant identities, with no novelty claim for the original circular-return argument.

## 1. Aggregate factor certificate

Use G097 §§1–3: primitive clocks, 1.584<=k/m<=1.585, j>=18, Lambda>(2m)^(-14), R>2^(79m/50). Let a monic integral polynomial P of degree <=109m/250 factor over the integers as C * product_i F_i, where C is a monic product of cyclotomic polynomials (or 1) and F_i are arbitrary monic nonconstant integral polynomials. Write d_i=deg F_i and choose integer h_i>=1 with ||F_i||_1<=2^h_i.

If
    sum_i sqrt(d_i h_i) <= sqrt(m)/6,
then
    D(P) > 2^(47m/750).
In particular every such physical rank polynomial has a noninteger rational lift. This criterion permits dense, very high-degree cyclotomic parts and arbitrarily large total Mahler measure in the remaining factors; it requires an actual factorization with the stated budget, not a hypothesis about generic masks.

Proof. Each d_i h_i<=m/36. Set x_i=sqrt(m h_i/(2d_i)) and N_i=ceil(x_i)-1. Because h_i>=1 and d_i h_i<=m/36, x_i>=sqrt(18)>2 and x_i<=m/(sqrt(72)d_i)<m. Hence 1<=N_i<m. The two terms of the G097 variable-return exponent satisfy
    2N_i d_i < 2x_i d_i,
    m h_i/(N_i+1) <= m h_i/x_i.
Their sum is strictly less than 2 sqrt(2m d_i h_i). Summing yields total exponent at most sqrt(8)m/6 < m/2 (the empty sum is also <m/2). No common chosen return is needed; each gcd is bounded using its own nonzero resultant with a modular relation that is true for the same w.

For C, all roots have modulus one. With B2=2X^b-3, the Mahler root estimate gives gcd(R,C(w))<=5^deg(C)<=2^[(763/750)m], since 5^3<2^7 and deg(C)<=109m/250; C=1 is immediate. Prime valuations give gcd(R,P(w))<=gcd(R,C(w))*product_i gcd(R,F_i(w)). Combining with R>2^(79m/50) yields
    D(P)>2^[(79/50-763/750-1/2)m]=2^(47m/750).
All inequalities are strict in the necessary direction.

For G096 with P_n and cyclotomic H(X^M), the budget holds by taking P_n as one F_i, d_i=M-1 and h_i=2048, at j>=32768. More generally this criterion applies to any actual factorization with the aggregate budget, not just the explicit G096 product. It does not imply that every rank polynomial factors conveniently. Integer cancellation of a large irreducible/high-complexity residual remains open.

## 2. Exact scalar audit

Run node audit_aggregate.cjs; output in audit_aggregate.json. The audit uses integer ceiling-square-root comparisons and exact rational cumulative costs; it exercises 1,658 optimal return controls, 93 aggregate budget controls, and four scalar identities. It does not expand an astronomical polynomial or prove an arbitrary physical mask admits the budget. G094/G095 physical rank binding, explicit Lambda lower bound, and all earlier disclosures remain in force. Neither residual integer period or divergent case is closed. No native receipt, catalogue submission, or additional qualifying record.
