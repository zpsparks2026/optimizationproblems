# Actual terminal insertion is not the formal terminal probe: exact C030 obstruction and affine correction

Zach Sparks (falsIF.ai); GPT-6.2 analytical derivation and same-agent exact arithmetic, December 21, 2026. Amendment C scoped analytical companion, not a catalogue record, full native receipt, Lean proof, independent verification or Governor release. Inherits the original [C030 proof](../PROOF.md), [actual first-wrap equations](../kms-first-wrap/PROOF.md), and [formal orthogonal separation](../kms-terminal-evaluation/PROOF.md), pinned public parent 8a2b304d0030941a005f9a14748a4cca2a16c008. The question is whether formal terminal polynomial probes equal actual operator insertions. We give an exact negative answer at n=3, and a corrected affine coordinate probe. The method uses standard KMS cyclicity and triangular block algebra; no novelty claim for these methods.

## 1. Actual operator identities, n=3

Use the actual norm-convergent C030 fixed point with n=3, delta=(4096*9)^(-1), inner coordinates x=x_2 and T=x_3, and orthogonal Cuntz isometries v,u of weighted degrees 1,2. The argument works for any positive delta for which the same homogeneous solution exists. Set a=2/3, b=3/4, c=1/3, d=1/4; t=(sqrt(5)-1)/2. The coordinate degrees are deg(x)=-1 and deg(T)=0; the KMS state phi obeys phi(vY)=t phi(Yv), phi(uY)=t^2 phi(Yu). Define A=xv, B=xu, F(T)=2bT-dbT^2. The pinned fixed-point equations give exactly

    A=a v x+delta F(T),
    B=d v T+c u x,
    T v=v(3I+bT)+a u x,
    T u=u(3I+dT).

For example N_2(b)u=0 since b_3 u=[u,b_3]u=0, whereas N_2(b)v=2bT-dbT^2. Here scalar b is distinct from the original tuple. These identities concern actual operators, not a formal replacement or truncation.

Write M_j=phi(T^j), F_j=phi(F(T)T^j)=2b M_(j+1)-db M_(j+2); M_0=1 and

    M_k=sum_(j=0)^k binom(k,j)3^(k-j)(t b^j+t^2 d^j)M_j.

Use H_j=delta^(-1)phi(A T^j), G=delta^(-1)phi(Bx), J=delta^(-1)phi(xB). Unweighted cyclicity gives H_0=F_0/(1-at). The following three equations are exact:

    H_1=a t (3H_0+b H_1+a G)+F_1,
    G=d t H_1+c t^2 J,
    J=d H_1+c G.

The first follows from phi(v x T)=t phi(x T v), inserting the nonzero lower corner of T. The second follows by multiplying B=d v T+c u x on the right by x, then using KMS and cyclicity on degree-zero A,T. The third follows by multiplying B on the left by x and observing x u=B. Thus

    beta=d t/(1-c t), G=beta H_1,
    A0=1-at, B0=1-at(b+a beta),
    H_1=(3at H_0+F_1)/B0.

All denominators are positive: 0<t<1 and beta<d/(1-c)=3/8, whence b+a beta<1. This is not the naive formal probe H_1^formal=F_1/A0. In fact H_1 is positive and H_1^formal is negative (exact arithmetic below).

An affine correction at the coordinate level is available:

    delta^(-1) phi(A (B0 T-3at I))=F_1.

Therefore the formal degree-one coordinate probe integral of (F(T)/A0)T equals delta^(-1)phi(A (B0 T-3at I)/A0). This demonstrates the need for a nontrivial probe transform; no all-degree or all-n bounded transform is asserted.

## 2. Exact mismatch for the first-wrap residual itself

Let r be the actual top residual from C030. With b_1=-c x u*, b_2 u=-d T, the identity r u=-c v x-delta dT holds (b_1 v=0 and [u,b_3]u=0). Set L_j=delta^(-1)phi(r u T^j). Directly,

    L_0=-c t H_0-d M_1,
    L_1=-c/a (H_1-F_1)-d M_2.

The actual normalized terminal variable is Z=(T-4I)/8, with scalar law mu from the preceding note. The first-wrap outer weight is w=t^2/(1+t+t^2). The formal polynomial for K at n=3 is P(Z)=w[-ct F(4+8Z)/A0-d(4+8Z)]. Its unweighted evaluation agrees with w L_0. But the first formal terminal probe and actual inserted probe are respectively

    Q_formal=integral z P(z) dmu=w(L_1^formal-4L_0)/8,
    L_1^formal=-ct F_1/A0-d M_2,
    Q_actual=w delta^(-1)phi(r u Z)=w(L_1-4L_0)/8.

The exact difference, computed by the recurrence and three linear equations above, is

    Q_actual-Q_formal=(4704014250-2987405550 sqrt(5))/68572502779
                     = (1716608700-5974811100 t)/68572502779,

strictly between -29/1000 and -28/1000. Hence the formal polynomial probe cannot simply be realized by inserting the same polynomial of the actual terminal coordinate. Equality for the unweighted expectation does not transport to even the first nonconstant probe. An all-degree operator-to-probe separation must keep mixed corner terms or find a different functional; this counterexample does not rule out a corrected bridge. It provides no universal exponent, norm-product lower bound, or asymptotic growth claim.

## 3. Reproduction and scope

Run node check.js. Exact arithmetic in Q(t), t^2=1-t, recomputes M_1..M_3, solves the original three-equation system by exact Gaussian elimination separately from the closed expressions, checks every row and denominator, verifies the affine correction and rational bracket, and rejects controls equating actual and formal probes or omitting the mixed corner. Decimal columns are display only. Exact results are in result.json. These checks are same-agent and supplemental, not native or independent validation.

Intake audit: actual v1.3 and C030 source read, original weighted inverse, invariant 32n ball, Lipschitz 1040/4096 and arbitrary infinite-H matrix transfer remain consistent. Catalogue 2* still listed, unstarred 4. PR681 merged Dec 11 08:57 UTC. PR803 open, created Dec 14, claims exponent 1 by fixed K with 1+2/K, explicitly not the endpoint O(log); targeted Feng query empty, nonexhaustive. No new A-eligible universal result. Primary assurance remains independently admitting/replaying exact C100/C039 five targets and C048 strict negatives using measured authorized full-project host with confirmed included allocation. Historical S192 qualification intact. No new native execution, Governor release or spend.
