# G103 addendum — exact nonparallel moment reduction and two no-go subfamilies

December 13, 2026 · Zach Sparks / falsIF.ai · GPT-6.2-assisted conventional mathematics. This is additional scoped negative evidence, not a new record or native certification. It investigates an independent route beyond G102's bounded centered-product search: small fixed-width two-cluster filters with nonzero first moment in each cluster.

## A. General signed 2+2 cluster reduction

Write each local cluster as the signed multiset of two positive and two negative rational nodes. Suppose the two signed power-sum sequences p_j and p'_j satisfy p_j=eta p'_j for j=1,...,5 (constant moments both zero), where 1<eta<2 and p'_1 is nonzero. After common reflection/scale and translation, normalize p'_1=1, p_1=eta, p_2=p'_2=0: translation changes p_2 by twice the shift times p_1, and the common ratios are preserved. Higher-order cancellation of A(exp t)-eta B(exp t) through degree five is equivalent to these moment equations.

For one cluster write d=p_1, z=(sum of the four nodes)/2. The two positive nodes have center z/2+d/4 and half-width u; the negative nodes have center z/2-d/4 and half-width v. The p_2=0 condition is u^2-v^2=-zd/2. Set common C=p_3/p_1, M=p_4/p_1, V=4C. Expansion gives
    M = z(V-d^2)/3,
    144 p_5/p_1 = 5V^2 + 5Vd^2 - d^4 + 60z^2(V-d^2),
    u^2 = (V-d^2)/12 + (z-d/2)^2/4,
    v^2 = (V-d^2)/12 + (z+d/2)^2/4.
These identities also follow by the binomial power sums of the two symmetric pairs; the exact independent expansion checks are in nonparallel.py.

Put x=eta^2, y=1. If V=x or V=y then M=0 and the other cluster center parameter is zero. Equality of fifth normalized moments would require (x-y)(4x-y)=0 or (y-x)(4y-x)=0 respectively. Neither can hold for 1<eta<2. For nondegenerate V, matching through order five is therefore exactly the rational system
    540 M^2=(x+y-5V)(V-x)(V-y),
    z_d=3M/(V-d^2) for d in {eta,1},
    both (V-d^2)/12+(z_d +- d/2)^2/4 are rational squares for each d.
Necessity follows from the displayed moment formulas. Conversely the four rational square roots yield the four nodes in each cluster by the specified centers and half-widths; the p_1,p_2,p_3,p_4,p_5 equations then hold exactly. Common rational scale clears node denominators. The sign of M can be reversed by simultaneous reflection and reversal of the signed node labels; taking the nonnegative square root in the search loses no solution.

All real solutions have 0<V<x. For V>=x, the cubic right side is nonpositive, strictly negative except at the excluded V=x. For V<=0, in the d=eta cluster,
    z_d^2=(x+1-5V)(V-1)/(60(V-x)) <= (x+1-5V)/60.
Then the average of u^2 and v^2 equals V/12-x/48+z_d^2/4 <=(15V-4x+1)/240<0, impossible. In fact for V<1 this same estimate requires V>=(4x-1)/15. Thus the bounded scan below includes the entire necessary real V range for the three tested eta<3/2, but only bounded rational denominators.

For eta=A/B reduced positive, V=p/q reduced, the cubic square condition is exactly the integer square test on
    540 q [(A^2+B^2)q-5B^2 p][B^2 p-A^2 q](p-q).
If the square is t^2, M=t/(540 B^2 q^2); the four half-width squares are checked as exact rational squares before reconstructing and verifying the moments. The elliptic curve equation alone is insufficient.

Actual bounded local search: 2,129,345 reduced rational V in [-4,3] with denominator<=1000 per ratio. For each of the disjoint-cluster returns 729/512 and 1024/729, zero nondegenerate elliptic square hits. Outside-band eta=4/3 gives one elliptic hit V=5/9,M=0, but no rational widths. All three searches have zero full rational solutions. This is not an all-rational no-go theorem: the denominators may be arbitrarily large. No reliance on rounded eigenvalues.

## B. Exact obstruction for parallel signed pairs

Specialize the 2+2 clusters to A(X)=(X^d-1)(X^a+X^b) and B(X)=(X^D-1)(X^c+X^e), where d,D are nonzero and all offsets rational. Reversal makes d,D positive, and the first and second moments require d/D=eta and common center. After removing that center the exponential factors are proportional to sinh(dt/2) cosh(wt/2) and sinh(Dt/2) cosh(Wt/2), w=a-b, W=c-e. Comparing the normalized third and fifth terms gives
    d^2+3w^2=D^2+3W^2,
    d^4+10d^2 w^2+5w^4=D^4+10D^2 W^2+5W^4.
Since d!=D, eliminating W^2 yields
    w^2=(4D^2-d^2)/15, W^2=(4d^2-D^2)/15.
For eta=A/B reduced, 4B^2-A^2 must be 15 times a rational square. A rational square root in this equation is necessarily integral: a reduced denominator squared divides the squarefree integer 15. If exactly one of A,B is divisible by 3, the left side is nonzero modulo 3, impossible. Therefore any 2,3-smooth eta in (1,2) is ruled out: coprimality and absence of 3 would force eta to be a power of 2, of which none is in (1,2). This excludes the entire parallel-pair nonzero-first-moment order-six family, not just a bounded width scan. It leaves the nonparallel elliptic/square system of A open.

## C. One-sided 4-positive versus 3-negative alternative

A different approach exploits one-sided sign propagation: four positive and three negative monomials, all at shifts <=m-B, give forcing >=-2 uniformly on binary f. The near-return ratio 4/3 can match their constant terms. But exact degree-five moment matching for four rational nodes A and three rational nodes B, with ratio 4/3, has only coincident-atom solutions.

Proof: center the common means at zero. Let the cubic of the three nodes be X^3+uX+v and the quartic of the four nodes be X^4+aX^2+bX+c. Newton identities and the proportional second, third, fourth moments give a=4u/3, b=4v/3, c=2u^2/9. Their fifth moments are 5ab and 5uv, so matching requires (16/9-4/3)uv=0. If u=0 all three real nodes vanish by their sum of squares, and so do the four. Otherwise v=0; the cubic nodes are 0,+/-s, and the even quartic has roots +/-r,+/-t (with multiplicities). The second moment requires 3(r^2+t^2)=4s^2. Clearing rational denominators and reducing modulo 3 forces s divisible by 3, then r,t divisible by 3; infinite descent eliminates every nonzero solution. Undoing the common translation leaves all nodes identical. Thus no nontrivial fixed-offset order-six cancellation of this exact 4-vs-3 type exists. No claim about all one-sided stencils, approximate cancellations or other mass distributions.

## Reproduction and scope

Run python3 nonparallel.py and compare nonparallel.json. Actual 737 rational moment identity controls, three 2,129,345-row bounded rational scans, same-actor local arithmetic. Exact source SHA256 5652b68064adb909b588a3849150e8b8f09cdbde35b01bc16c5d5aaf147cb640; output SHA256 4295bb93b39d0c26941fd5eec895d2a10dc3615c670b9d9974b93c4e08e267f2. Section B and C are ordinary symbolic proofs, not inferred from that search. Prior G102 centered-product rational-square reduction is a distinct p_1=0 family; see the [G102 note](../falsifai-collatz-g102). No novelty claim, no redistributed code/data. The G103 three-residue global compatibility result remains the higher-value direction. Neither exceptional integer period is eliminated; no new amplitude, native admission, Governor release, independent certification or record claim.
