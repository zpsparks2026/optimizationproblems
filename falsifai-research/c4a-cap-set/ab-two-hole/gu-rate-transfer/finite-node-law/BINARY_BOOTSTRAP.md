# Binary bootstrap for the frozen Gu-rate targets

2026-12-14. Zach Sparks / falsIF.ai. Ordinary mathematical proof supplement, model-assisted; independent human review and native full-kernel certification pending. No new digits.

The finite simultaneous node law reconstructed in FINITE_NODE_LAW.md gives eta=10661655/33554432 and B=320731/1000000. These strictly dominate the old alternate floors 313456390457/10^12 and 72197/250000. All arities 144,182,183,252,641 are within the proven b>=131 range. This permits reuse of the old elementary binary-seed stage without the old node-law premise and without using Lu's numerical lower bound.

For fixed positive price tuple (s,v,p,q) and seed z, set A=z eta/3, C=z B/3, D0=12+44s, N=48+2D0 v, x=(4+4z)/N, y=1/16, U=A(3x+180y), V=C. The four sufficient inner triples (a,b,c) are

* (A*251/22,A,C)
* (A*640/D0,A,C)
* (A*(137x+6y),A,C)
* (A*(3V U^2+178y U^3),A U^3,C U^3).

Every entry is a nonnegative polynomial of A,C at fixed z and prices. Thus increasing both floors preserves the exact inner tests a>=alpha*r and a*r+b*c>=r^2; each of the 12 entries strictly increases. The outer prices X=Np,Y=128q do not depend on the floors. Hence the original exact direct-admission outer matrix certificate for 2 -> 2.2293447 applies unchanged with the new law.

Start with the binary cap {0,1} in F_3. Although the earlier filling lemma was stated for a strict seed, its product argument only uses |D0| >= z^m: for z=2 and m=1 the g-fold binary product has exactly 2^g points, and C_z=(2/z)^(m-1)=1. All subsequent lower estimates are non-strict until the exact spectral slack makes the output strict. This explicitly justifies the equality seed at the boundary z=2. Reuse the first old stage, then the frozen Gu first round with its weaker input seed 2.229206468135 < 2.2293447, then the frozen Gu second round. This proves, subject to the same finite physical geometry and construction argument in the linked prior proofs, the chain 2 -> 2.2293447 -> 2.2297185 -> 2.2297192. No Lu numerical theorem or earlier Wu-v2 node-law assumption is required. Lu's finite geometry and Wu/Gu source credit remain essential.

The uniform loss bound is E=(8d+1)m+3154d, d=131072, for input cap dimension m. The first stage uses n=200000(E+3), output dimension 994(n+1). Both Gu stages use n=100000(E+3), output dimension 994n. The strict finite inequalities follow from the already recorded rational margins and (1+1/k)^k>2 for k>1; taking Cartesian powers of an actual strict finite cap then yields the asymptotic strict lower bound. The sufficient dimensions in order are:

82392593998400994

8587660916283936209170922600000

895079477829057541253339559650827948445400000

These are existence dimensions, not explicitly enumerated point lists.

## Reproduction

Retrieve the author-owned old checker from https://github.com/zpsparks2026/optimizationproblems/blob/8e361dfc6896ddfbefcf2c4627e0a6d675da811d/falsifai-research/c4a-cap-set/ab-two-hole/self-contained-review/alternate-standalone/alternate_standalone.py and the frozen Gu checker from the parent directory of this supplement. Run with assertions enabled in the same directory:

    python alternate_standalone.py > old_results.json
    python frontier_check.py > gu_results.json
    python binary_bootstrap.py > binary_bootstrap_results.json

The bootstrap checks the SHA256 of its four inputs, recomputes 12 old outer matrix entries, checks 12 strict inner entry dominances and the exact 8 Gu inner and 16 outer coordinate inequalities. It reads the two Gu matrix certificates by pinned digest rather than repeating their walk enumeration. Two negative controls pass. Source digests and dimensions are in the JSON. No foreign source table is copied.

This is a reproducible proof supplement, not a new independent human verification or falsIF.ai native receipt. No catalogue submission is made in the absence of required human contributor verification. The prior candidate status is not promoted to a catalogue record by this note.
