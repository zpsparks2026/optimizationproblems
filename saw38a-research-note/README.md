# Source-dependent exact secant refinement for the square-lattice self-avoiding walk

**Research note, 10 December 2026 — conditional numerical conclusion, not a new independently enumerated record or catalogue submission.**

Zach Sparks (falsIF.ai), research direction; GPT-6.2, mathematical derivation and exact arithmetic; Claude Opus 5.5, prior independent arithmetic and smaller-span review. This note is kept on a dedicated publication branch, not intended for upstream merge.

## Claim and scope

Let mu denote the square-lattice self-avoiding walk connective constant (Tao optimization problem 38a). Conditional on the exact directed strip and rectangle enclosures of Ricardo Pinho's pinned computational proof, the following strict bound follows:
   
    mu > 33554432000 / 12770139511.

The input families and primary enumeration are Pinho's, not a new enumeration by us. The comparison against Kairui Feng's currently listed starred candidate 2684354560/1021611161 is an exact difference of 4026531840/13046117051964682271. This is a source-dependent refinement of the earlier numerical work, not an assertion of a new independently established world record. Full independent replay of the high-span and rectangle inputs is outstanding; no Lean kernel certification, native falsIF.ai proof receipt, independent admission or Governor release is claimed for this result.

## Inputs and reproduction

Use Pinho's original public repository, pinned to commit 0739e69c9edba7b79ee8fbd289ca72be670e380b:
https://github.com/rpinho/math-certificates/tree/0739e69c9edba7b79ee8fbd289ca72be670e380b/c38/bridges-span18

Follow its REPRODUCE.md for complete exact input reconstruction and verification. The original producer reports complete separate same-agent replays; these are not fresh independent runs by the present authors. The arithmetic checker here reads the original pinned data via the explicit Git blob identities and performs exact rational calculations. It does not bundle or regenerate the source enumeration. In a lawful local checkout:
   
    git clone https://github.com/rpinho/math-certificates.git
    git -C math-certificates checkout 0739e69c9edba7b79ee8fbd289ca72be670e380b
    python3 verify.py math-certificates/c38/bridges-span18

The original checker and result file below are from the S030 source-dependent refinement. The original checker was separately executed on a fresh pinned checkout in prior research. A further exact common-denominator integer replay of 37 source-reported rows was performed for this note, reproducing all 19 term floors. The full enumeration, including b/c strips of spans 16 and 17, the b strip of span 18, and both rectangle sums, has not been independently regenerated. Earlier independent strip controls extend through span 15.

## Mathematical transfer

Let a=12770139511/33554432000, b=51081913/2^27, c=51082227/2^27; 0<a<b<c. Set w=(b-a)/(c-b). For every integer n,k>=0, convexity of x^(n-k) on x>0 gives the extrapolated secant inequality

    a^n >= (1+w)(a/b)^k b^n - w(a/c)^k c^n.

For each span h<=17, use Pinho's normalized bridge generating sums with certified lower l_h from finite width and full upper u_h from the finite upper plus the certified tail. The renewal identity with nonnegative coefficients gives full irreducible upper beta_h and finite-width irreducible lower alpha_h:

    alpha_h=max(0,l_h-sum_{j<h} beta_j u_{h-j})
    beta_h=u_h-sum_{j<h} alpha_j l_{h-j}.

The lower statement follows by subtracting an upper bound for the reducible portion of the finite family. The upper statement uses the full renewal identity. Cutting a bridge at its first renewal gives the unique first factor; finite reducible walks inject into the larger unrestricted concatenation family. The source's directed enclosures are essential hypotheses, not numbers assumed to be true merely because they are archived.

For span 18 only a finite lower is needed, with the smaller-span full upper bounds subtracted. The source's span-18 finite-only marker is not treated as a full tail bound. Use the finite irreducible families at widths 41,62,82,103,125,146,168,189,212,234,257,280,303,327,351,376,401,72. The extra family consists of irreducible bridges of spans 19 through 30, transverse range at most 22, with the source's crossing cap 5. Its lower at b follows by subtracting the upper for span 18 at range 23 from the lower for spans 18 through 30 at range 22. Range inclusion justifies the conservative subtraction.

Span 1 has polynomial a+2 sum_{n=2}^{41} a^n. For spans 2 through 17 apply the secant inequality with k=9,15,23,31,39,48,58,68,78,89,100,111,123,135,147,160 and take the maximum with zero. For span 18 and the extra rectangle family, rescale the lower at b by (a/b)^1296 and (a/b)^690 respectively, using their finite degree bounds. All families have disjoint span ranges and all degrees are at most 6817.

Let P be the nonnegative finite generating polynomial of these irreducible bridge families. Summing 19 exact downward-rounded terms at scale S=2^80 gives

    P(a) >= 1 + 111032770777500 / 1208925819614629174706176.

All 19 single-term deletion controls fail the sufficient strictness test. Put J=2^60 and q=a(1-1/J). Bernoulli's inequality gives P(q)>1 because the following integer is positive:

    (J-6817)*(S+111032770777500)-J*S
      =128003827898149380705744681620708.

Unique concatenation of irreducible bridges implies the walk generating series diverges at q: the sum over sequences of m factors has mass P(q)^m, and each sequence determines a distinct walk. The submultiplicative walk-count limit and root test give mu>=1/q>1/a. This last implication is a conventional proof, conditional here on the upstream counting enclosures.

## New arithmetic sensitivity test

Uniformly widen each lower and upper endpoint of every b/c bridge interval and both rectangle intervals by e units at scale 2^96, clipping lower endpoints at zero. Rerunning the exact integer recurrence shows the sufficient test still passes for e=18724740868546, with strict numerator 4611637289539310972. It fails for the next integer e=18724740868547. Widening is monotone by induction on the renewal lower/upper recurrences. This is a sufficient tolerance contract for validating future outward enclosures, not proof that those enclosures are correct.

## Attribution and status

Primary computational proof and data: Ricardo Pinho, linked above. Prior same-scope refinement: Kairui Feng, https://github.com/kelvinfkr/tao-38a-certificate-20261207/tree/a29b014551f785912fda7d46ca1ec352afee3c98 . The transfer follows the classical irreducible bridge framework of Hammersley, Welsh, Kesten and subsequent bridge-enumeration literature; Numaro's earlier bound and Vit Planocka's code contributions should retain their original credit. See Pinho's source for its own credits and licensing.

Tao catalogue: https://teorth.github.io/optimizationproblems/constants/38a.html . No catalogue entry is submitted by this note; independent computational review and human review of the exact contribution remain necessary. No third-party code or raw source data is republished here.

### Exact integer sensitivity replay

Run from this directory with the same pinned source checkout:

    python3 replay.py math-certificates/c38/bridges-span18

The resulting expected output is INTEGER_RESULTS.json. The checker uses only Python's standard library. Its exact integer arithmetic was executed on numerical projections of the 37 source rows retrieved from the pinned commit; the standalone hash-checking file loader itself was not executed in this run because a local network checkout was unavailable. This is distinct from the earlier fresh-checkout execution of verify.py. At the next widening integer, the exact strict numerator is -2305891738101729982. A fixed-seed run of 512 monotonic widening comparisons passed. A failing sufficient test is not an upper bound on mu.
