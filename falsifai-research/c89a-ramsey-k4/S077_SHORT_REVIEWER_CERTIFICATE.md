# A smaller reviewer certificate for the same frozen construction — 11 December 2026

Zach Sparks, falsIF.ai; GPT-6.2 author-side supplemental computation. The [original 1,920-mode proof](https://github.com/zpsparks2026/optimizationproblems/tree/8a761cd600d8e2c35b58de63694c29a09558df1c/falsifai-research/c89a-ramsey-k4) and frozen bound **0.03013883499930435** are unchanged. This is a deliberately weaker, shorter competitive fallback, not a new optimization or a second record. No external review of our refined graphon or full native/kernel certification is claimed.

Remove all but the 83 unchanged modes listed in verify_short.cjs. The universal sign-mode expansion and realization argument in README.md applies verbatim to any subset; joint capacity cannot increase when modes are removed. The verifier also directly checks capacity against the actual pinned upstream matrix. There are 6458 projected weighted classes in this smaller witness. Using direct BigInt triple products (no digit splitting or approximate float operations) and literal ordered closed four-walks, the exact computation gave:

- cubic = -12224884444365124175391724438501551224544
- quartic = 1789328522098646728711494888505623057024
- delta = -10435555922266477446680229549995928167520
- refined density = 54441597775972057207741859841619468241024459977/1806360361080980474464393180084517281984413696000 = 0.030138835499796156127655455429... < 0.0301388355.

All 83 individual exact results agreed with the archived full-witness mode totals. There were 1370 active triangles, 5260800 direct triangle base terms, 197462 ordered closed four-walks and 2823 nonzero amplitudes. The minimum residual joint capacity was zero. This is only about 5.8% of the full triangle calculation and 7.3% of the full ordered four-walk calculation. Sorting the archived corrections ascending and taking the first 83 is sufficient to cross 0.0301388355; the first 82 yield 0.030138835500197789980575265137..., above that threshold. This is the shortest subset by cardinality for this specific threshold among the fixed stored corrections, not an optimality claim for new modes. The full witness is still substantially stronger.

The raw base numerator and denominator are those of Iqbal's exact graphon density, independently reproduced on 6 December by [Will Kirschenman](https://github.com/teorth/optimizationproblems/pull/558#issuecomment-7450871003) (direct zero-float integer counter, including both raw colour sums) and [J. SK](https://github.com/teorth/optimizationproblems/pull/558#issuecomment-7452734703) (modular CRT; disclosed prior-author conflict). These replays cover only the base graphon, not our refinement or the realization theorem. The mathematical argument for realization is supplied in README.md. For a fresh base computation, use the pinned original counters or recount.py as documented there.

After downloading the pinned upstream base as in README.md, run from this directory:

    node verify_short.cjs base.json.gz .

The verifier checks the SHA-256 of the base and each witness shard, actual matrix schema and symmetry, edge indices, capacity and exact density threshold. The exact computational body was executed against the pinned actual inputs in a connector-side JavaScript execution environment and all input Git blob identities and gzip CRC matched. The standalone Node file I/O wrapper itself has not been executed in this environment; this is not a fresh full base recount or external independent verification. See S077_SHORT_REPLAY.json. The catalogue asterisk remains required, human contributor verification remains pending, and no separate catalogue submission is proposed for this weaker bound.
