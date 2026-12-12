# Source-composed verification supplement — 11 December 2026

**Zach Sparks / falsIF.ai — complex Grothendieck constant (catalogue 10b).**

**Review status:** claimed strict lower endpoint $K_G^{\mathbb C}>4378/3125=1.400960$. This is a public, independently reviewable research supplement, not a catalogue submission, accepted record, or claim of independent full replay, native falsIF.ai validation, Lean/kernel certification, or Governor release. Human contributor review of the AI-assisted information and references remains required before catalogue submission.

## Shortest source-composed route

The original unmodified-cap route in the [original note and verifier](README.md) does not require newly tightened or donor price caps. It uses the exact original author-supplied price/Wick lemma of Ali Uyar's Round 3 proof, followed by our exact new majorant/cover/transfer calculations. The [pinned source report](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/142-complex-grothendieck/R3_REPORT.md) reports two successful clean exact runs at the same verifier SHA-256, including original price and Wick checks. Those are **source-author results**, not our full independent replay. The inherited lemma is essential: if its proof is invalid, this argument does not establish the claimed endpoint.

Pinned [original verifier](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/142-complex-grothendieck/verify_r3.py), Git blob 7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc, SHA-256 c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2. Obtain it from its original repository; no upstream data or code are redistributed here. Credit Uyar for this computational lemma and the original Gaussian price construction; preserve the prior HJN literature attribution in the original note.

Fresh source-linked original-cap calculation on 11 December: 420 majorants, 46,584 chords, 50,480 exact Bernstein leaves, 168 matrix gates, 840 principal minors, 135 rectangles, 2,684 chain endpoints. Exact strict slack: 445731151101451/21890000000000000000000000. Mutated node and matrix controls rejected. The original-cap replay returned PASS_NEW_EXACT_COMPONENTS_ONLY, physical_price_replay=false, unconditional_claim=false. This is not a fresh evaluation of the 1,116 Gaussian integrations or 3,173 price targets.

The original source's 140,616 recipe coefficients and all original target parameters were checked losslessly, including 2,176 extra scales. The maximum conservative Horner bound is 165276000630945072. With the source's two-unit moment enclosure hypothesis, the worst signed64 output magnitude bound is 3458764513820545600 and signed128 accumulator magnitude bound is 1993841993677376502580345352015872000; both are strictly below their respective signed maxima. This integer-range argument is not an integration proof. A separate selective preflight covered 956 integrations/2,523 price targets (plan digest c2e7613ad8e2ca1c3db92c79c392c35a8babd65508564f902525091c2cd636ba), not newly executed prices. The original unmodified-cap route is preferred for the shortest mathematical composition.

## Reproduction

From this artifact directory, with the exact original source available locally:

```sh
node verify_new.mjs /path/to/verify_r3.py
python3 moment_transfer.py
python3 verify_all.py /path/to/verify_r3.py
```

The full third command is supplied for independent end-to-end replay but has not been executed end-to-end by us. The mathematical transfer and source-linked computational proof are given in the original note. The first two components have been checked; the inherited original source proof is separately author-verified as reported above. No independent integrated replay is implied.

Comparison: Uyar's published same-scope lower endpoint is 1.400950; the claimed endpoint exceeds it by exactly 1/100000. The catalogue as inspected 11 December retains HJN's starred 1.4 entry. A higher numerical endpoint alone is not a record. Preserve historical results and the verification asterisk. This supplement is AI-assisted; human review, native admission and independent certification remain distinct from publication. No catalogue PR has been opened on the basis of this supplement.
