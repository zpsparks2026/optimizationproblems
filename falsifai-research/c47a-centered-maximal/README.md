# C47a: a strict finite lower-bound refinement for the centered square maximal operator

Zach Sparks (falsIF.ai), with GPT-6.2 mathematical and computational assistance. December 10, 2026.

**Status:** author-side reproducible exact computational proof, proposed for independent review. No independent third-party review, claim-specific native falsIF.ai verification, Governor scientific release, or full Lean certification is claimed. Native replay and formal verification remain pending.

## Result and scope

For the optimal weak-type (1,1) constant of the centered Hardy–Littlewood maximal operator for axis-parallel squares in the plane, C47 > 170700905654228802/100000000000000000 = 1.70700905654228802.

This refines the existing 3537-atom periodic measure and 26492 rectangle witnesses of Pinho and Feng. The atom locations, masses and periods are unchanged; all 26492 radii are increased and the rectangle union is enlarged. The previous catalogue-listed finite lower bound is 1.70700905654208317. Feng's exact periodic ratio is 1.70700905654228801381285675764850162279...; the new finite lower endpoint exceeds even that by more than 6.18714e-18. The exact new finite ratio is 1.70700905654228802142672080254690278749..., with a gain over the old periodic ratio greater than 7.61386e-18. No new atom configuration or global optimality is claimed.

## Reproduction

Obtain the two original source files directly from their authors (not redistributed here):
- Pinho round 10: https://github.com/rpinho/math-certificates/blob/b0305555150c667fff78de0436c8066015c0065a/c47/round10/certificates/c47_3537atoms_1.7070088508278.json
- Feng extra rectangles: https://github.com/kelvinfkr/tao-47a-certificate-20261207/blob/8cf3777299042de46421569f180ca9e71fb72ed9/round17/47a-preview-extra.json

Save their original raw bytes as PINHO.json and FENG-extra.json and run:

```sh
node freeze-replay.cjs PINHO.json FENG-extra.json
```

No external Node dependencies are required. An optional third path writes the reconstructed candidate locally (the generated file includes upstream data and is not distributed here). The checker verifies source SHA-256, exact periodic masses and old/new square containment, strict mass inequalities including smoothing, exact rectangle union areas in two sweep directions, and the generated candidate SHA-256. The original author-side replay was performed and repeated by the research worker; the coordinator independently checked the final rational inequalities and reviewed the algorithm and finite transfer. The present coordinator has not rerun the large input replay. Archived numerical output is exact-replay.json, with pinned hashes and endpoint in frozen-manifest.json.

## Proof

For each source box [a,b] x [c,d] on the integer grid with denominator G and mass numerator m over D, a square of radius R/G centered at any point of [b-R,a+R] x [d-R,c+R] in grid coordinates contains every atom in the box. The range tree sums periodic atom masses exactly; source rectangles are checked, not assumed valid. Choose R=max(old radius in grid units, floor(sqrt(m G^2/(4D)))-2). Check m G^2 > 4D(R+1)^2 for every box. Thus even after replacing each atom with a nonnegative smooth bump of equal mass supported within sup-norm 1/G of the atom, every such center has maximal function strictly greater than one, using radius (R+1)/G.

Clip or translate these rectangles into one fundamental cell. The exact union sweep counts their area A, without counting overlaps twice. The shifted boxes used by every translated piece involve only tile offsets from -2 to 2 in both coordinates. Let N=10^24 and put the finite atom configuration in N by N tiles. Retain the inner (N-4)^2 cells of centers. Every atom needed by a certified square at those centers occurs in the finite configuration. Smooth the finitely many atoms as above; their bumps may overlap, but positivity ensures total L1 mass is N^2 M, where M=5286045847623581/10^15 is the mass per tile. Since the certified sets of centers in different cells have disjoint interiors, their total area is (N-4)^2 A. The weak-type definition at level 1 implies C47 >= (A/M)((N-4)/N)^2. The exact integer comparisons in the manifest prove the displayed strict endpoint, and prove that endpoint exceeds the old exact periodic ratio. No limit or unproved universal property of the original construction is needed.

## Attribution

The result uses Tomar's finite-period/smearing approach following Lin, Weill's underlying atom construction, Pinho's round-10 measure and 21380 witnesses, and Feng's 5112 added witnesses; earlier computational lineage includes Röhrig and SCiEL. The original data are linked, not republished. The new contribution is exact radius expansion, recomputed union and finite witness bound. The proof is not independently refereed; retain the catalogue asterisk until qualifying independent verification.
