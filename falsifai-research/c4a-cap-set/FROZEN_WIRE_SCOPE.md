# Frozen-ray physical wiring: scope correction (2026-12-11)

Conditional research supplement, not a record claim, independent verification or kernel/native certificate.

The frozen candidate 2.2296496060029718 uses the two mixed rays with marked/ordinary physical leaves (273,13) and (9,353) per step, as already specified in the ordinary proof in this archive. An older formal graph staged for compilation describes different rays, (137,6) and (9,718). A successful compilation of that older graph would not establish the frozen claim.

For arity b=144 or 182, a chain step has a bottom and a main node, both with b inputs. The bottom's inputs are physical leaves, indexed 0 through b-1. The main's port 0 consumes the bottom's output; port 1 consumes the previous step's main output, or a fixed nonzero seed at step zero. Main ports i>=2 are the distinct physical leaves b+i-2. The intervals partition 0 through 2b-3; every nonterminal output has one consumer. The marked/ordinary splits are bottom (138,6), main fresh (135,7) for b=144, and bottom (6,176), main fresh (3,177) for b=182. Thus the frozen ray vectors follow exactly. For a fixed depth d and arbitrary width the bottom and main layers have indices 2t and 2t+1; using a common layer translate across both ray families gives 2d layers, not a number growing with width. Any constant layer loss therefore remains a fixed-depth constant, assuming the cited physical transfer premises.

The determinant of the ray vectors is 96252. Rounding the nonnegative real cone coefficients down in units of d leaves fewer than 282d marked and 366d ordinary coordinates. This does not by itself prove the weighted probability law or an asymptotic cap bound.

Reproduce the finite regression with Node 22:
```sh
node check-frozen-wire.cjs > replay.json
cmp replay.json FROZEN_WIRE_CLI_RESULTS.json
```
Actual execution checked 32 instances, 50,856 ports, 50,544 physical leaves, 19,436 cone remainder cases, and rejected all eight deliberately corrupted charts. These are bounded computational regression checks, not a universal computational proof. The two new formal graph drafts have not been compiled. The previous six-round ordinary argument, its source-dependent premises, human contributor review, and full native certification remain subject to separate verification. No upstream source data is included.
