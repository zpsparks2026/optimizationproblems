# Four-dimensional sphere packing: conditional layered density transfer

Zach Sparks, falsIF.ai; GPT-6.2 assisted derivation and exact arithmetic. December 12, 2026.

**Research note, not an established packing bound or catalogue submission.** The exact arithmetic and averaging lemma below are reproducible. They are conditional on the geometric crop and exterior certificate premises specified here. The complete source-linked end-to-end verifier has not yet been independently replayed, and no native admission, Governor release, Lean certification or external verification is claimed.

## Transfer lemma

Consider a saturated packing of unit balls in R^4. Assume the following two geometric certificate conclusions hold for every Voronoi cell: (i) its intersection with the ball of radius sqrt(3/2) centered at its site has volume at least 9*pi^2/8-L; (ii) its exterior fraction has the cell-volume-weighted flag estimate described below. Here L=3655185507559476189842074227/1125899906842624000000000000.

Let a probability measure on flags be induced by their cell-volume contributions. Suppose the exterior fraction on a flag is bounded below by a monotone step function whose base is F0 and whose selected thresholds have nonnegative increments F_i-F_previous. Suppose the measure of flags above threshold i is at least eta_i. Integration gives a cell-average lower bound q=F0+sum eta_i*(F_i-F_previous). This is NOT a pointwise lower bound by q on every flag. A subset of the available thresholds gives another valid lower bound, using the preceding *selected* floor. This follows by pointwise monotonicity of the step functions and linearity of integration.

Consequently the cell has volume at least (9*pi^2/8-L)/(1-q). The ball volume is pi^2/2. In a saturated packing every cell lies within distance 2 of its site. Cells of balls meeting a radius-R ball are contained in its concentric radius-(R+3) ball. Their interiors are disjoint, so the volume ratio tends uniformly to 1 as R tends to infinity. Extending any packing to a saturated one cannot reduce its density. Thus, **if the two geometric premises are proved**, the unrestricted upper density is bounded by pi^2*(1-q)/(2*(9*pi^2/8-L)). This expression is decreasing in pi^2 for L>0 and positive denominator. A rational lower bound on pi therefore suffices.

## Exact arithmetic for the fixed eight-layer menu

The following numerical inputs are research-team-derived rational summaries; they are not a redistribution of the external coefficient tables. Their geometric validity is a premise of this note. The input base floor is 3335007/10000000000. Use the rational pi lower bound 314159265358979323846/100000000000000000000 (e.g. Machin's identity and alternating arctan series).

```python
from fractions import Fraction as F
from itertools import combinations
from math import ceil
L=F(3655185507559476189842074227,1125899906842624000000000000)
P=F(314159265358979323846,10**20)**2
C=F(953508762529962502477561014205553,1518750000000000000000000000000000)
F0=F(3335007,10**10)
raw=[[19,98,126599,312500000],[31,162,4844187,10000000000],[451,2402,1142853,2000000000],[29,158,6661341,10000000000],[211,1172,1816609,2500000000],[413,2326,7685133,10000000000],[407,2314,7899059,10000000000],[77,454,8116031,10000000000]]
rows=[(F(a,b),F(c,d)) for a,b,c,d in raw]
def bound(ids):
    q=prev=F0
    for i in ids:
        eta,f=rows[i-1]
        assert f>=prev
        q += eta*(f-prev)
        prev=f
    assert 0<q<1 and 9*P/8>L
    return P*(1-q)/(2*(9*P/8-L))
assert F("0.627824699608")<C<F("0.627824699609")
for k in range(9):
    ids=min(combinations(range(1,9),k),key=bound)
    print(k,ids,ceil(bound(ids)*10**12),bound(ids)<C)
assert all(bound(ids)>=C for k in range(5)
           for ids in combinations(range(1,9),k))
assert bound((2,3,4,6,8))<F("0.627824506278")<C
assert bound(tuple(range(1,9)))<F("0.627824214429")<C
```

Independent coordinator-side exact rational enumeration of all 256 subsets found the shortest competitive subset within this fixed menu: rows 2,3,4,6,8, conditional upper endpoint 0.627824506278. The best four-row subset gives 0.627824736671, not competitive against the provisional comparator C. All eight rows give 0.627824214429. This is a conditional arithmetic minimization, not global minimality or a packing record.

## Source attribution and outstanding obligations

Credit Kevin Li for original scalar and typed radial certificates (https://github.com/Felpix-Studios/sphere-packing/tree/c575eb63575aa1634cbf98afc3a47627136a9fce), Alexey Kravatskiy for inherited exterior geometry (https://github.com/alexlegeartis/SpherePackings/tree/d39dd19e3b43f3b48edbd3b23361ee906fb4585e), and Cohn, de Laat and Salmon for the three-point literature. This note contains only newly written transfer reasoning and rational arithmetic, not their source files, code or certificate data.

The full release must establish all continuous scalar/typed inequalities, exact one-body, finite crop and exterior geometric interfaces on the pinned actual inputs and verify the integrated portable reproducer. The external provisional comparator is not an independently verified record claim. Current catalogue: https://teorth.github.io/optimizationproblems/constants/36a.html. This note is category C and must not increment a catalogue or established NSF record count.