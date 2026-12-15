# Three-point analytic certificate for the infinite large-cardinality branch (conditional)

December 15, 2026. Zach Sparks, falsIF.ai, GPT-6.2 derivation and exact arithmetic. Kevin Li retains credit for the original scalar witnesses, Alexey Kravatskiy for inherited exterior geometry. This is a dependency simplification, not a new density record, a native receipt, or a catalogue submission.

Use the retained scalar inequalities and exact coefficients in the original [large-family cut](https://github.com/zpsparks2026/optimizationproblems/blob/c7200f14eeb8d680df424b5a56ffc81bc6f5b5e1/research-notes/sphere-packing-4d/supplements/large-family-cut/README.md). Let a count near plus wide centers (collapse wide to near using f>=fw and u>=uw), b count middle centers, c count outer centers, k=a+b. The branch is k+c>=29, all counts nonnegative integers. The collapse increases both relevant scalar upper bounds. The middle coefficient v=-43/10000 is inherited from the tighter continuous scalar row; it bounds the theta-weighted middle cap term as in the original proof. All retained PSD, scalar continuous signs and arbitrary-subset implications remain premises.

Write s=f-g>0 and w=v-u>0. Define
F(k,a,c)=F0+g*k+s*a+h*c,
B(k,a,c)=B0+v*k-w*a+z*c,
C=B/theta,
D=B+(1-theta)(I0+i*k).
The original scalar far, inner and coupled inequalities imply U<=min(F,C,D): use U_C<=U and U_C<=I0+i*k respectively in U-(1-theta)U_C<=B. All three upper bounds decrease in c because h,z<0 and theta>0. Hence evaluate only c0=max(0,29-k). No finite upper cutoff for k or c is needed.

Case 1: k<=26 and a<=24. F(k,a,29-k) increases in a and k (slopes s and g-h positive). Therefore U<=F(26,24,3).
Case 2: k<=26 and a>=25. C(k,a,29-k) decreases in a and increases in k (slopes -w/theta and (v-z)/theta). Therefore U<=C(26,25,3).
Case 3: k>=27. Since U<=F and U<=D, take the convex average J=(w*F+s*D)/(w+s). The a coefficient is exactly zero. J(k,c0) is affine separately on [27,29] and [29,infinity). Its two slopes are strictly negative by exact rational arithmetic, so U<=J(27,2). This argument works even for noninteger a in Case 3; integrality is necessary only for the a=24/25 and k=26/27 splits.

The three exact upper bounds are, respectively:
- 2788504476178914377/858993459200000000
- 30480000126301044162087469637/9527361536000000000000000000
- 7746321161527125493192375646143064925537943/2388875187168381101337014035283968000000000

The first is the largest and exactly the earlier relaxed arithmetic maximum, not a claim of geometric attainability. All three lie strictly below current common crop ceiling L=278863530999534667/85899345920000000; slack from largest =130833816432293/858993459200000000. Thus no 132,565-profile census, 8,879 breakpoint evaluation, 1,540 boundary pair enumeration, cap-sum bound or cardinality cutoff is necessary for this M>=29 branch. This replaces only the mathematical large-count sublemma, not other count branches or the pinned original integrated host replay. The conditional endpoint <0.627821604210 remains unchanged.

Reproduce via node audit.cjs /path/to/lawfully-obtained/upstream, pinned original revision c575eb63575aa1634cbf98afc3a47627136a9fce and three original scalar blob identities embedded in the script. Actual source-pinned V8 function execution produced RESULT.json (5198 checks including 5151 redundant adversarial sweep controls through k=100 and two invalid-scope controls). Separate Python Fraction arithmetic independently recovered the three exact rationals, two negative slopes and strict slack; initial attempt using D at a=25 for k=25,26 failed and was corrected to C. A continuous relaxation at k=26 can exceed L, so the integer split must not be removed. No third-party coefficient data are redistributed. Local git DNS blocked standalone checkout-mode execution. Full 35-shard integrated host, scoped native evidence and genuine human review remain outstanding. No record claimed.
