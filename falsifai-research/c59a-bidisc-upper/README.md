# C59a: finite Schur majorant refinement for the bidisc Bohr radius

Zach Sparks (falsIF.ai), with GPT-6.2 mathematical and computational assistance, December 10, 2026.

Proposed strict upper bound:
`K_2 < 0.302825279490987594821834194063173855725667276928270628`.

The previous catalogue ceiling was 0.302825279490987594821834194063173855726, and Feng's explicit Schur witness worked at that ceiling minus 10^-42. Our exact improvement over that effective witness radius is 82930767932343/250000000000000000000000000000000000000000000000000000, about 3.31723e-40. This is a refinement of the known symmetric two-state family, not a new family or an improvement over its unknown exact infinite-degree optimum.

## Mathematical proof

Take a,b,d to be the integers in replay.cjs, satisfying a^2+b^2=d^2 by exact arithmetic. Put c=a/d, s=b/d, U=[[c,i s],[i s,c]] and v=(1,1)/sqrt(2). U is unitary. For z,w in the open bidisc, T=U diag(z,w) has operator norm less than 1. Hence I-T is invertible and the Hermitian real part of (I+T)(I-T)^(-1) equals (I-T*)^(-1)(I-T*T)(I-T)^(-1), which is positive definite. Direct matrix multiplication gives
H=v*(I+T)(I-T)^(-1)v=(1+i s(z+w)-zw)/(1-c(z+w)+zw).
Thus Re H>0 on the bidisc. For E=10^70 the function f=(E-H)/(E+H) is analytic and |f|<1 there.

Let N=1+i s(z+w)-zw and D=1-c(z+w)+zw. Then f=(ED-N)/(ED+N). Substitute rz,rw, normalize numerator and denominator by E+1, and solve coefficientwise. Writing L=r(Ec-is)/(E+1), J=-r^2(E-1)/(E+1), the coefficient F[j,k] of f(rz,rw) satisfies
F[j,k]=P[j,k]+L(F[j-1,k]+F[j,k-1])+J F[j-1,k-1],
where out-of-range coefficients vanish and P has coefficients (E-1)/(E+1) at (0,0), -r(Ec+is)/(E+1) at (1,0),(0,1), and r^2 at (1,1).
The finite sum over j+k<=128 contains 8385 coefficients. Exact directed integer intervals on scale 10^150 prove its sum of moduli minus one has lower bound 712577178497593033340374987/10^150 >0. Each complex coefficient is enclosed by two rational intervals, with absolute value bounded below using integer square roots. This is a valid finite Bohr-majorant violation at r. By continuity of the finite sum, violation also holds at some smaller radius, and therefore K_2<r.

## Reproduction and review

Run `node replay.cjs` (Node.js, no external dependencies). Original author-side replay and controls include rejection of the degree-94 Herglotz test at the new radius and rejection of the degree-128 finite Schur test at radius r-10^-54; these are controls for the particular finite proof, not a global lower bound. The coordinator independently recomputed the finite Schur sum using a different Python (j,k)-indexed interval implementation on scale 10^170. It returned a positive lower numerator 71257717849759303334044546118735232554268299584 (denominator 10^170) for the same 8385 coefficients.

This is an author-side exact computational proof of the upper bound; no independent third-party review, claim-specific native falsIF.ai verification, Governor scientific release, or full Lean proof is claimed. The separate conditional lower-bound transfer is deliberately omitted.

## Attribution

The analytic family is inherited from Patel, Jacob, Jiu, Feng and the preceding unitary-colligation research; the fixed rational two-state parameter is Feng's. See Feng's pinned proof and prior sources at https://github.com/kelvinfkr/tao-59a-certificate-20261207/tree/9202eb38a0f6dd76b556b76de73bbee11bd30a94 and the catalogue https://teorth.github.io/optimizationproblems/constants/59a.html. The improvement is the degree-128 finite majorant and E=10^70 exact witness. The original verifier here contains the numerical parameters and independently implemented interval recurrence, not copied upstream source code. Retain the catalogue asterisk pending qualifying external verification.
