# Exact skew-dual elimination for five-dimensional quartet pricing
Zach Sparks — falsIF.ai; GPT-6.2 derived the algebra and independently replayed exact rational identities. 2026-12-12. Supplementary solver theorem; not an unrestricted kissing-number improvement. Native observation and external review pending.

## Statement and proof
Let H be any trace-zero real symmetric 5x5 matrix, with eigenvalues x_i and Q=sum x_i², R=sum x_i³, T=sum x_i⁴. Cauchy on the other four entries gives x_i²<=4Q/5. The two quadratic forms
C(a,b)=a²Q+2abR+b²(T-Q²/5)
and
J(a,b)=3a²Q-2abR+b²(4Q²/5-T)
are nonnegative for every real a,b: C is the squared norm of a x_i+b(x_i²-Q/5) summed over i, and J=sum_i (4Q/5-x_i²)(a+b x_i)². In particular the existing skew form S(a,b)=a²Q+2abR+(9/20)b²Q² has the exact identity
S(a,b)=(3/4) C(a,b)+(1/12) J(a,-3b).
This needs only the two Gram forms; no additional spectral inequality or irrational factorization. All multipliers are rational and nonnegative.

On a profile branch 0<=Q<=u, the inherited signed linear constraint L=cQ+e R, e in {-1,1}, c>=0 and c²>=9u/20, is redundant for certificate search in the following stronger sense. For c>0 put a=c/2. Then L=a S(1,e/(2a))+D(Q), where D(Q)=c Q/2-9Q²/(40c)=Q(20c²-9Q)/(40c)>=0 on the branch. For c=0 the premise forces u=0, hence Q=0; use a=1 and D=-Q-9Q²/80, zero on the branch. The existing signed localizer M=sQ+e R-Q²/(5s), s>0 and s²>=4u/5, similarly equals a S(1,e/(2a))+D(Q), a=3s/8, D(Q)=5sQ/8-Q²/(2s)=Q(5s²-4Q)/(8s)>=0. Both identities follow by expansion and preserve rational coefficients exactly.

## Transfer to the solver
Use the inherited 16-coordinate profile p, which includes Q and Q², and linear quartet lift L4 (expectation over uniform distinct-label quartets equals the full-code functional). For any nonnegative weight w on a spectral form L or M, replace the weighted form by its two nonnegative C/J terms and add w times the coefficients of D to beta at the Q and Q² slots. The full polynomial on every quartet is IDENTICAL by linearity of the lift, not merely identical in expectation. If the original profile lower bound is m=min_{p in P} beta·p, the transformed lower bound m' is at least m because D>=0 on every profile fiber. The same cell upper bounds therefore remain valid, and strict separation cannot deteriorate. If D has positive minimum delta on a nonempty branch, the minimum increases by at least w delta. For a skewPSD term alone use the first identity with no beta change. Thus the three signed/skew families can be eliminated without loss from this certificate search (the centered/rank families remain). No changes to the active worker's optimizer or certificate are asserted. Proof works for every code with the stated branch premises, but does not establish that any actual global dual separates all 43-point configurations.

Illustration only, not an actual solver certificate: on Q in [4,9], c=21/10 and s=3 satisfy the cap premises, and for unit weights the exact minima of the respective concave D polynomials are 27/35 and 27/8, so the guaranteed profile-bound improvement is 1161/280. It is a property of the substitution, not a measured physical bound or a measured solver speedup.

Reproduce: node replay.js. The code checks the coefficient vectors independently over rationals, both cap endpoints and 39 interior points for 48 rational c/s values and both signs, a Q=0 edge case, and violations beyond the assumed cap. Finite checks corroborate the universal algebra above.

Inherited method: the publicly posted quartet-pricing interface at https://github.com/zpsparks2026/optimizationproblems/blob/c76e60c77d688b4e57a1c04244cc5576d3e9a380/research-notes/tao-029-continuum-pricing/README.md ; existing research source quartet16.js (private exact-fiber commit 34afb67a658866248c1af7e5e46c1fb3fb8d9706) reviewed for correspondence. No third-party data or code redistributed. No novelty/priority claim. Current external comparator: Tejasvi Singh Tomar, preprint first posted 2026-10-27, reports tau5<=43, DOI 10.5281/zenodo.23638108; Tao catalogue still lists 40–44, https://teorth.github.io/optimizationproblems/constants/29a.html. This note changes neither bound. No native execution, full kernel certification, Governor release, or external independent verification claimed.
