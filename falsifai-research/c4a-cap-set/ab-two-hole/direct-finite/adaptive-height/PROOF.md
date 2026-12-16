# Adaptive finite weighted-cap height and determinant-only physical extraction

16 December 2026 — Zach Sparks / falsIF.ai, GPT-6.2 mathematical and computational assistance. Conditional conventional supplement under Amendment C; not a capacity record, human review attestation, native receipt, Lean certificate or Governor release. Frozen targets 2.2297185 and 2.2297192 unchanged.

## 1. An ordinary strict price certificate suffices for a finite weighted cap

Use the pinned [direct finite proof](https://github.com/zpsparks2026/optimizationproblems/blob/098903126c261cec98a7427cac2140e9d5e5fd69/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/PROOF.md) with an actual seed cap of dimension m and size at least z^m. W_l(x) is the maximum weighted cap mass for nonzero weights 1/2 and zero weight x. Write a=z*eta*b*x/3, y=B/(eta*b*x), c=131, w=z*c*B/(3*b*x), L=a*w^c. The finite source-bound recursion gives W_(c^2*l)(y)>=L^l W_l(y) for every positive multiple l of m and W_m(y)>=1 by the all-nonzero cap.

Let e=c^2-1. Given a positive rational r>=R^b/a and the ordinary exact strict price certificate L>r^e, put P=L/r^e>1. For H>=1 set S_H=1+c^2+...+c^(2H-2). Choose the least H with 1+S_H(P-1)>r; it exists since S_H>=H and P-1>0. Bernoulli gives P^S_H>r, including the case r<=1. Since e*S_H=c^(2H)-1, L^S_H>r^(c^(2H)). Iterating the actual two-level recursion H times and the final b-block recursion yields

    W_(b*m*c^(2H))(x) >= a^(m*c^(2H)) L^(m*S_H) > R^(b*m*c^(2H)).

Every recursion uses a finite distribution of maps and translations and an actual finite cap of maximum mass. No limit or asymptotic amplification premise is needed. The strengthened fixed-height tests remain useful for small explicit H but are no longer essential for finite existence.

## 2. The uniform physical loss also allows unequal heights

For each of the four prices s,v,p,q choose its H_R independently. Let L_R=b_R*m*c^(2H_R), b_R=249,637,141,181. Product repetition and padding with the all-nonzero mass-one cap give mass >=2^(-L_R)*R^k at every k>=0, since 1<R<2. The genuine seed likewise gives ordinary cap size >=2^(-m)*z^k by binary padding because 2<=z<3. The pinned [physical construction](https://github.com/zpsparks2026/optimizationproblems/tree/c90e1607e7b4dd3ba936b8a6a4928cf0b97514d6/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/actual-fiber-pullback) uses the four star calls, two sign calls, one p, one q and one seed call. Grouped across the whole path the common loss is 2^-E where E=4L_s+2L_v+L_p+L_q+m, regardless of the number of macros. The existing H_R=3 gives E=m(2592*131^6+1). Actual node recovery, geometry, synchronization and trace count remain source dependencies, not newly proved in this supplement.

## 3. Determinant-only finite matrix transfer

Let J=((a,b),(c,d)) have positive integer entries, G>a be a positive integer, A=G-a and Delta=bc-A(G-d)>0. The vector v=(b,A)^T satisfies Jv=Gv+(0,Delta)^T. Hence

    J^2 v = G^2 v + Delta*(b,G+d)^T >= (G^2+Delta) v.

This uses G+d>=A. Choose K0=max(1,ceil(b/a),ceil(A/c)), so K0 J e0>=v, e0=(1,0)^T. Let h=ceil(G^2/Delta), and let t>=0 be least with 2^t*b>=K0*G. For any integer E>=0 put k=h(E+t+1), n=2k+1. By monotonicity of nonnegative matrix multiplication, K0 J^n e0 >= (G^2+Delta)^k v. Bernoulli gives (G^2+Delta)^h>=2G^(2h). Therefore

    K0*(J^n)_00 >= b*(G^2+Delta)^k
                 >= b*2^(E+t+1)*G^(2k)
                 >= K0*2^(E+1)*G^n
                 > K0*2^E*G^n.

Cancel K0. Given the actual source weight matrix K with entrywise K>=tau^D J/G (the exact floor certificate), and a genuine physical cap of dimension Dn and size N>=2^(-E)*(K^n)_00, this proves N>tau^(Dn). Cartesian powers establish the strict capacity bound. This removes the need for an additional fixed r>G slack determinant and two separate initial-vector tests, not for the actual source construction.

## 4. Frozen rows and evidence

G=10^12, D=994, all weighted heights fixed at H=3 as previously certified. Use the binary width-one seed and recurse with each new sufficient width. The new sufficient dimensions are 156253732953077975362 at 2.229; 103292695750669229533001530649162702290305282 at 2.2297185; and 14848679754002310297013973483604951798302964847773439480878289555234 at 2.2297192. These improve the prior sufficient widths by integer factors at least 8,333, 16,414 and 148,682, respectively. The third round uses z=2.229709, below the preceding strict target. These are theoretical construction dimensions, not enumerated caps or new capacity digits.

The exact independent connector-side JS calculation used the pinned direct results blob 43b0d892952ce578593b621fee7adba7b11854e3 at [098903126c](https://github.com/zpsparks2026/optimizationproblems/blob/098903126c261cec98a7427cac2140e9d5e5fd69/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/direct_results.json), SHA256 fa91d2b5a30e310804f71b5ea316d31e0317b0834daf3a14de390ef66cb22807. Run node check_width.cjs direct_results.json; the checked mathematical function is the exact one executed in the connector. No new price or trace search or giant integer power was performed.

A separate exact Python implementation compared all three frozen source floor matrices against the prior floor certificate JSON (SHA256 9f8065ae81a7879d513cdcdd63d2bf9d8f5461e0b196190fccc5d1c9ec7720c2) and exercised 75 adaptive-height controls, 3,939 exact small matrix powers, 667 nonpositive determinant rejections and 3 non-strict price rejections. Both actual Python replays matched byte-for-byte (checker SHA256 0b329102001eb5e2d3127fecd2c059a3f38124b7101e57e8da26563eeae1647a; result SHA256 4cf35dbe1d49adb4f1e2182db3cc21396d18bf754b3ab3689a1a22b6a0c06ec3). The full local evidence package delivered to the owner includes these Python sources, actual logs and input files. Regenerate the floor certificate from the pinned [floor_binding.py](https://github.com/zpsparks2026/optimizationproblems/blob/c90e1607e7b4dd3ba936b8a6a4928cf0b97514d6/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/actual-fiber-pullback/floor_binding.py) using the exact coefficient reconstruction documented in the direct finite proof. No original third-party table is redistributed.

Credit Gu for the simultaneous node law, weighted recursion and price rows; Wu/deletfsi for flag tables and scores; Lu for the physical alphabets; Lin/LaVerdi/DEGKM for the gadget. The conventional adaptive transfer and determinant-only proof are model-assisted falsIF.ai work, without a novelty claim. Current 16 December catalogue comparator 2.2297163382*; independently verified 2.229671139787. The historical 2.2296496060029718 is overtaken. No record claim: the assembled source proof requires end-to-end review, including the catalogue's human contributor verification of all AI-provided information. No independent native admission, Lean build, Governor disposition or Amendment A submission occurred. The previous scoped native observations retain their original scopes. Both candidates remain conditional.
