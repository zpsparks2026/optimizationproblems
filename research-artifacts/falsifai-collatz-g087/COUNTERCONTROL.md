# G087C — exact countercontrol to a relaxed zero-sum integer obstruction
December 12, 2026. Local adversarial arithmetic, not native validation.

A tempting next assertion is that a strictly ordered positive integer rank signal h with ratio<2, bounded E in {-2,-1,0,1,2} and sum E=0 cannot obey 2^d_i h_rho(i)=3h_i+E_i. This is false even with the clock k/m>log2 3 and with a full integral twice-shift inverse. The exact counterexample is m=5,k=8,s=2, rho(i)=i+2 mod 5 and d=(2,2,2,1,1):
  h=(11,10,8,7,6), E=(-1,-2,0,1,2).
All five affine recurrences hold, sum E=0, 11/6<2, and the rank order is strict. Also 2^8>3^5.

For ell=1 let U(v)=(2v_4,v_0,v_1,v_2,v_3), Delta=U-I. The exact integral inverse twice gives
  g=(73,63,55,48,42), y=(489,426,371,323,281),
  Delta y=g, Delta g=h.
The reconstructed forcing f=(17,14,11,9,9) satisfies 2^d_i y_rho(i)=3y_i+f_i and Delta^2 f=E. Thus even full integral inverse and zero-sum small forcing are insufficient when original forcing is unrestricted. Crucially f is NOT in {1,2}; this is not a physical Collatz lift and does not satisfy large-period or exceptional-rate hypotheses. It is a negative control for the relaxed assertion only, not a counterexample to G087A/B. All equalities were checked directly with exact BigInt. No enumeration or new compute budget used.

Decision: the next genuinely independent target must use the simultaneous original binary forcing and physical valuation constraints, not just order, ratio, zero-sum second forcing or integral inversion. No mathematical closure or record claim.