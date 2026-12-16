# A 2 × 10^-25 scalar Gardner-root bracket
Zach Sparks — falsIF.ai, 16 December 2026. GPT-6.2 assisted in the derivation, numerical implementation, source review and preparation. Author-side local computation; no native falsIF.ai claim-specific validation or Governor release, independent-party replay, or full Lean proof of this refinement.

## Statement and scope
For the scalar fixed-point branch and free entropy defined in the [original 11 December proof](../README.md), in the same parameter rectangle, the unique zero satisfies
```
0.8330785997395792336890868 < alpha_star < 0.8330785997395792336890870 .
```
This exact interval is strictly inside the width-10^-21 interval proposed in [G. Du, catalogue PR #949, 16 December 2026](https://github.com/teorth/optimizationproblems/pull/949), width ratio 5000; no Du code or data used. Capacity interpretation inherits Shmalo's computer-assisted Theorem 1.1 and Ding–Sun's identification, not a new proof of the global conditions. This is a scalar-root refinement, not a claim of independently establishing the Ising perceptron capacity. Retain the asterisk for any capacity interpretation and distinguish publication of this reproducible computation from external certification.

## Proof
Use the definitions, analytic strip argument and uniform derivative certificate of the original proof pinned at [d4b366d](https://github.com/zpsparks2026/optimizationproblems/tree/d4b366d6e1e9d06cdfb927fca9be6ce648753326/falsifai-research/c80a-gardner-bracket); uniform.log blob a3526d0300820cd144f54e8eb860a3e3a7afb097. In particular R_q in (11,12), 0<P_psi R_q<1 and strict monotonic decrease of the energy along the unique fixed-point branch. Inherit that proof; no independent new execution of its uniform derivative program is claimed. At both new endpoints take q_left=0.56394908008455, q_0=0.563949080084565 and q_right=0.56394908008458. The directed calculation checks opposite residual signs at both bracket ends.

Write F=P(R_alpha(q))-q, H(q)=G(alpha,q,R_alpha(q)). Gaussian integration by parts in the original proof gives G_q=(psi-R_alpha(q))/2, G_psi=(q-P(psi))/2. Consequently H'=-R_q F/2. With -1<F'<0 and 0<R_q<12, the fixed point q* is a minimum and integration gives 0<=H(q_0)-H(q*)<=3(q_0-q*)^2<=6.75e-28. Hence the lower energy sign is certified by H(q_0)-6.75e-28>0, and the upper sign by H(q_0)<0. The exact residual, energy and stationarity-transfer endpoints are in point.log. In particular the first lower endpoint exceeds 7.4e-26 and the second upper endpoint is less than -8.9e-26. Strict monotonicity along the branch gives the interval.

The MPFR 4.2.2 program uses 224-bit directed arithmetic and 12,289 full symmetric mesh nodes, h=1/512, r=1/32, T=12+h/2. Inherit the original analytic bound 10^6 exp(-x^2/2) on the strip. The cotangent contour estimate gives horizontal error <=4T*10^6/(exp(2*pi*r/h)-1), vertical error <=4r*6e-26, and the two-sided Gaussian tail <=2*(M0+4*M1+4*M2), where M0=6e-32/12, M1=6e-32 and M2=12*M1+M0. The exact Fraction envelope.py proves their sum <1e-26 for each unscaled expectation (including the tighter exponential and strip inequalities); R rescales by alpha/(1-q). This replaces the previous deliberately loose 1e-24 envelope. Pointwise stationarity permits a common q enclosure far wider than an interval substitution at this precision.

## Reproduction
From this directory:
```sh
python3 envelope.py
g++ -O2 -std=c++17 point.cpp /lib/x86_64-linux-gnu/libmpfr.so.6 -o point
./point
./point bad-q
./point bad-sign
./point bad-budget
```
Normal exits 0, controls respectively 3, 4, 4, as observed. LP64 ABI declarations are inherited; use the official MPFR header for other ABIs. Reproduce the inherited uniform proof with the commands in ../README.md. Exploration logs record the two preliminary energy-only probes; the final executable additionally checks all four fixed-point signs and is the certificate, not the probes. No floating-point acceptance decisions. Exact rational ordering against Du's submitted endpoints is checked by envelope.py.

Attribution: Ding–Sun (2025), Huang (2024), Shmalo (2026, arXiv:2607.11010), Feng (8 Dec 2026), Du (16 Dec 2026). The present computation extends our own earlier MPFR proof and stationarity calculation. No third-party data redistributed.

SHA256 executed source and evidence:
- point.cpp cbd553eaf2a70c8c0eb986976c5c844305019c8b38e0f645aee93ba65f26c3f5
- envelope.py 95b1c32211c159901422047c621de1ec58741b91a0eba88b5d8e758cc5ab562c
- point.log 70daba55bd693456b7fa590b81beced2580fa83371883f0dbfa5aaee590d67c1
- envelope.log a9839b3122f5bcb2b50b4cd244f2f47ec1a19b5bf3365aa9c679b94ed2093470
- bad-q.log 678880541ba0b142850e9d9ee7f3866acfc10c5105f38cca6f6d4f3a234f74ab
- bad-sign.log 3f6c19ee5b49af0a6cf3d8a7ae671314fdc30f800607c54855afe9b739db5871
- bad-budget.log 07286f6d425b4dce2b466386c7f0e42ba3c6a684a98c97cf6539a573b79bf42c
