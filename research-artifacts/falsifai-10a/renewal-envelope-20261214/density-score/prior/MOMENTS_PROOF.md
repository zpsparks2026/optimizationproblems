# Independent numerical Gaussian moment reconstruction (conditional research)

Date: 2026-12-14. Zach Sparks / falsIF.ai; GPT-6.2 execution. This is a scoped numerical reconstruction, not a completed new Grothendieck bound or native falsIF.ai receipt. It uses no stored numerical moment values during generation. Source attribution: Du's physical construction and moment definitions, commit ed68015ea7e61bdfcbac35adeb7af9b971d92245, https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245/upper-bound-exact . The physical source blob is 047483ec8440c8ce7e9f420874a43bdddf065df3 and tail blob is 958268fddb917f442a15c5e589ab45ce04d1d169. Obtain upstream input separately under its rights; no upstream input is redistributed here.

## Mathematical enclosure

For the rational physical profile B(x) = ell*x + sum c_j sin(w_j*x), and nonnegative derivative multiplicities s=(s1,s2,s3,s4) of weighted degree at most 8, integrate the entire function
f(z) = prod B^(r)(z)^s_r * exp(i*d*B(z)) * exp(-z^2/2)/sqrt(2*pi).
The relevant real or imaginary part is even by parity; the opposite part integrates to zero. In the strip |Im z|<=a=1/8, bound
L_r(a)=|ell|*[r=1]+sum |c_j|*w_j^r*cosh(w_j*a),
I(a)=|ell|*a+sum |c_j|*sinh(w_j*a).
The integral of |f(x+iy)| over x on either boundary is at most M=prod L_r(a)^s_r*exp(a^2/2+d*I(a)), since the Gaussian integrates to one. The uniform Gaussian decay also justifies contour shifts and the absolutely convergent Poisson summation formula. Shift the Fourier integral in the sign of the Fourier frequency to obtain |hat f(2*pi*k/h)|<=M*exp(-2*pi*a*|k|/h). Summing the nonzero geometric series gives absolute trapezoid error <=2*M/(exp(2*pi*a/h)-1). See also Trefethen and Weideman, The Exponentially Convergent Trapezoidal Rule (2014), DOI 10.1137/130932132, theorem 5.1. Omitting the grid points |x|>R contributes at most 2*prod L_r(0)^s_r*exp(-R^2/2)/(R*sqrt(2*pi)), by monotonic Gaussian summation versus its tail integral and Mills' inequality.

The 60-digit directed Decimal interval implementation uses exact rational Machin bounds for pi, correctly rounded exp and sqrt enlarged outward, and quadrant-reduced sin/cos Taylor polynomials on [-1,1] with remainder <=1/57!. Interval rotation recursions are reset for inner harmonics every 16 nodes. Fixed-point integers at scale S=2^100 enclose the weighted amplitude and trigonometric factors. If errors per scaled integer factor are at most eA and eT, the exact integer dot sum divided by S^2 differs from the true finite sum by at most (n*eA*S+eT*sum |A_k|)/S^2, using |true trig|<=1. Add the strip and discrete tail errors.

Outer-profile differentiation uses exact Laurent polynomials for U^(r) = i^(r-1) V_r(exp(i*S)). Bell polynomials come from enumerating labelled set partitions independently. Coordinate-homogeneous partitions yield 34 grouped derivative moments and 102 cosine-weighted final moments. Rational products and sums use outward interval endpoint minima/maxima, and conjugate frequency pairs are combined only after checking Laurent symmetry and phase parity. The 25 needed one-dimensional derivative multiplicities and 83 even frequencies (0 through 164) yield 2075 one-dimensional moment enclosures. All 12876 assembly terms are included.

## Actual evidence

Run 1: h=1/256, R=16, 4097 nonnegative grid nodes, precision 60, 102 moment enclosures at denominator 10^30; max absolute one-dimensional error <3.235e-27; max final interval width 6.20936881e-22. Each of the 102 independently generated intervals contains the corresponding pinned source decimal ball (including source radius r+1), via exact integer comparison with normalized key whitespace. This does NOT establish that the narrower source intervals themselves are valid; use fresh intervals for subsequent energy transfer.

Run 2: h=1/224, R=16, 3585 nodes, precision 70, 102/102 overlap run 1, 102 shifted adverse controls rejected. Max final width 5.43348853e-22. A separate h=1/320 run reached all nodes but hit the execution ceiling before saving; no evidence claimed. No additional paid computation.

The actual runs used a locally transferred five-field subset whose canonical JSON SHA-256 fa2036194ab1928733eb39c3a5f5e8b8abffb2a66e9827d07efef66173956d45 was independently reproduced directly from the pinned source via GitHub. Full raw checkout was unavailable locally. The script checks the pinned raw Git blob by default; --subset is only for explicit subset reconstruction. Source code blob 02e3c895bff751aa2790d3bd357ea07938231aa8 is byte-identical to the executed script.

## Replay

From the directory containing ehead_decimal.py and moments_decimal.py:
    python -I -B moments_decimal.py /path/to/pinned/physical.json --output moments256.json
    python -I -B moments_decimal.py /path/to/pinned/physical.json --prec 70 --h-inv 224 --output moments224.json
    python -I -B moments_compare.py moments256.json moments224.json /path/to/pinned/c10a_v2_tail.json

The physical file path is determined from the pinned upstream Git tree by its blob above. Use the independently enclosed moment values in the subsequent Loewner energy contractions; do not assert source precision. The 890 Loewner envelopes, fourth-derivative panel magnitudes, physical head coefficients, and complete conventional transfer remain open. No record, catalogue submission, native receipt, Governor release or full Lean certification is claimed.
