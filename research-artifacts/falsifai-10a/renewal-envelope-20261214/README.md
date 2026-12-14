# Conditional renewal-envelope improvement — 14 December 2026

Zach Sparks (falsIF.ai); mathematical exploration and exact arithmetic by GPT-6.2. Independent of, and explicitly building on, G. Du's fixed rounding kernel and Gu's stopping-rule construction. This is a **Category C conditional research note, not an established record, catalogue submission, native falsIF.ai receipt, Governor release, or kernel-certified theorem.** No novelty or priority claim is made for the stopping rule or the underlying rounding kernel.

## Source and status

Gu's open [Tao catalogue PR #815](https://github.com/teorth/optimizationproblems/pull/815), submitted 2026-12-14, reports \(K_G^\mathbb R<1.77966856\) and a lower bound \(1.77325029862512\). The current catalogue on December 14 still lists Du's \(1.77966891^*\). Gu's [proof](https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/blob/d94d46aded5a78898a771ecf8aef09ceafa775fb/real-grothendieck-constant/PROOF.md), especially Sections 2–5, is the source of the stopping rule and cancellation inequality. Du's [proof and original data](https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245) specify the physical kernel. No upstream source files are redistributed here. The replay fetches the four pinned original files and checks their Git blob hashes.

The original Du tail replay reportedly fails on 44 of 2048 panels in Gu's environment; Gu reports successful bisection into 4096 panels and a recomputed RMS below 824519. These are externally reported, not reproduced here. The present proof assumes the projected head interval enclosures and the total head error \(E\le 2\cdot10^{-15}\) in Du §5, and the valid whole-circle derivative upper bounds from the repaired Gu/Du pipeline. We independently recompute the exact finite arithmetic from stored source inputs, not the underlying numerical integrals. Overlap of the two stored coefficient intervals alone does not establish their physical validity.

## General slope and exact transfer

Let \(D\) be Du's normalized odd realizable correlation kernel, with zero-mean signs, absolutely summable coefficients, and \(W(D)=D_1-\sum_{k\ge3}|D_k|\). For any slope \(s>1\), define \(a_s(x)=2\Phi(sx)-1\), \(d_s(x)=1-|a_s(x)|\), \(r=s^2/(1+s^2)\), and \(\lambda=(1+s^2)/2\). Apply Gu's stopping rule with probability \(p\): fresh common Gaussian projection; each unsolved input independently signs with probability \(|a_s|\), otherwise continues. With probability \(1-p\) finish with a fresh realization of \(D\). Almost sure termination follows from the independent stopping coin. Conditioning on both, one or neither input continuing gives
\[
 R=(1-p)D+p(L+CR),\quad L(t)=\arcsin(rt),\quad C(t)=\mathbb E[d_s(X)d_s(Y)].
\]
The mixed one-continuation cases vanish by zero mean and independence of future rounds. The even power series \(C\) has nonnegative coefficients by the Hermite expansion, while \(L\) has nonnegative odd coefficients. Put
\[
 b=\tfrac2\pi\arctan(1/s),\quad C_0=b^2,\quad c=C(1)=2L(1)/\pi+2b-1<1,\quad x=R_1=\frac{(1-p)D_1+pr}{1-pC_0}.
\]
These follow from Gaussian sign correlation and \(d_s=1-|a_s|\). For \(j\ge1\), integration by parts using the Hermite identity gives
\[
 B_j=\sum_{\ell=0}^{j-1}\frac{(-1)^\ell(2j-1)!(j-1-\ell)!}{2^\ell\ell!(2j-1-2\ell)!\lambda^{j-1-\ell}},
 \quad \mathbb E[d_s(X)\mathrm{He}_{2j}(X)]=-\frac{s}{\pi\lambda}B_j,\quad
 C_{2j}=\frac{s^2B_j^2}{\pi^2\lambda^2(2j)!}.
\]
Indeed, \(d_s'=-2s\,\mathrm{sgn}(x)\varphi(sx)\) almost everywhere and the odd Gaussian moment integral is \(\int_0^\infty x^{2h+1}e^{-\lambda x^2}dx=h!/(2\lambda^{h+1})\).
The series for \(R\) is the absolutely convergent Neumann series since \(p c<1\). With \(T=R-xt\),
\[
 T=(1-p)(D-D_1t)+p[L-rt+xt(C-C_0)]+pCT.
\]
For any finite collection of verified negative coefficients \(D_{2j+1}\le -A_j<0\), let \(h_j\le L_{2j+1}+xC_{2j}\), \(h_j\ge0\). The identity \(|u-v|=u+v-2\min(u,v)\) for \(u,v\ge0\) and the absolute-coefficient norm yield
\[
 M=\sum_j\min((1-p)A_j,ph_j),\qquad
 (1-pc)W(R)\ge(1-p)W(D)+p[2r-L(1)-2x(c-C_0)]+2M.
\]
This is Gu's inequality, with a general slope and an extended set of cancellation degrees. For all higher degrees where the continuation term is not explicitly evaluated one may use \(h_j=L_{2j+1}\), because \(x>0\) and \(C_{2j}\ge0\). Ignoring further negative coefficients is conservative. For any finite real matrix, realizability gives a sign-correlation value at most \((\pi/2)S(A)\); each tensor-power coefficient contributes at most \(V(A)\) in absolute value. Taking the supremum gives \(K_G^\mathbb R\le \pi/(2W(R))\). This is dimension-free and does not assume a finite-dimensional upper bound.

## Exact source-linked numerical argument

For the 1604 stored coefficients, form the conservative hull of both source interval arrays and subtract \(E\) only once from the head signed norm. For each odd degree \(k\ge3\), if \(u_k+E<0\) then \(A_{(k-1)/2}=-u_k-E\) is a safe negative-coefficient magnitude. Conditional on the head enclosures, this obtains 423 negative degrees. The code uses 275 with \(j\le511\), evaluates the continuation term for \(j\le31\), and uses the arcsine term alone above that. The parent panel RMS is bounded from the exact stored decimal endpoints. For each odd \(k\ge1605\), convexity gives \(2k^{-8}\le\int_{k-1}^{k+1}u^{-8}du\). Thus the tail bound is \(C_4/\sqrt{14\cdot1604^7}\). The integer square root is rounded outward. Conditional on the repaired panel coverage, the parent RMS bound is sufficient; using the additional reported RMS bound \(824519\) gives the tighter option.

The fixed parameters are \(s=159/50\) and \(p=8183/10^{10}\), selected by a numerical parameter screen (not a global optimum claim). Every comparison in replay.mjs uses outward fixed-point integer arithmetic at scale \(10^{30}\); 64-term alternating arctangent bounds (Machin's identity), 512 arcsine terms and the geometric remainder, exact factorials, and signed floor/ceiling operations. The output proves the following strictly **conditional** numerical implications:

| Numerical premise | W(R) lower (rounded down) | K upper (rounded up) | Candidate |
|---|---:|---:|---:|
| Valid repaired original parent bounds | 0.882634197431283763 | 1.779668555066595122 | 1.7796685552 |
| Additionally valid child RMS <= 824519 | 0.882634201702616756 | 1.779668546454242462 | 1.7796685465 |

A separate Python Fraction implementation using only 20 low-degree negative coefficients reproduces the parent target 1.7796685552 and the slightly weaker child-RMS target 1.7796685466. Eight structural mutations are rejected, and two deliberately overtight numeric targets fail the envelope comparison. These are not counterexamples to the overtight inequalities. No OS run of the public Node fetch wrapper or upstream C++/Arb replay was performed here.

## Exact missing obligation

Use source_validate.py with a locally checked-out Du revision, its original MPFR-1024 C++ head engine and python-flint, on an independently qualified executor. Mode head saves the fresh head and requires its full interval containment in the stored hull (not merely overlap); if containment fails, reclose with fresh outward intervals rather than assume the old hull. Mode tail-parent verifies Gu's bisected partition, each child below its parent bound and the original analytic head allowance. Mode tail-tight independently enforces the exact additional comparison C4 <= 824519 inside the upstream Arb verifier, not a binary64 print. The wrapper checks all upstream Git blob IDs and changes no source file on disk. It is staged, not executed. Further independent analytic review of Du §2–5 and actual source-matched evidence are required for this note's A eligibility; native falsIF.ai qualification/validation and Governor disposition remain outstanding. No record count, no submission to Tao, no native verification claim.
