# A posteriori secant transfer: scalar Gardner root

Zach Sparks — falsIF.ai, 16 December 2026; GPT-6.2 assisted mathematical derivation and exact arithmetic. This is an author-side mathematical consequence of pinned earlier computations, not new native execution, independent-party replay, or a global Ising perceptron capacity proof.

## Result
For the identical scalar fixed-point branch:
```
0.8330785997395792336890868681 < alpha_star < 0.8330785997395792336890869179
```
Width 4.98e-26, strictly nested in the earlier 2e-25 bracket and G. Du's proposed 1e-21 interval ([PR #949](https://github.com/teorth/optimizationproblems/pull/949), 16 Dec 2026). This improves our scalar enclosure by 200/49.8, and the submitted Du width by 1000000/49.8 (>20080). It is a scoped scalar result, not a new capacity record; the Shmalo/Ding–Sun global transfer retains its earlier status.

## Exact argument
Use the [original proof](https://github.com/zpsparks2026/optimizationproblems/blob/d4b366d6e1e9d06cdfb927fca9be6ce648753326/falsifai-research/c80a-gardner-bracket/README.md), its uniform.log (blob a3526d0300820cd144f54e8eb860a3e3a7afb097), and [output-direct.txt](https://github.com/zpsparks2026/optimizationproblems/blob/d4b366d6e1e9d06cdfb927fca9be6ce648753326/falsifai-research/c80a-gardner-bracket/output-direct.txt) (blob d349bce84b56f1c101024a515190b8caf2395d5e). Denote the free energy on the branch by E(alpha). The original proof gives E'=L(q(alpha))<0, L'(q)=-R_alpha(q)/(2 alpha), 1<R_alpha(q)<4 and alpha>0.8 throughout the certified rectangle. The expression for L' is independent of alpha since R_alpha is proportional to alpha. Consequently |L'|<5/2 on the q interval, and the oscillation of -E' is less than (5/2)(q_max-q_min). The mean-value theorem on the old alpha endpoints A,B yields -E'(xi)=(E(A)-E(B))/(B-A). Therefore, throughout [A,B],
```
0 < -E' <= (gA-gB)/(B-A) + (5/2)(q_max-q_min) < 1.087,
```
where gA is the logged outward upper endpoint at A and gB the logged outward lower endpoint at B. This uses the original differentiable branch and its full uniform derivative enclosure, not a secant assumption of linearity.

The [newer stationary certificate](https://github.com/zpsparks2026/optimizationproblems/blob/0eebe2de149cce4ca134384bc2f1788871fae8ea/falsifai-research/c80a-gardner-bracket/stationary-refinement-20261216/point.log) (blob 9ef0092438c92f2be4f25bbf01907f0a7843e95a) gives E(a)>=ga>0, E(b)<=gb<0. Integration of the uniform slope upper bound gives E(l)>=ga-1.087(l-a)>0 and E(u)<=gb+1.087(b-u)<0. Unique-root monotonicity proves the claim. All comparisons below are exact integer arithmetic. No new Gaussian evaluations; all earlier strip, quadrature, and uniform derivative premises remain explicitly inherited. Prior MPFR execution logs are not independently rerun here.

## Reproduce
Save the following as secant.cjs and run node secant.cjs. The exact arithmetic was executed in the author's JavaScript environment, all inequalities passed, and three over-tightened bound controls were rejected. The controls test sufficiency of the stated slope enclosure, not falsity of an actual tighter bracket.

```js
const S=10n**70n;
function n(x){let [m,e="0"]=x.toLowerCase().split("e"),sg=m.startsWith("-")?-1n:1n;m=m.replace(/^[-+]/,"");let [a,b=""]=m.split(".");return sg*BigInt(a+b)*10n**BigInt(70-b.length+Number(e))}
function chk(cond,msg){if(!cond)throw Error(msg)}
const a=n("0.8330785997395792336890868"),b=n("0.8330785997395792336890870"),l=n("0.8330785997395792336890868681"),u=n("0.8330785997395792336890869179"),A=n("0.8330785997395792"),B=n("0.8330785997395793"),gA=n("3.66205267985503951069744604922274594e-17"),gB=n("-7.20748034922627566808034830293179027e-17"),ql=n("0.56394907949"),qh=n("0.56394908030"),D=n("1.087"),ga=n("7.40321679028510716714593256746951e-26"),gb=n("-8.93252920772285386706765850915231e-26");
chk(2n*S*(gA-gB)+5n*(qh-ql)*(B-A)<2n*D*(B-A),"derivative bound");
chk(a<l&&l<u&&u<b,"strict nested");
chk(D*(l-a)<ga*S,"lower sign");chk(D*(b-u)<-gb*S,"upper sign");
const duA=n("0.833078599739579233689"),duB=n("0.833078599739579233690");chk(duA<l&&u<duB,"Du");
const controls=[D*(n("0.8330785997395792336890868682")-a)>=ga*S,D*(b-n("0.8330785997395792336890869178"))>=-gb*S,2n*S*(gA-gB)+5n*(qh-ql)*(B-A)>=2n*n("1.086")*(B-A)];
chk(controls.every(Boolean),"control rejection");
console.log("PASS width (in units 10^-70)",(u-l).toString(),"Du width ratio floor",((duB-duA)/(u-l)).toString(),"controls",controls);
```

Attribution and source status: Ding–Sun, Huang, Shmalo, Feng, Du, and our prior author-side directed computation, as documented in the original and stationary proofs. No third-party source code/data redistributed. No native claim-specific validation, Governor release, Lean proof of this new result, or external independent confirmation. No catalogue PR or acceptance claimed.
