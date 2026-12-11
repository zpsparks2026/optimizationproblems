/*
Zach Sparks (falsIF.ai), with GPT-6.2 assistance, 2026-12-11.
Stage A exact upper bound for Erdős minimum overlap C1b.
Pinned source QUANTÆGIS, https://github.com/quantaegis-research/erdos-minimum-overlap/tree/97bf27abfaec021f64261efa9eeb62ecc5b39d09
construction.json SHA256 5ebda505e14a5b4f1fa4601e7194c3c5dd2a340288978389ad2b713e413178ce
git blob faafff792e244a6398fef1df91048093f02e699b. Credits Corollary Labs original 6848-cell witness, MIT, a23da9839b1e706f9b3ef8c5906f1968a4d97d83.
No source heights redistributed. Download from original pinned source and run:
  node QUA_TWO_CELL_20261211.cjs construction.json
Exact bound: 1576496289973924059700945647/4139362006360490294193946624 < 0.380854896854032139438.
All 13,695 lags checked by two different exact algorithms, author-side.
Mathematical transfer: partition [-1,1] into N equal cells and set f=x_i/D on each.
Set g=1-f on [-1,1], extend f,g by zero elsewhere. Range and 2 sum x=ND
give admissible f,g with integrals one. For shift -2k/N, overlap integral is
2*T(k)/(ND^2), T(k)=sum_i x_i(D-x_(i-k)), omitting out-of-range terms.
Each pair of translated cells overlaps over a piecewise-affine length with
breakpoints in (2/N)Z; therefore the whole overlap is affine between these
breakpoints and vanishes outside [-2,2]. Checking ALL signed grid shifts
proves the global supremum for this explicit witness. The infimum over
admissible f is at most this value. No assumption about optimizer validity
or universal lower bounds is needed.
Selection: minimize the two active signed-lag gradients for a two-cell transfer,
then binary-search the discrete convex max of nonzero-lag quadratics (only
k=0 has negative curvature); independently check k=0 and all lags after transfer.
a=2349, b=976 (zero-based), +4747,-4747. Previous max at +788.
Neighbor s=4746: max 1576496289973924420443596525; s=4748: max
1576496289973925041117114639. These are diagnostic, not needed for proof.
Local/model-mediated exact arithmetic; not native falsIF.ai execution, no
native admission/receipt, Governor release, Lean or third-party review.
No new paid resources, hosted dispatch, or change to protected H103/82a.
*/
const fs=require('node:fs'),crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
const req=(p,m)=>{if(!p)throw Error(m)};
req(crypto.createHash('sha256').update(raw).digest('hex')==='5ebda505e14a5b4f1fa4601e7194c3c5dd2a340288978389ad2b713e413178ce','source hash');
const j=JSON.parse(raw),n=j.N,D=BigInt(j.D);
req(n===6848&&D===1099511627776n&&j.H.length===n&&j.H.every(v=>typeof v==='string'&&/^[0-9]+$/.test(v)),'format');
const h=j.H.map(BigInt),a=2349,b=976,s=4747n;
const admissible=x=>{req(x.length===n&&x.every(v=>0n<=v&&v<=D),'range');req(2n*x.reduce((p,q)=>p+q,0n)===BigInt(n)*D,'mass')};
admissible(h);req(h[a]===569425607200n&&h[b]===1062687878737n,'source cells');
const x=h.slice();x[a]+=s;x[b]-=s;admissible(x);
const w=24;req(BigInt(n)*D*D<(1n<<96n),'no carry');
const pack=v=>BigInt('0x'+v.slice().reverse().map(z=>z.toString(16).padStart(w,'0')).join(''));
const all=v=>{const p=(pack(v)*pack(v.map(z=>D-z).reverse())).toString(16).padStart(w*(2*n-1),'0');req(p.length===w*(2*n-1),'overflow');return Array.from({length:2*n-1},(_,i)=>{const e=p.length-w*i;return BigInt('0x'+p.slice(e-w,e))})};
const T=all(h),U=all(x);
const direct=(v,k)=>{let z=0n;for(let i=Math.max(0,k);i<Math.min(n,n+k);i++)z+=v[i]*(D-v[i-k]);return z};
const g=(i,k)=>(i-k>=0&&i-k<n?D-h[i-k]:0n)-(i+k>=0&&i+k<n?h[i+k]:0n);
let old=-1n,M=-1n,ks=[];
for(let i=0;i<U.length;i++){const k=i-n+1,q=k===0?2n:k===a-b||k===b-a?-1n:0n;req(U[i]===direct(x,k),'direct mismatch '+k);req(U[i]===T[i]+s*(g(a,k)-g(b,k))-s*s*q,'delta mismatch '+k);if(T[i]>old)old=T[i];if(U[i]>M){M=U[i];ks=[k]}else if(U[i]===M)ks.push(k)}
req(old===1576496289984223177668478480n&&M===1576496289973924059700945647n&&ks.join(',')==='-211,211','max');req(M<old,'strict');
const Q=4139362006360490294193946624n,ceiling=380854896854032139438n;
req(BigInt(n)*D*D===2n*Q&&M*10n**21n<ceiling*Q&&(ceiling-1n)*Q<M*10n**21n,'decimal');
const controls=[];for(const [name,fn] of [['mass',()=>{const v=x.slice();v[a]++;admissible(v)}],['range',()=>{const v=x.slice();v[a]=D+1n;v[b]-=D+1n-x[a];admissible(v)}],['false max',()=>req(direct(x,211)<=M-1n,'false max')]]){let rejected=false;try{fn()}catch{rejected=true}req(rejected,'control '+name);controls.push(name)}
console.log(JSON.stringify({N:n,D:String(D),mass:String(x.reduce((a,b)=>a+b,0n)),oldMax:String(old),max:String(M),maximizingSignedShifts:ks,exactBound:[String(M),String(Q)],ceiling:'0.380854896854032139438',allDirectAndDeltaChecks:U.length,negativeControls:controls},null,2));
