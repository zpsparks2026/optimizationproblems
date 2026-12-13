/*
PROPOSED independently authored 93a moment verifier, 2026-12-13, Zach Sparks (falsIF.ai), GPT-6.2.
Source pin and exact digest as in verify-tail.cjs. No source data redistributed.
Composite closed Newton-Cotes (n=48, 20 blocks, N=960 uniform subdivisions). All Gaussian node values via decreasing-ratio recurrence from exact nearest grid index. Positive ratios decrease by exp(-2 p h^2); starting nearest guarantees each move non-increasing. Cosine node values via approximate exact-integer rotation: true rotation preserves Euclidean norm, each step adds at most 6*eps+2 scaled units while computed |a|+|b|<=3*S, giving an exact non-growing linear accumulated error bound. Elementary intervals use the same elementary series argument as verify-tail.cjs.
Exact Lagrange weights integrated in t∈[0,n], all 49 monomial identities checked. Lagrange interpolation error on any block is bounded by (sup|f^(n+1)|/(n+1)!)*n!*h^(n+1): for x between local nodes j and j+1 the product of distances is <= (j+1)!(n-j)! h^(n+1)<=n!h^(n+1). For |z-x|<=1/21, |z|<3/5, |h_r(z)|<=H=2200000*(2*3^15+2*3^24)+250004 by Gaussian and cosine elementary growth and coefficient bounds. Weighted even moment integrands (2*pi*R*z)^(2k)/(2k)! have sum of absolute factors < exp(3)<27. Cauchy's derivative estimate and interpolation give aggregate quadrature error <= 2*r*H*27*n!*(21*r/N)^(n+1). Sum absolute coefficient residuals through degree 120 at R directly, high tail <1e-100 by prior analytic L1 bound. Transfer adds <24e-9 from new tail proof.
This file is staged before execution, not a success assertion, native certification or external verification. Output receipt separately committed only after actual pass.
Run: node verify-moments.cjs /path/to/continued.json
*/
function momentProof(d,start=0,end=d.gauss.length,partial=null){
const S=10n**50n,N=960,B=20,n=48,abs=x=>x<0n?-x:x,fl=(a,b)=>{if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),R=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],Z=R(0n),O=R(1n),rat=t=>{let [a,b="1"]=String(t).split("/");return [BigInt(a),BigInt(b)]},parse=t=>R(...rat(t)),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(min(x),S),ce(max(x),S)]},posmul=(a,b)=>[fl(a[0]*b[0],S),ce(a[1]*b[1],S)],scale=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],divi=(a,k)=>[fl(a[0],k),ce(a[1],k)],inv=a=>{if(a[0]<=0n)throw Error("inverse");return[fl(S*S,a[1]),ce(S*S,a[0])]},div=(a,b)=>mul(a,inv(b)),mag=a=>max(a.map(abs)),sq=a=>{let hi=mag(a),lo=a[0]<=0n&&a[1]>=0n?0n:min(a.map(abs));return[fl(lo*lo,S),ce(hi*hi,S)]},pow=(a,k)=>{let b=O;for(let j=0;j<k;j++)b=mul(b,a);return b},fac=k=>{let x=1n;for(let i=1;i<=k;i++)x*=BigInt(i);return x},bin=(k,j)=>{let x=1n;for(let i=1;i<=j;i++)x=x*BigInt(k-i+1)/BigInt(i);return x},isqrt=z=>{if(z<0n)throw Error("sqrt");if(z===0n)return 0n;let x=1n<<BigInt(Math.ceil(z.toString(2).length/2));for(;;){let y=(x+z/x)/2n;if(y>=x)return x;x=y}},sqrt=a=>{if(a[0]<0n)throw Error("sqrt interval");let lo=isqrt(a[0]*S),hi=isqrt(a[1]*S);return[lo,hi+(hi*hi===a[1]*S?0n:1n)]},clip=a=>[max([a[0],-S]),min([a[1],S])];
function atanInv(m){let a=Z;for(let k=0;k<90;k++){let t=R(1n,BigInt(2*k+1)*m**BigInt(2*k+1));a=add(a,k%2?neg(t):t)}let t=R(1n,181n*m**181n);return[a[0],a[1]+t[1]]}
const pi=sub(scale(atanInv(5n),16n),scale(atanInv(239n),4n));if(pi[0]<=3n*S||pi[1]*7n>=22n*S)throw Error("pi");
function expPoint(x){if(x<0n)throw Error("negative exp argument");if(x>=128n*S)return[0n,ce(S,2n**128n)];let t=divi([x,x],128n),a=O,p=O;for(let k=1;k<=64;k++){p=divi(mul(p,t),BigInt(k));a=add(a,k%2?neg(p):p)}let err=divi(mul(p,t),65n)[1];a=[max([0n,a[0]-err]),min([S,a[1]])];for(let j=0;j<7;j++)a=sq(a);return a}
function exneg(a){if(a[0]<0n)throw Error("exp domain");return[expPoint(a[1])[0],expPoint(a[0])[1]]}
function sincos(a){let t=divi(a,512n),t2=sq(t);if(mag(t)>S)throw Error("trig domain");let s=t,c=O,ps=t,pc=O;for(let k=1;k<=32;k++){ps=divi(mul(ps,t2),BigInt((2*k)*(2*k+1)));pc=divi(mul(pc,t2),BigInt((2*k-1)*(2*k)));s=add(s,k%2?neg(ps):ps);c=add(c,k%2?neg(pc):pc)}let es=mag(divi(mul(ps,t2),66n*67n)),ec=mag(divi(mul(pc,t2),65n*66n));s=[s[0]-es,s[1]+es];c=[c[0]-ec,c[1]+ec];for(let j=0;j<9;j++){let ns=scale(mul(s,c),2n),nc=sub(sq(c),sq(s));s=clip(ns);c=clip(nc)}return[s,c]}
if(d.gauss.length!==1130||d.psi.length!==21||d.pm.length!==1||d.r!=="2752003/5000000"||String(d.pm[0][0])!==d.r||d.pm[0][1]!=="199/200")throw Error("shape");if(start<0||end<start||end>d.gauss.length||(!partial&&start!==0)||partial&&(partial.end!==start||partial.N!==N||partial.scale!==String(S)))throw Error("checkpoint");
const rn=2752003n,rd=5000000n,r=R(rn,rd),newR=add(r,R(1n,1000000000n)),h=R(rn,rd*BigInt(N)),h2=sq(h),x=Array.from({length:N+1},(_,i)=>R(rn*BigInt(i),rd*BigInt(N)));
function gridGauss(p,cn,cd){
 let near=fl(2n*cn*rd*BigInt(N)+cd*rn,2n*cd*rn);near=max([0n,min([BigInt(N),near])]);const j=Number(near),w=sub(x[j],R(cn,cd)),base=exneg(posmul(p,sq(w)));if(base[1]<S/10n**35n)return Array.from({length:N+1},()=>[0n,base[1]]);
 let a=Array(N+1);a[j]=base;const step=exneg(scale(posmul(p,h2),2n));
 for(const dir of [-1,1]){if(j+dir<0||j+dir>N)continue;let u=mul(p,add(h2,scale(mul(w,h),BigInt(2*dir))));if(u[1]<0n)throw Error("nearest node");u[0]=max([0n,u[0]]);let q=exneg(u),v=base;for(let i=j+dir;i>=0&&i<=N;i+=dir){v=posmul(v,q);a[i]=v;q=posmul(q,step)}}
 return a;
}
function gridCos(f){
 let [si,co]=sincos(mul(f,h)),s0=fl(si[0]+si[1],2n),c0=fl(co[0]+co[1],2n),eps=max([abs(si[0]-s0),abs(si[1]-s0),abs(co[0]-c0),abs(co[1]-c0)]),unit=6n*eps+2n,a=S,b=0n,out=[];
 for(let i=0;i<=N;i++){let e=BigInt(i)*unit;if(abs(a)+abs(b)>3n*S)throw Error("rotation norm");out.push(clip([a-e,a+e]));let u=fl(a*c0-b*s0,S),v=fl(a*s0+b*c0,S);a=u;b=v}
 return out;
}
let grid=partial?partial.grid.map(z=>z.map(BigInt)):Array.from({length:N+1},()=>[0n,0n]),weightSum=partial?BigInt(partial.weightSum):0n;
for(let j=start;j<end;j++){const row=d.gauss[j],[an,ad]=rat(row[0]),[sn,sd]=rat(row[1]),[cn,cd]=rat(row[2]),a=R(an,ad),s=R(sn,sd),c=R(cn,cd);if(an<2n*ad||an>2048n*ad||sn<0n||sn>75n*sd||row.length>3&&row[3]!==0)throw Error("domain");weightSum+=ce(S*abs(cn),cd);
 let p=posmul(pi,a),g1=gridGauss(p,sn,sd),g2=gridGauss(p,-sn,sd),f=scale(mul(pi,s),2n),gg=gridGauss(div(pi,a),0n,1n),cos=gridCos(f),amp=scale(inv(sqrt(a)),2n);
 for(let i=0;i<=N;i++){let v=sub(add(g1[i],g2[i]),mul(amp,mul(gg[i],cos[i])));grid[i]=sub(grid[i],mul(c,v))}
}
if(end<d.gauss.length)return{N,scale:String(S),end,weightSum:String(weightSum),grid:grid.map(z=>z.map(String)),maxWidth:String(max(grid.map(z=>z[1]-z[0])))};
if(weightSum>=2200000n*S)throw Error("weight bound");
let cosPoint=gridCos(scale(mul(pi,r),2n)),dpoint=R(199n,200n),psi=d.psi.map(parse);let pabs=Z;for(let j=0;j<psi.length;j++)pabs=add(pabs,mul([mag(psi[j]),mag(psi[j])],pow(R(3n,5n),2*j)));if(pabs[1]>=250000n*S)throw Error("poly bound");
for(let i=0;i<=N;i++){let z=sq(x[i]),poly=Z;for(let j=psi.length-1;j>=0;j--)poly=add(mul(poly,z),psi[j]);grid[i]=add(grid[i],add(O,sub(poly,mul(dpoint,cosPoint[i]))))}
function gcd(a,b){while(b){let t=a%b;a=b;b=t}return abs(a)}
let L=1n;for(let k=1;k<=n+1;k++)L=L*BigInt(k)/gcd(L,BigInt(k));let D=BigInt(n)*L*fac(n),W=[];
for(let j=0;j<=n;j++){let p=[1n];for(let i=0;i<=n;i++)if(i!==j){let q=Array(p.length+1).fill(0n);for(let k=0;k<p.length;k++){q[k]-=BigInt(i)*p[k];q[k+1]+=p[k]}p=q}let a=0n;for(let k=0;k<p.length;k++)a+=p[k]*BigInt(n)**BigInt(k+1)*(L/BigInt(k+1));W.push((n-j)%2?-a*bin(n,j):a*bin(n,j))}
for(let k=0;k<=n;k++){let sum=W.reduce((a,w,j)=>a+w*BigInt(j)**BigInt(k),0n);if(sum*BigInt(k+1)!==D*BigInt(n)**BigInt(k))throw Error("quadrature identity")}
let Wglobal=Array(N+1).fill(0n);for(let b=0;b<B;b++)for(let j=0;j<=n;j++)Wglobal[b*n+j]+=W[j];if(Wglobal.reduce((a,w)=>a+w,0n)!==D*BigInt(B))throw Error("global weights");
let sums=Array.from({length:61},()=>Z),twoPiR=scale(mul(pi,newR),2n);
for(let i=0;i<=N;i++){let w=R(2n*rn*Wglobal[i],rd*BigInt(B)*D),wh=mul(w,grid[i]),z=sq(mul(twoPiR,x[i])),t=O;for(let k=0;k<=60;k++){if(k)t=divi(posmul(t,z),BigInt(2*k*(2*k-1)));sums[k]=add(sums[k],mul(wh,t))}}
let residual=sums.map((m,k)=>sub(k%2?neg(m):m,k<psi.length?mul(psi[k],pow(newR,2*k)):Z)),absSum=residual.reduce((a,z)=>a+mag(z),0n);
const H=2200000n*(2n*3n**15n+2n*3n**24n)+250004n;
// e<3, pi<22/7, r+1/21<3/5, R<3/5, exponent for all weighted moments <3.
if(22n*2048n>=15n*7n*21n**2n||22n>=7n*2n*21n**2n||44n*75n>=23n*7n*21n||rn*21n+rd>=3n*rd*21n/5n||newR[1]>=R(3n,5n)[0]||44n*9n>=3n*7n*25n)throw Error("analytic strip");
const qErr=ce(S*2n*rn*H*27n*(rn*21n)**BigInt(n+1)*fac(n),rd*(rd*BigInt(N))**BigInt(n+1));
if(qErr>=R(1n,10n**10n)[0])throw Error("quadrature remainder");
if(24000000n*3n**122n*10n**100n>=fac(122))throw Error("series tail");
const highTail=1n; // 1e-50 > established 1e-100
const total=absSum+qErr+highTail,shift=total+R(24n,1000000000n)[1];
if(total>=R(26n,1000000000n)[0]||shift>=R(5n,100000000n)[0])throw Error("residual bound");
return{N,n,B,scale:String(S),weightSum:String(weightSum),H:String(H),quadratureIdentities:n+1,weightAbsSumApprox:Number(Wglobal.reduce((a,w)=>a+abs(w),0n))/Number(D*BigInt(B)),maxGridWidthScaled:String(max(grid.map(z=>z[1]-z[0]))),momentResidualIntervals:residual.map(z=>z.map(String)),absCoefficientSumScaled:String(absSum),quadratureErrorScaled:String(qErr),highTailScaled:String(highTail),residualBeforeShiftScaled:String(total),residualAfterShiftScaled:String(shift),absCoefficientSumApprox:Number(absSum)/Number(S),quadratureErrorApprox:Number(qErr)/Number(S),residualAfterShiftApprox:Number(shift)/Number(S)};
}
const fs=require('fs'),crypto=require('crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='dddf49a4e1e131b4ac1a3d1bd2c6fec9c4978f280bc5167bf327efa2716333f0')throw Error('source digest');console.log(JSON.stringify(momentProof(JSON.parse(raw)),null,2));
