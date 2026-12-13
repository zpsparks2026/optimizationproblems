// S113 exact standard Node.js BigInt checker; no dependencies.
function verifyJensen(massNumerator="100001957",massDenominator="100000000",mode="planning"){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>F(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>{let d=a[0]*b[1]-a[1]*b[0];return d<0n?-1:d>0n?1:0},sum=a=>a.reduce(add,F(0)),floor=a=>a[0]>=0n?a[0]/a[1]:-((-a[0]+a[1]-1n)/a[1]),approx=a=>Number(floor(mul(a,F(10n**18n))))/1e18;
const N=54060,D=2n**80n,x0=F(100000,262937),x1=F(10n**12n,2629370040052n),one=F(1),delta=sub(one,div(x1,x0)),t=sub(one,mul(F(N),delta)),B=x=>div(mul(x,add(one,x)),sub(one,x));
const ks=[30,33,36,39,42,45,48,51,54,57,60,63,66,69,72,250];
const roots=[2583704,2588448,2592419,2595794,2598698,2601224,2603442,2605405,2607155,2608726,2610143,2611428,2612599,2613671,2614656,2625622];
const numerators=[282006464,275906245,270874424,266739407,263362610,260640250,258490687,256845142,255651067,254870145,254458006,254387115,254634700,255182806,8176074792,37665733478];
const xs=roots.map(r=>F(1000000,r-1)),ratios=xs.map(x=>div(x,x0)),rhs=xs.map(x=>sub(one,B(x))),weights=numerators.map(n=>F(n,1000000));
const power=ratios.map(r=>Array.from({length:251},(_,n)=>pow(r,n)));
const row=(n,ws)=>sum(ws.map((w,i)=>n<=ks[i]?mul(w,power[i][n]):F(0)));
if(cmp(t,F(0))<=0||rhs.some(q=>cmp(q,F(0))<=0)||weights.some(q=>cmp(q,F(0))<0))throw Error("invalid sign");
for(let n=2;n<=250;n++)if(cmp(row(n,weights),F(N-n))>0)throw Error("dual violation at "+n);
const C=sum(weights.map((w,i)=>mul(w,rhs[i])));
const gate=div(sub(add(sub(one,B(x1)),mul(t,B(x0))),mul(delta,C)),t);
const tmin=floor(mul(gate,F(D)))+1n;
const margin=m=>mul(t,sub(m,gate));
if(cmp(margin(F(tmin,D)),F(0))<=0||cmp(margin(F(tmin-1n,D)),F(0))>=0)throw Error("boundary control");
const bad=[...weights];bad[15]=add(bad[15],F(1));if(cmp(row(250,bad),F(N-250))<=0)throw Error("mutation not rejected");
const m=F(massNumerator,massDenominator);if(cmp(m,F(0))<0)throw Error("negative mass");
if(mode!=="planning"&&mode!=="actual")throw Error("mode");
return {status:"conditional arithmetic; physical aggregate and Jensen finite-prefix premises required",mode,cap_N:N,source_cutoffs:ks,source_rounded_roots_millionths:roots,weights_millionths:numerators,exact_rows_checked:249,adjacent_boundary_checks:2,overstated_dual_mutation_rejected:true,correction_floor_D80:floor(mul(C,F(D))).toString(),threshold_minimum_D80:tmin.toString(),threshold_approx:approx(gate),mass:[m[0].toString(),m[1].toString()],margin_floor_D80:floor(mul(margin(m),F(D))).toString(),margin_approx:approx(margin(m)),accepted_arithmetic:cmp(margin(m),F(0))>0};
}

// Original conditional transfer arithmetic, Zach Sparks / falsIF.ai, GPT-6.2.
// Third-party input must be obtained directly from its author's pinned archive.
function archiveAggregate(data) {
 const D=1n<<52n, ceil=(a,b)=>(a+b-1n)/b;
 if(data.span_max!==20||data.exact_parameters.P!==100000||data.exact_parameters.Q!==262937)throw Error("scope mismatch");
 const entries=data.B_s_exact_int_scale_2p52;
 if(Object.keys(entries).length!==20)throw Error("wrong span count");
 const L=[0n], U=[0n], bl=[D], bu=[D];
 for(let s=1;s<=20;s++){
  const [l,u]=entries[s];
  if(!Number.isSafeInteger(l)||!Number.isSafeInteger(u)||l<0||l>u)throw Error("invalid endpoints");
  bl.push(BigInt(l));bu.push(BigInt(u));
  let a=0n,b=0n;
  for(let j=1;j<s;j++){a+=ceil(U[j]*bu[s-j],D);b+=L[j]*bl[s-j]/D;}
  L.push(bl[s]-a);U.push(bu[s]-b);
  if(L[s]<=0n||U[s]<L[s])throw Error("bad renewal interval");
 }
 const m=L.reduce((a,b)=>a+b,0n);
 if(!Number.isSafeInteger(data.kesten_renewal.exact_sumI_lo_int)||m!==BigInt(data.kesten_renewal.exact_sumI_lo_int))throw Error("reported sum mismatch");
 return verifyJensen(m.toString(),D.toString(),"actual");
}
if(require.main===module){
 const fs=require("node:fs"),crypto=require("node:crypto");
 if(process.argv.length!==3)throw Error("usage: node archive-check.cjs cert_c38a_span20.json");
 const raw=fs.readFileSync(process.argv[2]);
 if(crypto.createHash("sha256").update(raw).digest("hex")!=="e56338fb06170dcddc0477457226e1a5c5fb9a8211c4cc6c1f06ab01fe68becf")throw Error("replacement archive SHA256 mismatch");
 console.log(JSON.stringify(archiveAggregate(JSON.parse(raw.toString("utf8"))),null,2));
}
module.exports={archiveAggregate};
