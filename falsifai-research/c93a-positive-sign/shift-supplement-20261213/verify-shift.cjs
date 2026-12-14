// Zach Sparks / falsIF.ai, GPT-6.2, 2026-12-13. Author-side exact transfer only.
function verify(d,h,m,p){
const S=10n**80n, abs=x=>x<0n?-x:x, fl=(a,b)=>{if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),Q=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],Z=Q(0n),O=Q(1n),rat=t=>{let[a,b="1"]=String(t).split("/");return[BigInt(a),BigInt(b)]},parse=t=>Q(...rat(t)),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(min(x),S),ce(max(x),S)]},inv=a=>{if(a[0]<=0n)throw Error("inverse");return[fl(S*S,a[1]),ce(S*S,a[0])]},div=(a,b)=>mul(a,inv(b)),mag=a=>max(a.map(abs)),pow=(a,n)=>{let b=O;for(let j=0;j<n;j++)b=mul(b,a);return b},fac=n=>{let a=1n;for(let j=2;j<=n;j++)a*=BigInt(j);return a},lt=(a,b)=>a[1]<b[0],gt=(a,b)=>lt(b,a),up=a=>[a[1],a[1]],out=a=>a.map(String);
function atan(k){let a=Z;for(let j=0;j<100;j++){let z=Q(1n,BigInt(2*j+1)*k**BigInt(2*j+1));a=add(a,j%2?neg(z):z)}return[a[0],a[1]+Q(1n,201n*k**201n)[1]]}
const pi=sub(mul(Q(16n),atan(5n)),mul(Q(4n),atan(239n))),twopi=mul(Q(2n),pi),r=parse(d.r),point=parse(d.pm[0][1]),t=Q(3n,5n);
if(d.r!=="2752003/5000000"||d.gauss.length!==1130||d.psi.length!==21||d.pm.length!==1||d.pm[0][0]!==d.r||d.pm[0][1]!=="199/200"||!lt(pi,Q(22n,7n))||!gt(pi,Q(3n)))throw Error("shape");
let w=0n;for(let [a,s,c,k] of d.gauss){let [an,ad]=rat(a),[sn,sd]=rat(s),[cn,cd]=rat(c);if(an<2n*ad||an>2048n*ad||sn<0n||sn>75n*sd||k!==0)throw Error("gaussian");w+=ce(abs(cn)*S,cd)}
let pol=Z,pol2=Z;for(let j=0;j<d.psi.length;j++){let c=mag(parse(d.psi[j]));pol=add(pol,mul([c,c],pow(t,2*j)));if(j)pol2=add(pol2,mul(mul([c,c],Q(BigInt(2*j*(2*j-1)))),pow(t,2*j-2)))}
if(w>=2200000n*S||!lt(pol,Q(250000n))||!lt(pol2,Q(34000000n)))throw Error("coefficient");
const HS=BigInt(h.scale),PS=BigInt(p.scale),MS=BigInt(m.scale);
if(HS!==10n**200n||PS!==HS||MS!==10n**50n||h.omega!=="785"||h.order!==48||h.endpointNormalized.length!==48||h.Y!=="125"||h.margin!=="1/2000"||h.acceptedCells!==24||BigInt(h.minSquaredSlackScaled)<=0n||m.quadratureIdentities!==49||m.momentResidualIntervals.length!==61)throw Error("prior scope");
const H=h.endpointNormalized.map(a=>{let z=a.map(BigInt);if(z[0]>z[1])throw Error("endpoint interval");return Q(max(z.map(abs)),HS)});
const G=Q(BigInt(h.gaussianLossUpperScaled),HS),E=Q(BigInt(h.remainderUpperScaled),HS),h0=H[0],h1=mul(Q(785n),H[1]);
const globalH2=add(add(mul(Q(1000000n),[w,w]),pol2),Q(25n));
if(!lt(h0,Q(3016n,1000n))||!lt(h1,Q(26690n))||!lt(globalH2,Q(3000000000000n))||!lt(G,Q(1n,10000000n))||!lt(E,Q(1n,1000000n)))throw Error("analytic inputs");
let row=p.rows.find(x=>x.Y==="106");if(!row?.pass||row.envelopeCells!==61||row.phaseCells!==47||BigInt(row.minSquaredEnvelopeSlack)<=PS/50000n+2n||BigInt(row.minPhaseSlack)<=PS/100000n)throw Error("phase slack");
const old=Q(BigInt(m.residualBeforeShiftScaled),MS);if(!lt(old,Q(3126n,10n**12n)))throw Error("moment total");
if(24000000n*3n**122n*10n**100n>=fac(122))throw Error("high series");
const omega=mul(twopi,Q(1000n)),u=div(Q(785n),omega);let hs=Z;for(let j=0;j<48;j++)hs=add(hs,mul(H[j],pow(u,j)));
const absoluteTail=sub(sub(sub(O,point),G),add(mul(div(Q(2n),omega),hs),mul(E,pow(u,48))));
function test(n,den=10n**12n){const delta=Q(n,den),R=add(r,delta),R2=pow(R,2),z=mul(mul(Q(4n),pi),R2);
if(!lt(R,t)||!lt(z,Q(4n))||!lt(mul(twopi,mul(point,t)),Q(5n)))throw Error("domain");
const shell=add(add(add(h0,mul(h1,delta)),mul(div(globalH2,Q(2n)),pow(delta,2))),mul(Q(5n),delta));
const L=mul(delta,add(mul(mul(twopi,point),pow(r,2)),mul(Q(2n),shell)));
const rho=add(add(div(old,sub(O,div(mul(Q(120n),delta),r))),Q(1n,10n**79n)),L);
let si=Z;for(let j=0;j<=20;j++){const a=div(pow(z,2*j),Q(BigInt(2*j+1)*fac(2*j+1)));si=add(si,j%2?neg(a):a)}
const kappaSq=mul(mul(Q(2n),R2),add(O,si)),K=Q(944n,1000n);
const margins=[sub(sub(Q(1n,100000n),mul(mul(mul(twopi,point),Q(106n)),delta)),L),sub(sub(Q(2n,100000n),mul(mul(mul(twopi,point),Q(125n)),delta)),L),sub(sub(Q(1n,2000n),mul(mul(mul(twopi,point),Q(1000n)),delta)),L),sub(absoluteTail,L)];
const rhs=div(mul(mul(Q(2n),R),rho),sub(O,K)),slack=margins.map(x=>sub(x,rhs));
return{delta:n+"/"+den,R:out(R),shell:out(shell),L1:out(L),rho:out(rho),kappaSqUpper:String(kappaSq[1]),kappaTargetSq:String(pow(K,2)[0]),margins:margins.map(out),rhs:out(rhs),slack:slack.map(out),pass:lt(kappaSq,pow(K,2))&&slack.every(x=>gt(x,Z))}}
const good=test(12000n),bad=test(13000n);
if(!good.pass||bad.pass)throw Error("transfer control "+JSON.stringify({good,bad}));
const reportN=5504006119n,reportD=10n**10n,endpoint=reportN**2n,previous=30294082147108108081n, feng=30294082048036000000n;if(endpoint<=previous||endpoint<=feng||!lt(Q(reportN,reportD),add(r,Q(12000n,10n**12n))))throw Error("strict endpoint");
return{scale:String(S),weightsUpper:String(w),polynomialSecondDerivativeUpper:String(pol2[1]),h0:out(h0),h1:out(h1),globalH2:out(globalH2),absoluteTail:out(absoluteTail),phase106:{priorTarget:"1/100000",newTarget:"2/100000",minSquaredSlack:row.minSquaredEnvelopeSlack,minPhaseSlack:row.minPhaseSlack,scale:String(PS)},oldResidual:out(old),good,bad,endpoint:{numerator:String(endpoint),denominator:String(reportD**2n),decimal:"0."+String(endpoint),improvementOverPreviousNumerator:String(endpoint-previous),improvementOverFengNumerator:String(endpoint-feng)},scope:"Author-side directed BigInt transfer, pinned prior high-tail/moment/phase calculations, compact W>=1e-5 on [r,106] inherited from Feng's pinned reproducible Arb proof; no new native, Governor, external or kernel receipt."}
}
const fs=require('fs'),crypto=require('crypto');const pins=["20619f5bca2f11c91b847f197a8cb15171502e87","2e8f70a0dd427c09859bd5b3b106ecab5567319e","7fb3c4ede6ef62f379698484270d9e2631ca1ff9","97fe38bcd54c78ef72dfb1994cb7f426da3f6750"];const data=pins.map((pin,i)=>{const b=fs.readFileSync(process.argv[i+2]);const got=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(got!==pin)throw Error('pin '+i);return JSON.parse(b)});console.log(JSON.stringify(verify(...data),null,2));
