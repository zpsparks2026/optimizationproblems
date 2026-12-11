"use strict";
// Original checker, no upstream input bundled. Invoke with pinned c3.json.
function shortProofCheck(coeff,rounds){
 const A=(x,m)=>{if(!x)throw Error(m)},gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a},rat=(a,b=1n)=>{let g=gcd(a,b);return [a/g,b/g]};
 const F=v=>{let s=String(v);if(s.includes("/")){let [a,b]=s.split("/").map(BigInt);return rat(a,b)}if(s.includes(".")){let [a,b]=s.split(".");return rat(BigInt(a+b),10n**BigInt(b.length))}return [BigInt(s),1n]};
 const add=(a,b)=>rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>{A(b[0]>0n,"zero denominator");return rat(a[0]*b[1],a[1]*b[0])},pow=(a,n)=>[a[0]**BigInt(n),a[1]**BigInt(n)],sum=(...x)=>x.reduce(add,F(0)),prod=(...x)=>x.reduce(mul,F(1));
 // Direct exact comparison: h^2 < A*h+B. No cancellation or interval approximations for prices.
 function exactPrice(h,a,b){let [u,v]=h,[x,y]=a,[z,w]=b;let left=u*u*y*w,right=x*u*v*w+z*v*v*y;return {pass:left<right,sign:right>left?1:right===left?0:-1}}
 // Table 2, Lu arXiv:2611.30110v1. These are the published conservative floors, not mirrored data.
 const floor={144:[313436531305n,328092514121n],182:[313436531305n,328035264355n],252:[313436531305n,327984670844n],641:[313436531305n,327904358794n]};
 const rate=b=>floor[b].map(n=>rat(n,1000000000000n));
 // Independent decimal outward arithmetic, direct polynomial summation and iterative powers.
 const Q=10n**120n,iv=a=>[a[0]*Q/a[1],(a[0]*Q+a[1]-1n)/a[1]],im=(a,b)=>[a[0]*b[0]/Q,(a[1]*b[1]+Q-1n)/Q],ia=(a,b)=>[a[0]+b[0],a[1]+b[1]],ip=(a,k)=>{let r=[[Q,Q]];for(let i=1;i<=k;i++)r.push(im(r[i-1],a));return r};
 const K=coeff.map(row=>row.map(c=>c.map(BigInt))),f=F("5573/2500"),t=F("1000001/1000000"),f7=pow(f,7),normal=iv(div(F(1),pow(f,32)));
 A(K.length===2&&K.every(row=>row.length===2&&row.every(c=>c.length===165&&c.every(v=>v>=0n))),"coefficient shape");
 function matrix(X,Y){let xp=ip(iv(div(X,f7)),164),yp=ip(iv(div(add(F(64),Y),f7)),164);return K.map(row=>row.map(c=>{let v=[0n,0n];for(let k=0;k<=164;k++){let w=im(xp[k],yp[164-k]);v=ia(v,[w[0]*c[k],w[1]*c[k]])}return im(v,normal)}))}
 function cmp(M,T,main){const [a,b,c,d]=M.flat();A(b[0]>0n&&c[0]>0n,"nonpositive off diagonal");
  if(main){const h=T[1];if(a[0]>=h||d[0]>=h)return {pass:true,kind:"diagonal"};let gap=b[0]*c[0]-(h-a[0])*(h-d[0]);return {pass:gap>0n,determinantMargin:gap.toString()}}
  const h=T[0];if(h<=a[1]||h<=d[1])return {pass:false,kind:"diagonal"};let gap=(h-a[1])*(h-d[1])-b[1]*c[1];return {pass:gap>0n,determinantMargin:gap.toString()};
 }
 function checkRound(r){let z=F(r.z),[s,v,p,q]=r.witnesses.map(F),beta=div(z,F(3)),D=add(F(12),mul(F(44),s)),N=add(F(48),prod(F(2),D,v)),x=div(add(F(4),mul(F(4),z)),N),y=F("1/16");
  const price=(b,u,h)=>{let [eta,B]=rate(b);return exactPrice(h,prod(beta,eta,u),prod(beta,beta,eta,B))};
  const bot=(b,A,B)=>{let [eta,bb]=rate(b),U=prod(beta,eta,sum(mul(F(A),x),mul(F(B),y))),V=mul(beta,bb);return [U,div(V,U)]},[U1,R1]=bot(144,138,6),[U2,R2]=bot(182,6,176);
  let prices=[price(252,F("251/22"),pow(s,251)),price(641,div(F(640),D),pow(v,640)),price(144,sum(mul(F(135),x),mul(F(7),y),R1),div(mul(pow(p,273),pow(q,13)),U1)),price(182,sum(mul(F(3),x),mul(F(177),y),R2),div(mul(pow(p,9),pow(q,353)),U2))];
  let X=mul(N,p),Y=mul(F(128),q),M=[matrix(X,Y),matrix(div(X,pow(t,353)),mul(Y,pow(t,9))),matrix(mul(X,pow(t,13)),div(Y,pow(t,273)))],J=ip(iv(div(F(r.target),f)),1180)[1180];
  return {seed:r.z,target:r.target,prices,spectral:M.map((m,i)=>cmp(m,J,i===0)),threshold:J.map(String),matrixIntervals:M.map(row=>row.map(x=>x.map(y=>y.map(String))))}
 }
 A(rounds.length===6&&rounds[0].z==="2"&&rounds.at(-1).target==="2.2296496060029718","endpoint");
 for(let i=1;i<rounds.length;i++)A(rounds[i].z===rounds[i-1].target,"chain linkage");
 const res=rounds.map(checkRound);A(res.every(r=>r.prices.every(p=>p.pass)&&r.spectral.every(p=>p.pass)),"published floor replay failed");
 const final=rounds.at(-1),higher=checkRound({...final,target:"2.229649606002972"});
 A(!higher.spectral[0].pass,"overstated control");
 // Increase p by 10^-12 using an exact rational instead of the historical control file.
 const pplus=add(F(final.witnesses[2]),F("1/1000000000000")),bad=checkRound({...final,witnesses:final.witnesses.map((x,i)=>i===2?pplus.join("/"):x)});
 A(!bad.prices[2].pass&&!bad.prices[3].pass,"inflated price control");
 return {scope:"six ordinary rounds using only Lu Table 2 floors and independently reconstructed Linge transfer polynomial",rateFloors:Object.fromEntries(Object.entries(floor).map(([k,v])=>[k,v.map(String)])),priceChecks:24,strictSpectralChecks:18,decimalScale:"10^120",negativeControls:{overstatedTargetRejected:true,raisedMixedPriceBothRejected:true},rounds:res};
}
const ROUNDS=[
  {
    "z": "2",
    "target": "2.22930790740",
    "witnesses": [
      "1.003499058621509",
      "1.001369226634976",
      "1.005690306651257",
      "1.004813971448945"
    ]
  },
  {
    "z": "2.22930790740",
    "target": "2.22964912151",
    "witnesses": [
      "1.003933111842140",
      "1.001538549488966",
      "1.006973657951471",
      "1.005412022531363"
    ]
  },
  {
    "z": "2.22964912151",
    "target": "2.22964960531",
    "witnesses": [
      "1.003933723987950",
      "1.001538788253686",
      "1.006975483010767",
      "1.005412866625323"
    ]
  },
  {
    "z": "2.22964960531",
    "target": "2.229649606000",
    "witnesses": [
      "1.003933724855831",
      "1.001538788592199",
      "1.006975485598311",
      "1.005412867822055"
    ]
  },
  {
    "z": "2.229649606000",
    "target": "2.2296496060025",
    "witnesses": [
      "1.003933724857069",
      "1.001538788592682",
      "1.006975485602001",
      "1.005412867823762"
    ]
  },
  {
    "z": "2.2296496060025",
    "target": "2.2296496060029718",
    "witnesses": [
      "10039337248571739617797096052996275142826038220290294307/10000000000000000000000000000000000000000000000000000000",
      "10015387885927838120119454969691211407216187988054402877/10000000000000000000000000000000000000000000000000000000",
      "10069754856021147592746406974514514397885240725359201851/10000000000000000000000000000000000000000000000000000000",
      "2010825735647737076456033123047426435226292354396667587/2000000000000000000000000000000000000000000000000000000"
    ]
  }
];
if(require.main===module){const fs=require("fs"),crypto=require("crypto");const bytes=fs.readFileSync(process.argv[2]);const hash=crypto.createHash("sha1").update("blob "+bytes.length+"\0").update(bytes).digest("hex");if(hash!=="1d9d4ff8c875a97d1369a4a84d3115ce37a845ab")throw Error("source blob mismatch");const expected=require("./INDEPENDENT_COUNT_RESULTS.json").result.coefficients;const h=require("./independent-count.cjs")(JSON.parse(bytes.toString("utf8")),expected);console.log(JSON.stringify({sourceBlob:hash,counts:h,certificate:shortProofCheck(h.coefficients,ROUNDS)},null,2));}
module.exports={shortProofCheck,ROUNDS};
