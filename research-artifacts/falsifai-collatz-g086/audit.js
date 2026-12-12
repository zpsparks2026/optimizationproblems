// G086 exact local audit. Node.js, no dependencies. Not a native falsIF.ai receipt.
"use strict";
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
const abs=x=>x<0n?-x:x;
const lcm=(a,b)=>a/gcd(a,b)*b;
const pow=(a,n)=>a**BigInt(n);
const mod=(a,n)=>((a%n)+n)%n;
const den=(a,D)=>D/gcd(a,D);
const assert=(a,msg)=>{if(!a)throw Error(msg)};
function audit(){
 const out={clocks:0,physicalMasks:0,rankStates:0,stridePairs:0,gapStates:0,smallReturnWitnesses:0,independentStridePairs:0,denominatorLosses:0,integralGapNonintegralLift:0,firstLoss:null,firstIntegralGapLoss:null,geometrySignals:0,geometryGaps:0,scalarChecks:0};
 // Independently construct rational states in temporal order using affine return.
 for(let m=2;m<=12;m++)for(let k=Math.floor(1.5*m)+1;k<2*m;k++){
  if(gcd(BigInt(m),BigInt(k))!==1n)continue;
  const D=pow(2n,k)-pow(3n,m);if(D<=0n)continue;
  const s=2*m-k,rho=i=>(i+s)%m,d=i=>Math.floor((k+rho(i)-i)/m);
  out.clocks++;
  const R=Math.floor(m**(3/8)), qualifying=[];
  for(let t=-R;t<=R;t++)if(t!==0){let ell=mod(t*s,m);if(ell>0&&pow(BigInt(ell),8)<pow(BigInt(m),5))qualifying.push([ell,t])}
  assert(qualifying.length>0,"pigeonhole");
  for(let mask=0;mask<(1<<(m-1));mask++){
   const e=Array.from({length:m},(_,i)=>i===0?0:((mask>>(i-1))&1));
   if(e.some((x,i)=>x&&500*i>=347*m))continue;
   if(e.some((x,i)=>d(i)+e[rho(i)]-x<1))continue;
   let i=0,F=0n,K=0;
   for(let j=0;j<m;j++){F=3n*F+pow(2n,K)*BigInt(1+e[i]);K+=d(i);i=rho(i)}
   assert(K===k&&i===0,"clock");
   const Y=Array(m);Y[0]=F;i=0;
   for(let j=0;j<m;j++){const a=3n*Y[i]+D*BigInt(1+e[i]),b=pow(2n,d(i));assert(a%b===0n,"numerator propagation");let n=rho(i);if(n===0)assert(a/b===Y[0],"return");else Y[n]=a/b;i=n}
   const delta=den(Y[0],D);
   for(let j=0;j<m;j++){assert(den(Y[j],D)===delta,"uniform denominator");assert(Y[j]>0n,"positive lift");assert(Y[j]%pow(2n,e[j])===0n&&Y[j]/pow(2n,e[j])%2n===1n,"exact physical parity");out.rankStates++}
   out.physicalMasks++;
   const results=new Map();
   for(let t=1-m;t<m;t++)if(t!==0){
    let ell=mod(t*s,m),r=Math.abs(t),b=(r*k+Math.sign(t)*ell)/m;
    assert(Number.isInteger(b)&&b>=1&&b<=2*r,"short-return exponent");
    const C=abs(pow(2n,b)-pow(3n,r)),h=Number(gcd(BigInt(m),BigInt(ell))),w=ell/h;
    assert(C>0n&&C<pow(4n,r),"coefficient bound");
    const G=[],E=[];let dg=delta/gcd(delta,C),sum=0,hamming=0;
    for(let j=0;j<m;j++){let i=mod(j-ell,m),sig=Number(j<ell);G.push(pow(2n,sig)*Y[i]-Y[j]);E.push(pow(2n,sig)*BigInt(1+e[i])-BigInt(1+e[j]));sum+=Number(E[j]);hamming+=Number(e[i]!==e[j])}
    for(let j=0;j<m;j++){
     const i=mod(j-ell,m),sig=Number(j<ell),nsig=Number(rho(i)+ell>=m);
     assert(d(i)+sig===d(j)+nsig,"clock intertwining");
     assert(pow(2n,d(j))*G[rho(j)]===3n*G[j]+D*E[j],"signed recurrence");
     assert(den(G[j],D)===dg,"exact temporal denominator identity");
     if(500*ell<=153*m)assert(abs(E[j])<=1n&&mod(G[j],2n)===mod(E[j],2n),"small seam forcing/parity");
     out.gapStates++;
    }
    if(500*ell<=153*m)assert(sum===ell&&Math.abs(E.filter(x=>x!==0n).length-hamming)<=ell,"seam count");
    for(let j=0;j<h;j++){let i=j,S=0,F=0n;for(let u=0;u<m/h;u++){F+=pow(2n,S)*G[i];S+=Number(i<ell);i=mod(i-ell,m)}assert(i===j&&S===w&&F===(pow(2n,w)-1n)*Y[j],"full shift inverse")}
    const loss=delta/dg;assert(gcd(gcd(D,C),pow(2n,w)-1n)%loss===0n,"lattice denominator loss");
    if(loss>1n){out.denominatorLosses++;if(!out.firstLoss)out.firstLoss={m,k,mask,t,ell,delta:String(delta),gapDen:String(dg)}}
    if(dg===1n&&delta>1n){out.integralGapNonintegralLift++;if(!out.firstIntegralGapLoss)out.firstIntegralGapLoss={m,k,mask,t,ell,delta:String(delta)}}
    results.set(t,dg);out.stridePairs++;
   }
   out.smallReturnWitnesses+=qualifying.length;
   for(let a=0;a<qualifying.length;a++)for(let b=a+1;b<qualifying.length;b++){
    let [l,t]=qualifying[a],[L,T]=qualifying[b],det=l*T-L*t;
    if(det===0)continue;
    assert(Math.abs(det)===m,"unimodular short pairs");
    assert(lcm(results.get(t),results.get(T))===delta,"two-stride denominator recovery");out.independentStridePairs++;
   }
  }
 }
 // Synthetic geometric signals: exact algebraic root floors, not physical orbit examples.
 for(let m of [17,31,53,89])for(let ell of [1,2,Math.floor(m/4)]){
  const X=10n**12n, Xm=pow(X,m);
  const Y=Array.from({length:m},(_,i)=>{let lo=0n,hi=X+1n;while(hi-lo>1n){let mid=(lo+hi)/2n;if(pow(mid,m)*pow(2n,i)<=Xm)lo=mid;else hi=mid}return lo});
  const G=Y.map((y,j)=>pow(2n,Number(j<ell))*Y[mod(j-ell,m)]-y);
  assert(G.every(x=>x>0n)&&G.every((x,j)=>j===0||G[j-1]>x)&&G[0]<2n*G[m-1],"exact sorted signal ratio");
  out.geometrySignals++;out.geometryGaps+=m;
 }
 // Negative control, exact inverse and nonphysical valuation.
 const g=[9n,8n,7n,6n,5n],e=[0,0,1,1,0],y=[61n,53n,46n,40n,35n];
 assert(g.every((x,j)=>x===pow(2n,Number(j===0))*y[mod(j-1,5)]-y[j]),"countercontrol inverse");
 // Derive f from actual y, rather than assuming it.
 assert(y.every((x,i)=>pow(2n,Math.floor((8+(i+2)%5-i)/5))*y[(i+2)%5]-3n*x===BigInt(1+e[i])),"countercontrol forcing");
 assert(1+e[0]-e[3]===0,"nonphysical valuation");
 const J=32768n;
 const checks=[
  pow(2n,819)>233n, // m^(1/40) >48*(97/20)
  pow(3n,12)>pow(2n,19),
  pow(80n,3)<pow(2n,19),pow(10n,3)<pow(2n,10),
  12n*(567n*J+572n)+760n<9n*J*760n,
  20n*160n<pow(2n,15),
  9n*53n+3n===480n,
  (9n*160n-912n)*J*6n>7n*912n*160n,
  pow(2n,12288)>6480n,
  pow(2n,32768)/16n>1n+2n*pow(2n,12288)
 ];
 checks.forEach(x=>{assert(x,"scalar inequality");out.scalarChecks++});
 return out;
}
console.log(JSON.stringify(audit(),null,2));
