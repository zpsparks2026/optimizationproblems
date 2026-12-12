"use strict";
function audit(){
 const must=(b,s)=>{if(!b)throw Error(s)};
 const mod=(a,n)=>((a%n)+n)%n;
 function eg(a,b){let x=1n,y=0n,u=0n,v=1n;while(b){let q=a/b;[a,b]=[b,a%b];[x,u]=[u,x-q*u];[y,v]=[v,y-q*v]}return [a,x,y]}
 function gcd(a,b){return eg(a,b)[0]}
 function pow(a,b,n){if(b<0n){let [g,x]=eg(a,n);must(g===1n,"nonunit");a=mod(x,n);b=-b}let r=1n;for(a=mod(a,n);b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r}
 function setup(m,k){const M=BigInt(m),K=BigInt(k),D=(1n<<K)-3n**M;must(D>1n&&3*m<2*k&&k<2*m&&gcd(M,K)===1n,"clock");const [g,a,b]=eg(M,K),w=pow(2n,a,D)*pow(3n,b,D)%D;must(g===1n&&pow(w,M,D)===2n%D&&pow(w,K,D)===3n%D,"root");return{m,k,D,w,s:2*m-k}}
 function poly(e,w,n){let a=0n;for(let i=e.length-1;i>=0;i--)a=(a*w+BigInt(1+e[i]))%n;return a}
 const res={smallMasks:0,physicalTransitions:0,gapTransitions:0,denominatorChecks:0,modularRootChecks:0,smallDenominatorCountChecks:0,denseWordChecks:0,modularTargets:0,largeCases:[],scalarControls:0,negativeControls:0};
 function orbit(c,e,checkAllGcd=true){
  const {m,k,D,w,s}=c, rho=i=>(i+s)%m,d=i=>i+s<m?2:1;let N=0n,p=1n,i=0;
  for(let j=0;j<m;j++){N=3n*N+p*BigInt(1+e[i]);p<<=BigInt(d(i));i=rho(i)}
  must(i===0&&p===1n<<BigInt(k),"return clock");
  const U=Array(m),V=Array(m);U[0]=N;i=0;let sum=0;
  for(let j=0;j<m;j++){
   let h=rho(i),v=d(i)+e[h]-e[i],R=3n*U[i]+D*BigInt(1+e[i]),div=1n<<BigInt(d(i));
   must(v>=1&&R%div===0n,"physical");
   let un=R/div;if(h===0)must(un===N,"return");else U[h]=un;
   V[i]=U[i]>>BigInt(e[i]);must((V[i]<<BigInt(e[i]))===U[i]&&V[i]%2n===1n,"exact parity");
   sum+=v;i=h;
  }
  must(sum===k,"valuation total");let gd=gcd(N,D),delta=D/gd,r=0,lo=V[0],hi=V[0];const G=[];
  for(i=0;i<m;i++){
   const h=rho(i),v=d(i)+e[h]-e[i];
   must((V[h]<<BigInt(v))===3n*V[i]+D,"odd transition");res.physicalTransitions++;
   if(checkAllGcd||i%97===0){must(gcd(V[i],D)===gd,"denominator invariant");res.denominatorChecks++}
   if(V[i]<lo)lo=V[i];if(V[i]>hi)hi=V[i];let j=(i+1)%m;G[i]=(i===m-1?2n:1n)*U[i]-U[j];
  }
  for(i=0;i<m;i++){
   const j=(i+1)%m,h=rho(i),eps=i===m-1?1:e[i]-e[j];
   must((G[h]<<BigInt(d(j)))===3n*G[i]+D*BigInt(eps),"gap identity");
   must((mod(G[i],2n)===1n)===(eps!==0),"gap parity");if(eps)r++;res.gapTransitions++;
  }
  const P=poly(e,w,D);
  must(mod(N- pow(3n,BigInt(m-1),D)*P,D)===0n&&D/gcd(P,D)===delta,"rank numerator");res.modularRootChecks++;
  let gl=G.reduce((a,b)=>a<b?a:b),gh=G.reduce((a,b)=>a>b?a:b);
  return {N,delta,r,lo,hi,gl,gh,amplitude:20n*(3n*hi+D)<194n*lo};
 }
 function completion(c,e,q,target){
  if(q===1)return;const Q=BigInt(q),w=c.w%Q,base=poly(e,w,Q),want=Number(mod(BigInt(target)-base,Q));
  let states=new Map([[0,0n]]);
  for(let i=1;i<q;i++){let a=Number(pow(w,BigInt(i),Q));let next=new Map(states);
   for(const [s,b] of states){let t=(s+a)%q,v=b|(1n<<BigInt(q-1-i));if(!next.has(t)||v<next.get(t))next.set(t,v)}
   states=next;
  }
  must(states.size===q,"coverage");res.modularTargets+=q;
  let z=states.get(want);for(let i=1;i<q;i++)e[i]=Number((z>>BigInt(q-1-i))&1n);
  must(poly(e,w,Q)===BigInt(target),"target");
 }
 for(let m=4;m<=18;m++){
  const k=Math.floor(m*Math.log2(3))+1;
  if(gcd(BigInt(m),BigInt(k))!==1n||2*k<=3*m||k>=2*m)continue;
  const c=setup(m,k),t=Math.floor(m/2),seen=new Set(),deltas=[];
  for(let u=0;u<2**t;u++){let e=Array(m).fill(0);for(let j=1;j<=t;j++)e[j]=(u>>(j-1))&1;
   const o=orbit(c,e);must(!seen.has(o.N.toString()),"x0 injection");seen.add(o.N.toString());deltas.push(o.delta);res.smallMasks++}
  for(let B=1;B<=32;B++){let count=deltas.filter(d=>d<=BigInt(B)).length,sd=0n;
   for(let d=1;d<=B;d++)if(c.D%BigInt(d)===0n)sd+=BigInt(d);
   must(BigInt(count)*c.D<=BigInt(m)*(1n<<BigInt(k))*sd,"small denominator bound");res.smallDenominatorCountChecks++}
 }
 for(let L=1;L<=16;L++){let count=0;for(let u=0;u<2**L;u++){let s=0;for(let j=1;j<L;j++)s+=((u>>j)^(u>>(j-1)))&1;
  if(2*s>=L-1)count++;res.denseWordChecks++}must(count>=2**(L-1),"dense reflection")}
 for(const [m,k,q] of [[865,1371,5],[1277,2024,13],[1424,2257,7],[2301,3647,25],[2966,4701,17],[4296,6809,31]]){
  const c=setup(m,k);must(c.D%BigInt(q)===0n&&q<=m/64&&100n*c.D<3n**BigInt(m),"toy clock guards");
  const seen=new Set();
  for(let sample=0;sample<3;sample++){
   let e=Array(m).fill(0),t=Math.floor(m/2),L=t-q+1;
   for(let j=q;j<=t;j++)e[j]=sample===0?(j-q)%2:sample===1?Math.floor((j-q+1)/2)%2:1-(j-q)%2;
   const target=[0,1,q-1][sample];completion(c,e,q,target);let n=0;for(let j=q;j<t;j++)n+=e[j]^e[j+1];
   must(2*n>=L-1,"tail density");const o=orbit(c,e,false);
   must(o.amplitude&&14*o.r>m&&o.delta>1n,"toy amplitude/dense/noninteger");
   must(!seen.has(o.N.toString()),"distinct completions");seen.add(o.N.toString());
   must((c.D/o.delta)%BigInt(gcd(BigInt(target),BigInt(q)))===0n,"target gcd");
   let exceptional=(c.D**5n)*BigInt(m)**7n < (3n**BigInt(m))**5n;
   res.largeCases.push({m,k,q,target,r:o.r,denominatorBits:o.delta.toString(2).length,positiveGaps:o.gl>0n,gapRatioBelow201over100:o.gl>0n&&100n*o.gh<201n*o.gl,exceptionalRateSufficientGuard:exceptional});
  }
 }
 const scalars=[
  48n*(1n<<13100n)<(1n<<13107n)-16n,
  (1n<<256n)*32771n <1n<<32761n,
  15n+15n*32769n<1n<<32762n,
  8n<9n,
  459n*32n+9n<485n*32n
 ];
 must(scalars.every(Boolean),"scalar");res.scalarControls=scalars.length;
 {const c=setup(5,8);let i=c.m-c.s,h=(i+c.s)%c.m;let e=Array(c.m).fill(0);e[i]=1;must(1+e[h]-e[i]===0,"wrap reject");res.negativeControls++}
 {let S=new Set([0]);for(let j=0;j<5;j++)S=new Set([...S,...[...S].map(x=>(x+2)%6)]);must(S.size===3,"nonunit reject");res.negativeControls++}
 return res;
}
console.log(JSON.stringify(audit(),null,2));
