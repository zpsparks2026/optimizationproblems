'use strict';
// Independent subset-order transfer replay, integer arithmetic, no third-party dependencies.
// This is a combinatorial identity checker, NOT a spherical-code certificate verifier.
const fac=k=>{let v=1n;for(let i=2;i<=k;i++)v*=BigInt(i);return v};
const fall=(n,k)=>{let v=1n;for(let i=0;i<k;i++)v*=BigInt(n-i);return v};
const bits=s=>{let n=0;while(s){s&=s-1;n++;}return n};
const assert=(b,s)=>{if(!b)throw Error(s)};
function replay(){
 const count={cases:0,topIdentities:0,recoveries:0,globalSums:0,mutationsRejected:0,globalZeroNotLocal:0,coefficientChecks:0};
 for(let N=4;N<=12;N++)for(let m=2;m<=Math.min(8,N);m++){
  const L=Array.from({length:m+1},()=>[]);
  for(let s=1;s<2**N;s++){const j=bits(s);if(j<=m)L[j].push(s)}
  const A=fall(N-1,m-1), w=Array.from({length:m+1},(_,j)=>j?fac(m-j)*fall(N-1,j-1):0n);
  const g=Array.from({length:m+1},()=>new Map()), h=Array.from({length:m+1},()=>new Map());
  const lift=(f,S)=>{let a=0n;for(let z=S;z;z&=z-1)a+=f.get(S^(z&-z))||0n;return a};
  const F=(S)=>{let a=0n;for(let T=S;T;T=(T-1)&S)a+=w[bits(T)]*(h[bits(T)].get(T)||0n);return a};
  for(let j=1;j<m;j++)for(let S of L[j])g[j].set(S,BigInt((S*31+j*13+N*17)%113-56));
  for(let j=1;j<=m;j++)for(let S of L[j])h[j].set(S,lift(g[j-1],S)-(j<m?BigInt(N-j)*g[j].get(S):0n));
  let H=0n;for(let j=1;j<=m;j++)for(let S of L[j])H+=h[j].get(S);
  assert(H===0n,'global sum');count.globalSums++;
  for(let S of L[m]){assert(F(S)===0n,'local identity');count.topIdentities++}
  let recovered=Array.from({length:m},()=>new Map());
  for(let j=1;j<m;j++)for(let S of L[j]){
   let num=lift(recovered[j-1],S)-h[j].get(S),den=BigInt(N-j);
   assert(num%den===0n,'division');let v=num/den;recovered[j].set(S,v);
   assert(v===g[j].get(S),'recovery');count.recoveries++
  }
  for(let j=1;j<=m;j++){
   const mult=fall(N-j,m-j)/fac(m-j);
   assert(w[j]*mult===A,'extension coefficient');count.coefficientChecks++
  }
  let S=L[m][0];h[m].set(S,h[m].get(S)+1n);
  assert(F(S)===A,'mutation');count.mutationsRejected++;
  // Zero total is weaker than pointwise membership when m<N.
  if(m<N){
   for(let j=1;j<=m;j++)h[j].clear();
   h[1].set(1,1n);h[1].set(2,-1n);
   let T=L[m].find(T=>(T&1)&&!(T&2));
   assert(T!==undefined&&F(T)===w[1],'zero-sum control');count.globalZeroNotLocal++
  }
  count.cases++;
 }
 let weights=Array.from({length:4},(_,i)=>fac(4-i-1)*fall(42,i)/6n);
 assert(weights.join(',')==='1,14,287,11480','N43 weights');count.coefficientChecks++;
 return {count,N43Weights:weights.map(String),scope:'exact subset-order identity only; no PSD/SOS certificate or unrestricted bound'};
}
if(typeof module!=='undefined')module.exports={replay};
if(typeof require==='function'&&require.main===module)console.log(JSON.stringify(replay(),null,2));
