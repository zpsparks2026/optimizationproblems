"use strict";
const ordinary=require("./finite_node.cjs").space,cert=require("./coefficient_witness.cjs"),a=require("./greedy_block.cjs");
let rng=173946713;
function rand(){let t=rng=(rng+0x6D2B79F5)>>>0;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return (t^(t>>>14))>>>0}
const results=[];
for(const b of [131,141,181,249,637]){
  const R=2*b+11,cols=Array.from({length:b},()=>{let v=0n;for(let r=0;r<R;r+=32)v|=BigInt(rand())<<BigInt(r);return v&((1n<<BigInt(R))-1n)}),all=Array.from({length:b},(_,i)=>i);
  const indices=all.filter(i=>(rand()&1)!==0);
  const f=cert.verify(cols,all,R,ordinary),s=cert.verify(cols,indices,R,ordinary);
  if(f.rank!==b||s.rank!==indices.length)throw Error("unexpected deficient matrix");
  results.push({arity:b,rows:R,full:f,subset:s});
}
let inputCases=0;
for(const b of [1,3,5,8])for(const [n,d] of [[1n,22n],[3n,7n],[2n,1n]]){
 let c=[0,0],mass=[0n,0n],seen=new Set();for(const [w,q] of a.inputs(b,n,d)){
   let k=w.filter(x=>x===0).length;let key=w.join("");if(seen.has(key))throw Error("duplicate input");seen.add(key);c[k]++;mass[k]+=q;
 }
 const Q=(2n*d)**BigInt(b);
 if(c[0]!==2**b||c[1]!==b*2**(b-1)||mass[0]!==Q||mass[1]*d!==Q*BigInt(b)*n)throw Error("mass identity");
 inputCases++;
}
let greedyCases=0;
for(const l of [1,2,3,4]){
 const K={words:()=>a.words(l,[1,2])},D=2n;
 const choices=[{mass:[0n,1n,5n]},{mass:[4n,5n,1n]}];
 let low=[4n,6n,6n],v=Array.from({length:l},()=>low.slice());
 const initial=a.weightedSum(K,v);
 for(let j=0;j<l;j++){const before=a.weightedSum(K,v);a.chooseOne(K,v,j,choices,D);if(a.weightedSum(K,v)<before)throw Error("greedy decrease");greedyCases++}
 if(a.weightedSum(K,v)<initial)throw Error("total decrease");
}
console.log(JSON.stringify({results,totalRepresentatives:results.reduce((s,x)=>s+x.full.representatives+x.subset.representatives,0),inputCases,greedyCases},null,2));
