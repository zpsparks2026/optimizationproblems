"use strict";
// Reference constructor for finite inputs that fit host array indices.
// The mathematical specification has arbitrary finite lengths.
// Exhaustive enumeration is intentionally impractical at competitive sizes.
const {node}=require("./finite_node.cjs");
const EN=10661655n,ED=33554432n,BN=320731n,BD=1000000n;
function* words(n,alphabet){
  if(!Number.isSafeInteger(n)||n<0)throw Error("host index limit");
  const v=Array(n).fill(alphabet[0]);let done=false;
  while(!done){yield v.slice();let i=n-1;while(i>=0&&v[i]===alphabet[alphabet.length-1]){v[i]=alphabet[0];i--}
    if(i<0)done=true;else v[i]=alphabet[alphabet.indexOf(v[i])+1]}
}
function* inputs(b,n,d){
  const nonzero=d**BigInt(b),one=2n*n*d**BigInt(b-1);
  for(const w of words(b,[1,2])){
    yield [w,nonzero];
    for(let j=0;j<b;j++)if(w[j]===1){const v=w.slice();v[j]=0;yield [v,one]}
  }
}
function masses(evaluate,swap,b,n,d){
  const a=[0n,0n,0n];for(const [w,q] of inputs(b,n,d)){const c=evaluate(w,swap);if(c!==null)a[c]+=q}return a;
}
function* matrixChoices(b){
  const R=2*b+11,bits=BigInt(R),mask=(1n<<bits)-1n,limit=1n<<BigInt(b*R);
  for(let h=0n;h<limit;h++){
    let z=h;const columns=[];for(let j=0;j<b;j++){columns.push(z&mask);z>>=bits}
    yield {columns,swap:0};yield {columns,swap:1}
  }
}
function dot(a,b){return a.reduce((s,x,i)=>s+x*b[i],0n)}
function weightedSum(K,vecs){
  let total=0n;for(const c of K.words()){let p=1n;for(let j=0;j<c.length;j++)p*=vecs[j][c[j]];total+=p}return total;
}
function coefs(K,vecs,j){
  const a=[0n,0n,0n];
  for(const c of K.words()){let p=1n;for(let i=0;i<c.length;i++)if(i!==j)p*=vecs[i][c[i]];a[c[j]]+=p}
  return a;
}
function chooseOne(K,vecs,j,choices,D){
  const coeff=coefs(K,vecs,j),threshold=dot(coeff,vecs[j]);
  for(const a of choices){const scaled=a.mass.map(x=>x*D);if(dot(coeff,scaled)>=threshold){vecs[j]=scaled;return a}}
  throw Error("no choice meets the proved lower expectation");
}
function* accepted(K,selected,b,n,d){
  function* expand(c,j,blocks,sums,q){
    if(j===c.length){yield [blocks.flat(),sums.slice(),q];return}
    for(const [w,m] of inputs(b,n,d)){
      if(selected[j].evaluate(w,selected[j].swap)!==c[j])continue;
      blocks.push(w);sums.push(w.reduce((a,x)=>(a+x)%3,0));yield* expand(c,j+1,blocks,sums,q*m);blocks.pop();sums.pop();
    }
  }
  for(const c of K.words())yield* expand(c,0,[],[],1n);
}
// K and seed are same-length finite cap specs, with replayable words(), contains().
// seed.cardinality must be the exact number of words. Caller constructs the
// actual seed product from an ordinary cap; no capacity oracle is used.
function lift({b,n,d,K,seed,T}){
  if(!Number.isSafeInteger(b)||b<131||n<=0n||d<=0n||K.dimension!==seed.dimension)throw Error("invalid lift input");
  const l=K.dimension;if(!Number.isSafeInteger(l)||l<=0||!Number.isSafeInteger(b*l))throw Error("host index limit");
  const Q=(2n*d)**BigInt(b),D=2n*d*ED*BD;
  // Integer mass of a block = actual normalized mass * Q.
  // Multiply additionally by D to store all lower expectations as integers.
  const low=[Q*BN*(D/BD),Q*EN*BigInt(b)*n*(D/(2n*d*ED)),Q*EN*BigInt(b)*n*(D/(2n*d*ED))];
  const vecs=Array.from({length:l},()=>low.slice()),selected=[];
  const initial=weightedSum(K,vecs);
  for(let j=0;j<l;j++){
    function* choices(){for(const a of matrixChoices(b)){const evaluate=node(a.columns,b,T);yield {...a,evaluate,mass:masses(evaluate,a.swap,b,n,d)}}}
    selected.push(chooseOne(K,vecs,j,choices(),D));
  }
  const raw=weightedSum(K,selected.map(a=>a.mass));
  if(raw*D**BigInt(l)<initial)throw Error("greedy loss");
  const denom=3n**BigInt(l);let translate=null,after=0n;
  for(const t of words(l,[0,1,2])){
    let q=0n;for(const [w,s,m] of accepted(K,selected,b,n,d)){if(seed.contains(s.map((a,j)=>(a-t[j]+3)%3)))q+=m}
    if(q*denom>=raw*seed.cardinality){translate=t;after=q;break}
  }
  if(translate===null)throw Error("translate averaging failure");
  const contains=w=>{
    if(w.length!==b*l)return false;
    const c=[],s=[];for(let j=0;j<l;j++){
      const v=w.slice(j*b,(j+1)*b),q=selected[j].evaluate(v,selected[j].swap);if(q===null)return false;
      c.push(q);s.push(v.reduce((a,x)=>(a+x)%3,0));
    }
    return K.contains(c)&&seed.contains(s.map((a,j)=>(a-translate[j]+3)%3));
  };
  return {dimension:b*l,contains,words:function*(){for(const [w,s] of accepted(K,selected,b,n,d)){if(seed.contains(s.map((a,j)=>(a-translate[j]+3)%3)))yield w}},
    weightNumerator:after,weightDenominator:Q**BigInt(l),choices:selected.map(a=>({columns:a.columns.map(String),swap:a.swap})),translate};
}
module.exports={words,inputs,masses,weightedSum,coefs,chooseOne,lift};
