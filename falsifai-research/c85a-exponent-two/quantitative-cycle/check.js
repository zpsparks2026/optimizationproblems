"use strict";
const check = function check(){
 let ratio=0, envelopes=0, stages=0, catalan=0, negatives=0, consts=0, tail=0;
 const assert=(b)=>{if(!b)throw Error("failed exact check")};
 const fact=[1n];for(let i=1;i<=64;i++)fact.push(fact[i-1]*BigInt(i));
 for(let K=1;K<=20;K++){
  const k=BigInt(K),Q=4n*k+4n,M=2n**(10n*k+1n),d=1n+k*M,C=8n*M*d;
  assert(M<=2n**(11n*k));assert(d<=2n**(12n*k));assert(C<=2n**(26n*k));assert(Q<=2n**(3n*k));assert(3n*Q*C<=2n**(31n*k));
  const A=(3n*Q*C)**k,L=C*d*A**(k+1n);
  assert(L<=2n**(100n*k**3n));assert(7680n*L**7n<=2n**(713n*k**3n));consts+=7;
  assert(3n**(6n*k)<2n**(10n*k));envelopes++;
  for(let j=1;j<=K;j++)for(let l=1;l<=j;l++){
   const m=BigInt(j+1);
   assert(6n*Q**BigInt(j)<=(3n*Q)**m);stages++;
   // Ratio of center and arm residues after cancelling the common gap:
   // integer numerators use denominator M; same-arm gaps are 2M*|r-l|.
   const upper=(4n*k+2n)**BigInt(j-1), denom=2n**BigInt(j-1)*fact[l-1]*fact[j-l];
   assert(upper<=denom*2n**(10n*k));envelopes++;
   for(const jc of [1,Math.ceil(K/2),K])for(const ic of [0n,M/2n,M-1n])for(const ia of [0n,M/2n,M-1n]){
    let num=1n;for(let rr=1;rr<=j;rr++)if(rr!==l)num*=2n*BigInt(jc+rr)*M+ic+ia;
    const den=(2n*M)**BigInt(j-1)*fact[l-1]*fact[j-l];
    assert(num*2n<=M*den);assert(num<=upper*M**BigInt(j-1));ratio+=2;
    if(2n*num>den)negatives++;
   }
  }
  for(const a of [1n,2n,17n,100n]){
   const b=d*a,C0=M*(b+1n);
   assert(M+M*b*C0<=C0*C0); // induction coefficient budget
   assert(4n*C0<=C*a);catalan+=2;
  }
 }
 // Exact dyadic threshold control, using 360*t <= 2^(t-1), integral t.
 for(let t=16;t<=512;t++){assert(360n*BigInt(t)<=2n**BigInt(t-1));tail++}
 // t^(3/4) <= t/2 for t>=16 follows after fourth powers.
 for(let t=16;t<=512;t++){let x=BigInt(t);assert(16n*x**3n<=x**4n);tail++}
 assert(120n*64n===7680n && 88n*64n<7680n);consts++;
 return {ratio,envelopes,stages,catalan,consts,tail,undiluted_negative_controls:negatives,scope:"Exact integer controls only; no finite sample is used to infer infinite-dimensional norm or contraction."}
};
console.log(JSON.stringify(check(),null,2));
