"use strict";
function check(){
 const P=1009;let seed=2815;const rnd=()=>{seed=(seed*48271)%2147483647;return seed%P},m=x=>((x%P)+P)%P;
 let compared=0,negative_order=0,negative_sign=0,noncommuting=0,cases=0;
 for(const d of [2,3])for(let z=0;z<40;z++){
  const N=8, Z=()=>Array(d*d).fill(0), I=()=>Z().map((_,i)=>i%(d+1)===0?1:0), add=(A,B)=>A.map((x,i)=>m(x+B[i])),mul=(A,B)=>Z().map((_,k)=>m(Array.from({length:d},(_,j)=>A[Math.floor(k/d)*d+j]*B[j*d+k%d]).reduce((a,b)=>a+b,0))),scale=(A,s)=>A.map(x=>m(x*s)),eq=(A,B)=>A.every((x,i)=>x===B[i]),A=Z().map(rnd),B=Z().map(rnd),gamma=rnd()||1;
  if(!eq(mul(A,B),mul(B,A)))noncommuting++;
  const zeroSeries=()=>Array.from({length:N+1},Z),constant=C=>{let a=zeroSeries();a[0]=C;return a},smul=(a,b)=>{let c=zeroSeries();for(let n=0;n<=N;n++)for(let i=0;i<=n;i++)c[n]=add(c[n],mul(a[i],b[n-i]));return c};
  function Hseries(g){let h=zeroSeries();h[1]=I();for(let n=2;n<=N;n++)for(let i=1;i<n-1;i++)h[n]=add(h[n],scale(mul(mul(mul(B,h[i]),A),h[n-1-i]),g));return h}
  const H=Hseries(gamma),HA=smul(H,constant(A)),BH=smul(constant(B),H),HB=smul(H,constant(B));
  let R=[new Map(),new Map([["0,0",I()]])];
  for(let n=2;n<=N;n++){let map=new Map();function put(k,l,C){const id=k+","+l;map.set(id,add(map.get(id)||Z(),C))}
    for(const [id,C] of R[n-1]){const [k,l]=id.split(",").map(Number);put(k+1,l,mul(A,C));if(k>0)put(k-1,l,scale(mul(B,C),gamma));else put(0,l+1,mul(B,C));}R.push(map)}
  function factors(h,L,Q,negative){let left=[constant(I())],right=[constant(I())];for(let k=1;k<N;k++){left.push(smul(left[k-1],L));right.push(smul(right[k-1],Q))}
   let bad=false;for(let k=0;k<N;k++)for(let l=0;l<N-k;l++){let s=smul(smul(left[k],h),right[l]);for(let n=1;n<=N;n++){let expected=R[n].get(k+","+l)||Z();if(!eq(s[n],expected)){if(!negative)throw Error(`mismatch ${d} ${z} ${k} ${l} ${n}`);bad=true}if(!negative)compared+=d*d;}}return bad}
  factors(H,HA,BH,false);if(factors(H,HA,HB,true))negative_order++;
  const Hbad=Hseries(m(-gamma));if(factors(Hbad,smul(Hbad,constant(A)),smul(constant(B),Hbad),true))negative_sign++;cases++;
 }
 if(negative_order!==cases||negative_sign!==cases||noncommuting!==cases)throw Error("negative controls not distinguished");
 return {modulus:P,initial_seed:2815,cases,noncommuting,exact_coefficient_entries:compared,negative_wrong_order:negative_order,negative_wrong_sign:negative_sign,degree:8,scope:"Finite exact formal coefficient identities, not operator resolvent proof or native execution."}
}
console.log(JSON.stringify(check(),null,2));
