"use strict";
const check=function(){
const z=n=>Array.from({length:n},()=>Array(n).fill(0n)), ident=n=>z(n).map((r,i)=>r.map((_,j)=>i===j?1n:0n)), add=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])), scale=(a,s)=>a.map(r=>r.map(x=>x*s)), mul=(a,b)=>a.map((r,i)=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0n))), tr=a=>a.map((r,i)=>r.map((_,j)=>a[j][i])), eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j]));
const assert=(x,msg)=>{if(!x)throw Error(msg)};
let stable=0,unstable=0,boundary=0,word=0,identity=0,spacing=0,negative=0;
let seed=1234567;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
for(let n=2;n<=7;n++)for(let trial=0;trial<60;trial++){
 let q=BigInt(1+trial%4),e=BigInt(1+trial%5),ds=[z(n),z(n)];
 for(let i=1;i<n;i++)for(let j=0;j<i;j++)for(let a of ds)a[i][j]=BigInt(rng()%5)-2n;
 const A=p=>ds.reduce((s,a)=>add(s,mul(mul(tr(a),p),a)),z(n));
 const R=p=>{let s=z(n),b=p;for(let k=0;k<n;k++){s=add(s,scale(b,q**BigInt(2*(n-1-k))));b=A(b)}assert(eq(b,z(n)),"nilpotence");return s};
 const I=ident(n),T=z(n);T[n-1][n-1]=1n;const r0=R(I),r1=R(T),H=q**BigInt(2*(n-1)),den=q*q*H,K=e*e*r1[0][0];
 let sum=0n,words=[I];for(let k=0;k<n;k++){for(let w of words){sum+=w[n-1][0]**2n*q**BigInt(2*(n-1-k));word++}words=words.flatMap(w=>ds.map(a=>mul(a,w)))}
 assert(sum===r1[0][0],"return sum");
 if(K<den){stable++;let P=add(scale(r0,den-K),scale(r1,e*e*r0[0][0]));let E=z(n);E[0][n-1]=e;assert(eq(add(scale(P,q*q),scale(add(A(P),mul(mul(tr(E),P),E)),-1n)),scale(I,q*q*H*(den-K))),"Lyapunov identity");assert(P[0][0]>0n,"positive pivot");identity++}
 else if(K===den){boundary++;assert(r0[0][0]>0n,"strict source contradiction");negative++}
 else {unstable++;assert(q*q*r0[0][0]>0n&&den-K<0n,"negative scalar fixed point");negative++}
}
for(let n=4;n<=300;n++){let k=BigInt(Math.floor(Math.sqrt(n))),a=k-1n,d=BigInt(n-1);assert(4n*a*k**(d-1n)+a**d<4n*k**d,"spacing condition");spacing++}
 // explicit boundary: D=e_21, X=0, E=e_12, all normalized; return gain exactly 1.
 const d=[[0n,0n],[1n,0n]],e=[[0n,1n],[0n,0n]];assert(eq(mul(d,d),z(2))&&eq(mul(e,e),z(2))&&mul(e,d)[0][0]===1n,"negative control");negative++;
return {stable,unstable,boundary,word,identity,spacing,negative,scope:"same-agent finite integer checks; no actual C030 return bound or native validation"};
};
console.log(JSON.stringify(check(),null,2));
