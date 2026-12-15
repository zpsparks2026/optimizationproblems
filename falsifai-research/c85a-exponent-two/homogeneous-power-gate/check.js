"use strict";
function run(){
const I=d=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(i===j)));
const zero=d=>I(d).map(r=>r.map(()=>0n));
const add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v+B[i][j]));
const sub=(A,B)=>A.map((r,i)=>r.map((v,j)=>v-B[i][j]));
const scale=(A,s)=>A.map(r=>r.map(v=>s*v));
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,k)=>s+v*B[k][j],0n)));
const gram=A=>mul(tr(A),A);
const eq=(A,B)=>A.every((r,i)=>r.every((v,j)=>v===B[i][j]));
const ck=(x,msg)=>{if(!x)throw Error(msg)};
let seed=20261215n;const rand=()=>{seed=(1664525n*seed+1013904223n)%4294967296n;return seed%7n-3n};
const mat=d=>I(d).map(r=>r.map(rand));
const out={cases:0,gram_entry_checks:0,quadratic_form_checks:0,wrong_adjoint_rejections:0,commutator_entry_checks:0,wrong_order_rejections:0,explicit_growth_checks:0,metric_example_checks:0,negative_metric_controls:0};
const cp=(As,G,wrong=false)=>As.reduce((s,A)=>add(s,wrong?mul(mul(A,G),tr(A)):mul(mul(tr(A),G),A)),zero(G.length));
const inner=(G,v)=>v.reduce((s,x,i)=>s+x*G[i].reduce((t,g,j)=>t+g*v[j],0n),0n);
for(let d=1;d<=4;d++)for(let m=1;m<=3;m++)for(let t=0;t<16;t++){
 const As=Array.from({length:m},()=>mat(d));let G=I(d),Gbad=I(d),words=[I(d)];let rejected=false;
 for(let k=1;k<=6;k++){
 G=cp(As,G);Gbad=cp(As,Gbad,true);
 words=words.flatMap(W=>As.map(A=>mul(W,A)));
 const explicit=words.reduce((s,W)=>add(s,gram(W)),zero(d));
 ck(eq(G,explicit),"Gram recursion");out.gram_entry_checks+=d*d;
 if(!eq(G,Gbad))rejected=true;
 for(let l=0;l<3;l++){const v=Array.from({length:d},rand);const direct=words.reduce((s,W)=>s+W.reduce((q,row)=>{let a=row.reduce((u,x,i)=>u+x*v[i],0n);return q+a*a},0n),0n);ck(inner(G,v)===direct,"quadratic form");out.quadratic_form_checks++}
 }
 out.cases++;if(rejected)out.wrong_adjoint_rejections++;
 const X=mat(d),D=mat(d),E=sub(sub(mul(D,X),mul(X,D)),I(d));let powers=[I(d)];for(let k=1;k<=9;k++)powers.push(mul(powers[k-1],X));let bad=false;
 for(let k=1;k<=9;k++){let rhs=scale(powers[k-1],BigInt(k));for(let j=0;j<k;j++)rhs=add(rhs,mul(mul(powers[j],E),powers[k-1-j]));ck(eq(rhs,sub(mul(D,powers[k]),mul(powers[k],D))),"Leibniz");out.commutator_entry_checks+=d*d;const wrong=add(scale(powers[k-1],BigInt(k)),scale(mul(E,powers[k-1]),BigInt(k)));if(!eq(rhs,wrong))bad=true}
 if(bad)out.wrong_order_rejections++;
}
const a=[[1n,0n],[0n,1n]],e=[[0n,1n],[0n,0n]];let G=I(2);
for(let k=0;k<=256;k++){ck(eq(G,[[1n,0n],[0n,BigInt(k+1)]]),"linear Gram growth");G=cp([a,e],G);out.explicit_growth_checks+=4}
for(let c=2n;c<=64n;c++){
 const A=[[0n,c],[1n,0n]],B=[[1n,0n],[0n,c]],g=[[1n,0n],[0n,c*c]];
 // For A alone, A^T G A=c^2 G? direct A^T G A=diag(c^2,c^2), not c^2 G.
 // Instead choose A=[[0,c^2],[1,0]] then A^T G A=c^2 G.
 const C=[[0n,c*c],[1n,0n]];ck(eq(cp([C],g),scale(g,c*c)),"metric eigenmatrix");out.metric_example_checks+=4;
 ck(!eq(cp([A],g),scale(g,c*c)),"false metric");out.negative_metric_controls++;
}
ck(out.wrong_adjoint_rejections>0&&out.wrong_order_rejections>0,"negative controls");
return out;
}
console.log(JSON.stringify(run(),null,2));
