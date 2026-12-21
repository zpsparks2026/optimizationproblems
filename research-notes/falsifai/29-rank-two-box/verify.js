"use strict";
function verify(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const det=A=>{if(A.length===0)return 1n;return A[0].reduce((t,v,j)=>t+(j%2?-1n:1n)*v*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n)};
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
 const frac=(n,d)=>{if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]};
 const lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
 const L=[[10,-10,-8,-8],[-10,10,-8,5],[-8,-8,10,-10],[-8,5,-10,10]].map(r=>r.map(BigInt));
 const U=[[10,5,-8,-8],[5,10,-8,5],[-8,-8,10,5],[-8,5,5,10]].map(r=>r.map(BigInt));
 const minima=[],counts={faces:0,singular:0,stationary_nonnegative:0};
 for(let mask=0;mask<8;mask++){
  const s=[1n,...[2,1,0].map(i=>mask&(1<<i)?-1n:1n)];
  const M=L.map((r,i)=>r.map((v,j)=>s[i]*s[j]*(s[i]*s[j]>0n?U[i][j]:v)));
  let min=[2n,1n];
  for(let f=1;f<16;f++){
   const ix=[0,1,2,3].filter(i=>f&(1<<i)),k=ix.length;
   const A=ix.map(i=>[...ix.map(j=>M[i][j]),-1n]);A.push([...ix.map(()=>1n),0n]);
   const D=det(A);counts.faces++;if(!D){counts.singular++;continue;}
   const ns=Array.from({length:k+1},(_,j)=>det(A.map((r,i)=>r.map((v,h)=>h===j?(i===k?1n:0n):v))));
   if(ns.slice(0,k).some(n=>n*D<0n))continue;
   counts.stationary_nonnegative++;
   const val=frac(ns[k],10n*D);if(lt(val,min))min=val;
  }
  minima.push(min.map(String).join("/"));
 }
 assert(minima.join(",")==="11/335,11/335,1/10,1/4,11/335,1/10,1/10,1/10","orthant minima");
 assert(counts.faces===120&&counts.singular===8&&counts.stationary_nonnegative===79,"face counts");
 const V=[[10n,0n],[0n,10n],[7n,7n],[7n,-7n]];
 const W=V.map(v=>V.map(w=>v[0]*w[0]+v[1]*w[1]));
 const support=(l,u)=>W.reduce((a,r,i)=>a+r.reduce((b,v,j)=>b+v*(v>=0n?u[i][j]:l[i][j]),0n),0n);
 assert(support(L,U)===-100n,"rank two certificate");
 const LL=L.map(r=>r.map(x=>x*10n)),UU=U.map(r=>r.map(x=>x*10n));
 for(const [i,j] of [[0,2],[0,3],[1,2]]){LL[i][j]=LL[j][i]=-81n;UU[i][j]=UU[j][i]=-79n;}
 LL[1][3]=LL[3][1]=49n;
 assert(support(LL,UU)===-440n,"robust widened box");
 const allL=L.map((r,i)=>r.map((_,j)=>i===j?10n:-10n)),allU=U.map((r,i)=>r.map((_,j)=>i===j?10n:5n));
 assert(support(allL,allU)>=3960n,"physical identity control");
 return {minima,counts,rank_two_support:"-10",widened_support:"-22/5",certificate:W.map(r=>r.map(String)),physical_identity_control:"passed"};
}
console.log(JSON.stringify(verify(), null, 2));
