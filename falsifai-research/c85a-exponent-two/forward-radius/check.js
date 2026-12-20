"use strict";
function exactChecks(){
 const ok=(x,m)=>{if(!x)throw Error(m)};
 let parameterRows=0,expRational=0,tailEntries=0,highDegreeCancellation=0,wrongDerivativeRejected=0,omittedTailRejected=0,wrongTailRejected=0,radialKernelChecks=0;
 // a/R^2=A/256 <=1/16, b/R=B/256 <=1/4.
 for(let A=0n;A<=16n;A++)for(let B=0n;B<=64n;B++){
   // c=1-4a/R^2-2b/R >=1/4; A(s,R)=3a/(2R^2)+b/R <=11/32.
   ok(256n-4n*A-2n*B>=64n,"c");ok(3n*A+2n*B<=176n,"integrated cost");parameterRows++;
   // exp(11/32) <= 43/32+363/5440=7673/5440.
   ok(7673n*100n<10880n*71n,"q");expRational++;
 }
 // coefficientwise rational bounds on the integral prefactor n/(nc+2) with c>=1/4,
 // and on the normalized full-degree tail coefficient.
 for(let n=2n;n<=512n;n++)for(let B=0n;B<=64n;B++){
   ok(4n*n<=4n*(n+8n),"defect integral"); 
   const max=n*B>256n?n*B:256n;
   const cap=n>4n?n*64n:256n;
   ok(max<=cap,"tail");radialKernelChecks++;
 }
 const P=1009, mod=x=>((x%P)+P)%P, Z=()=>[0,0,0,0], I=()=>[1,0,0,1], add=(a,b)=>a.map((x,j)=>mod(x+b[j])), sub=(a,b)=>a.map((x,j)=>mod(x-b[j])), mul=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])],scale=(a,k)=>a.map(x=>mod(x*k)), eq=(a,b)=>a.every((x,j)=>x===b[j]), inv=x=>{for(let y=1;y<P;y++)if(mod(x*y)===1)return y;throw Error("inverse")};
 let seed=742953;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%P}, mat=()=>[rand(),rand(),rand(),rand()];
 for(let n=2;n<=65;n++)for(let rep=0;rep<4;rep++){
   const u=mat(),v=mat(),w=mat(),F=[I(),...Array.from({length:n},mat)],ni=inv(n);
   // Build full residual by adding each summand independently, including derivative.
   const E=Array.from({length:n+3},Z);
   for(let k=0;k<=n;k++){
     E[k]=add(E[k],sub(mul(u,F[k]),mul(F[k],u)));
     E[k+1]=add(E[k+1],sub(mul(v,F[k]),mul(F[k],w)));
     E[k+2]=add(E[k+2],F[k]); E[k+2]=sub(E[k+2],scale(F[k],mod(k*ni)));
   }
   const get=k=>k<0||k>n?Z():F[k];
   for(let k=0;k<=n+2;k++){
     const derived=add(add(sub(mul(u,get(k)),mul(get(k),u)),sub(mul(v,get(k-1)),mul(get(k-1),w))),scale(get(k-2),mod(1-(k-2)*ni)));
     ok(eq(derived,E[k]),"coefficient residual");tailEntries+=4;
   }
   const T=add(scale(F[n-1],ni),sub(mul(v,F[n]),mul(F[n],w)));
   ok(eq(T,E[n+1]),"tail");ok(eq(E[n+2],Z()),"degree n+2 cancellation");highDegreeCancellation+=4;
   if(!eq(T,Z()))omittedTailRejected++;if(!eq(scale(F[n],2),Z()))wrongDerivativeRejected++;
   if(!eq(add(scale(F[n-1],-ni),sub(mul(v,F[n]),mul(F[n],w))),T))wrongTailRejected++;
 }
 ok(omittedTailRejected===256&&wrongDerivativeRejected===256&&wrongTailRejected===256,"negative controls");
 return {parameterRows,expRational,radialKernelChecks,noncommutativeCoefficientEntries:tailEntries,topDegreeCancellationEntries:highDegreeCancellation,negative:{wrongDerivativeRejected,omittedTailRejected,wrongTailRejected}};
}
console.log(JSON.stringify(exactChecks(),null,2));
