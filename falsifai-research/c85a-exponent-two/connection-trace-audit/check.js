"use strict";
function runChecks(){
 let weights=0, traces=0, cancellations=0, negative=0, radii=0, sums=0;
 const check=(x)=>{if(!x)throw Error("exact check failed")};
 // Exact Pythagorean weights: p_j is product of previous s_j.
 let pn=1n,pd=1n;
 for(let j=1;j<=100;j++){
   let q=2n*4n**BigInt(j), aN=2n*q,aD=q*q+1n;
   check(65n*aN*4n**BigInt(j)>=64n*aD);
   check(25n*pn>24n*pd);
   check(10n*pn*aN*4n**BigInt(j)>9n*pd*aD);
   weights+=3;
   pn*=q*q-1n; pd*=q*q+1n;
 }
 // integer-scaled arbitrary weighted shifts and arbitrary X (no finite Cuntz assumption).
 for(let n=4;n<=30;n++)for(let seed=1;seed<=8;seed++){
   let r=Array.from({length:n-1},(_,j)=>BigInt(244+(j+seed)%6));
   let x=Array.from({length:n-1},(_,j)=>BigInt(1+(17*j+23*seed)%97));
   let diag=Array.from({length:n},(_,j)=>(j<n-1?r[j]*x[j]:0n)-(j>0?r[j-1]*x[j-1]:0n));
   for(let m=2;m<n;m++){
     let pref=diag.slice(0,m).reduce((a,b)=>a+b,0n);
     let interval=diag.slice(1,m).reduce((a,b)=>a+b,0n);
     check(pref===r[m-1]*x[m-1]);check(interval===r[m-1]*x[m-1]-r[0]*x[0]);traces+=2;
     // formal scalar pole shift at first diagonal; deleting first rank-one test cancels every lambda
     let lambda=BigInt(seed*101);
     let pert=diag.map((v,j)=>v+(j===0?lambda:0n));
     check(pert.slice(1,m).reduce((a,b)=>a+b,0n)===interval);
     check(pert.slice(0,m).reduce((a,b)=>a+b,0n)===pref+lambda);cancellations+=2;
     check(interval!==r[m-1]*x[m-1]);negative++;
   }
 }
 for(let d=3n;d<=40n;d++)for(let p=d/2n+1n;p<d;p++){
   let invN=(4n*p-d)**2n,invD=p*(4n*p+d);
   check(5n*invN<9n*invD);radii++;
   let x=4n*p;
   for(let m=1;m<=12;m++){
     let s=0n;for(let j=1;j<=m;j++)s+=x**BigInt(j)*d**BigInt(m-j);
     check(s*(x-d)<x**BigInt(m+1));sums++;
   }
 }
 check((4n-1n)**2n===9n && 1n*(4n+1n)===5n);
 return {weights,traces,cancellations,negative,radii,sums,limit_inverse_qA:"9/5",limit_cost:"9/10",scope:"exact local scalar and finite rank boundary regressions only"};
}
console.log(JSON.stringify(runChecks(),null,2));
