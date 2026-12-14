"use strict";
// Count identity: M^k=[[u_k,b v_k],[c v_k,u_k]].
// u'=a u+bc v, v'=u+a v. For t=T/H <= sqrt(bc),
// H u'+T v' >= ((aH+T)/H)(H u+T v).
const A=26498n,B=36687n,C=16047n,H=10000000000000n,T=242634764409389612n;
const Q=1570593974214809544n,D=10n**18n,E=10n**18n,K=60000000000000000n;
function check(a,b,c,h,t,q,d,e,k){
 if([a,b,c,h,t,q,d,e,k].some(x=>typeof x!=="bigint"||x<=0n))throw Error("positive inputs");
 const r=a*h+t;
 const margins={
   square:b*c*h*h-t*t,
   sum:(b+c)*h-2n*t,
   relative:r*d**24n*e-h*q**24n*(e+4n),
   endpoint:2n*(e+4n*k)*d*d-e*q*q
 };
 if(margins.square<0n||margins.sum<0n||margins.relative<0n||margins.endpoint<=0n)throw Error("certificate fails");
 return {margins:Object.fromEntries(Object.entries(margins).map(([k,v])=>[k,v.toString()])),copies:k.toString(),dimension:(24n*k+2n).toString(),priorCopies:(2n**56n).toString(),fewerCopies:k<2n**56n};
}
function test(){
 let cases=0, comparisons=0;
 for(let a=1n;a<=6n;a++)for(let b=1n;b<=10n;b++)for(let c=1n;c<=10n;c++)for(let h=1n;h<=5n;h++){
  let t=0n;while((t+1n)**2n<=b*c*h*h)t++;
  for(const T of [t,t/2n,0n]){
   let u=1n,v=0n,x=1n,y=1n;cases++;
   for(let k=0n;k<=9n;k++){
    const s=(a*h+T)**k,scale=h**k;
    if(x!==u+b*v||y!==u+c*v||2n*u+(b+c)*v!==x+y)throw Error("count identity");
    if((h*u+T*v)*scale<h*s||(x+y)*scale<2n*s)throw Error("recurrence lower bound");
    [u,v]=[a*u+b*c*v,u+a*v];[x,y]=[a*x+b*y,c*x+a*y];comparisons++;
   }
  }
 }
 return {cases,comparisons};
}
function main(){
 const args=[A,B,C,H,T,Q,D,E,K], result=check(...args);
 const bad=[[4,T+1n],[4,T-100n],[5,Q+1n],[8,50000000000000000n],[2,C-1n],[1,0n],[3,0n],[7,0n]];
 let rejects=0;for(const [i,z] of bad){const x=args.slice();x[i]=z;try{check(...x)}catch{rejects++;}}
 if(rejects!==bad.length)throw Error("negative control escaped");
 return {...result,synthetic:test(),negativeControls:rejects,arithmeticOnly:true};
}
if(typeof module!=="undefined")module.exports={main,check,test};
if(typeof require!=="undefined"&&typeof module!=="undefined"&&require.main===module)console.log(JSON.stringify(main(),null,2));
