// Exact arithmetic-only certificate for the published C49 Gupta exchange.
"use strict";
const A=26498n,B=36687n,C=16047n,H=10000000000000n,T=242634764409389612n;
const Q=1570593974214809544n,D=1000000000000000000n,E=1000000000000000000n,K=125000000000000000n;
function check(a,b,c,h,t,q,d,e,k){
  if([a,b,c,h,t,q,d,e,k].some(x=>typeof x!=="bigint"||x<=0n)) throw Error("positive integer inputs");
  const R=a*h+t, V=b*h;
  // (V,T) is a subeigenvector for [[a,b],[c,a]], with rate R/h.
  const conditions={
    rootLower:t*t<=b*c*h*h,
    rootUpper:(t+1n)*(t+1n)>b*c*h*h,
    vectorBound:V>=t,
    strictRate:R*d**24n>h*q**24n,
    relativeSlack:R*d**24n*e>=h*q**24n*(e+4n),
    endpointFactor:50n*(V+t)>83n*V,
    qSquared:100n*q*q<249n*d*d,
    bernoulli:4n*k>=e/2n && 8n*k>=e, // equivalently 1+4k/e >= 3/2
    upperBracket:(a*h+t+1n)*d**24n<h*(q+1n)**24n
  };
  if(Object.values(conditions).some(x=>!x)) throw Error("failed "+Object.keys(conditions).filter(x=>!conditions[x]).join(","));
  return {conditions,rootLowerMargin:(b*c*h*h-t*t).toString(),rootUpperMargin:((t+1n)**2n-b*c*h*h).toString(),relativeSlackMargin:(R*d**24n*e-h*q**24n*(e+4n)).toString(),endpointMargin:(50n*(V+t)-83n*V).toString(),qSquaredMargin:(249n*d*d-100n*q*q).toString(),upperBracketMargin:(h*(q+1n)**24n-(a*h+t+1n)*d**24n).toString(),chainCopies:k.toString(),dimension:(24n*k+2n).toString()};
}
function synthetic(){
  let matrices=0,checks=0;
  for(let a=1n;a<=5n;a++)for(let b=1n;b<=9n;b++)for(let c=1n;c<=9n;c++)for(let h=1n;h<=4n;h++){
    let t=0n;while((t+1n)**2n<=b*c*h*h)t++;
    if(t===0n||b*h<t)continue;
    matrices++;
    let x=1n,y=1n;
    for(let k=0n;k<=8n;k++){
      // coordinatewise induction and normalized total lower bound, no division.
      const power=(a*h+t)**k, scale=h**k, v=b*h;
      if(x*scale*v<power*v || y*scale*v<power*t || (x+y)*scale*v<power*(v+t)) throw Error("subeigenvector oracle");
      checks++; [x,y]=[a*x+b*y,c*x+a*y];
    }
  }
  return {matrices,checks};
}
function main(){
 const args=[A,B,C,H,T,Q,D,E,K], result=check(...args);
 const bad=[[4,T+1n],[4,T-100n],[5,Q+1n],[8,K-1n],[2,C-1n],[1,0n],[3,0n],[7,0n]];
 let rejected=0;for(const [i,v] of bad){const x=args.slice();x[i]=v;try{check(...x)}catch(e){rejected++;}}
 if(rejected!==bad.length)throw Error("negative control escaped: "+rejected);
 return {...result,synthetic:synthetic(),negativeControls:rejected,arithmeticOnly:true};
}
if(typeof module!=="undefined")module.exports={main,check,synthetic};
if(typeof require!=="undefined"&&typeof module!=="undefined"&&require.main===module)console.log(JSON.stringify(main(),null,2));
