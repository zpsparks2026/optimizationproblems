"use strict";
let checked=0, admissible=0, latticeChecks=0, negative=0, fixedExamples=0, poly=0;
const vals=Array.from({length:11},(_,i)=>i-5);
function refl(S,d){return [...S].every(x=>x===d||x===-d||S.has(-x));}
function inLattice(x,d,s){return (x-d)%s===0||(x+d)%s===0;}
for(let d=1;d<=4;d++)for(let s=1;s<=5;s++){
 for(let mask=1;mask<(1<<vals.length);mask++){
  let S=new Set(vals.filter((_,i)=>mask&(1<<i))), T=new Set([...S].map(x=>x+s));
  let a=refl(S,d),b=refl(T,d);checked++;
  if(a&&b){
   admissible++;
   for(const x of S){
    if(!inLattice(x,d,s))throw Error("lattice");
    latticeChecks++;
    let y=x,steps=0;
    while(y!==d&&y!==-d&&y!==s+d&&y!==s-d){
     if(!S.has(y-2*s))throw Error("missing translation");
     y-=2*s;if(++steps>S.size)throw Error("cycle");
    }
   }
  }else if(a&&[...S].some(x=>!inLattice(x,d,s)))negative++;
  if(a&&b&&S.size>1)fixedExamples++;
 }
}
let accepted=0, nonzeroRejected=0;
for(let d=1;d<=5;d++)for(let e=-3;e<=3;e++)for(let sign of [-1,1])
for(let k=-5;k<=5;k++)for(let alpha=-12;alpha<=12;alpha++){
 let equal=(alpha===2*sign*d*k&&2*sign*e*k===0&&k*k===0);
 if(equal!==(k===0&&alpha===0))throw Error("polynomial identity");
 poly++;if(equal)accepted++;else if(alpha!==0)nonzeroRejected++;
}
if(!negative||!fixedExamples||!nonzeroRejected)throw Error("vacuous controls");
const result={checked,admissible,latticeChecks,negativeMissingSecondReflection:negative,fixedExamples,poly,accepted,nonzeroRejected};
if(typeof console!=="undefined")console.log(JSON.stringify(result));
result;
