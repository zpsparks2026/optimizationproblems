'use strict';
module.exports=function(result){
const B=BigInt,gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a},assert=(c,m)=>{if(!c)throw Error(m)};
let audits=[];
for(let x of result.out.filter(x=>x.best)){let reduced=[];for(let v of x.best.caps){if(v.h>=v.partitionAudit.new)continue;let vs=v.partitionAudit.vertices,min=null,c=0;for(let u of vs)for(let w of vs){let den=B(u.d)*B(w.d),num=u.n.reduce((s,t,i)=>s+B(t)*B(w.n[i]),0n);if(min===null||num*min.d<min.n*den)min={n:num,d:den};assert(num>den,'invalid strict pair');c++}let g=gcd(min.n,min.d);assert(min.n*6n===min.d*7n,'expected minimum');assert(min.n*6000n<min.d*7006n,'perturbed lower bound must fail');reduced.push({n:v.n,d:v.d,pairs:c,minDot:[String(min.n/g),String(min.d/g)],h:v.h,largerBoundRejected:true})}assert(reduced.length===1,'expected one strict pair reduction');audits.push({id:x.previousIndex,reduced})}
assert(audits.map(x=>x.id).join(',')==='19,27,71','selected masks');return audits
};
