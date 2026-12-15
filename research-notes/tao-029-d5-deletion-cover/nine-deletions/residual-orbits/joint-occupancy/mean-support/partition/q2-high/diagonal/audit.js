'use strict';
module.exports=function(result){
const assert=(x,m)=>{if(!x)throw Error(m)},B=BigInt,out=[];
const root=(i,j,t,u)=>Array.from({length:5},(_,k)=>k===i?t:k===j?u:0),key=v=>v.join();
for(let row of result.out.filter(x=>x.best)){
let z=row.best,D=new Set([...Array.from({length:4},(_,i)=>root(0,i+1,1,1)),...row.extra].map(key));
assert(z.redundant.length===1,'expected one diagonal redundancy');let d=z.redundant[0],C=d.centers,L=d.leaves,s=d.signs;
assert(C.length===2&&L.length===3&&C.every(i=>Math.abs(d.n[i])===d.d)&&L.every(i=>2*Math.abs(d.n[i])===d.d),'diagonal shape');
assert(C.every(i=>z.cuts.some(c=>c.strict&&c.row[i]===s[i]&&c.row.every((a,k)=>k===i||a===0))),'strict center cuts');
let pairs=[];for(let j of L){assert(z.caps.some(v=>v.low&&v.n.every((x,k)=>x===v.d*(C.includes(k)||k===j?s[k]:0))),'triangle cover');let retained=C.filter(i=>!D.has(key(root(i,j,s[i],-s[j]))));assert(retained.length>0,'opposite-center retained premise');pairs.push({leaf:j,retainedCenters:retained})}
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)assert(!D.has(key(root(L[i],L[j],s[L[i]],s[L[j]]))),'retained positive leaf pair');
let slices=[];for(let v of z.caps.filter(v=>v.partitionAudit.saturation)){let t=v.partitionAudit.saturation,small=0,roots=0,cut=0;
for(let u of t.vertices){let n=u.n.map(B),d=B(u.d),Q=n.reduce((s,x)=>s+x*x,0n);assert(Q<=2n*d*d,'slice vertex norm bound');assert(n.reduce((s,x,i)=>s+x*B(v.n[i]),0n)===2n*B(v.d)*d,'slice plane');if(Q<2n*d*d){small++;continue}let isroot=n.filter(x=>x!==0n).length===2&&n.filter(x=>x!==0n).every(x=>x===d||x===-d);if(isroot)roots++;else{assert(z.cuts.some(c=>c.strict&&n.reduce((s,x,i)=>s+x*B(c.row[i]),0n)===B(c.rhs)*d),'equal norm nonroot must be on strict cut');cut++}}
assert(t.cap===0&&v.h<t.h,'saturation ruled out');slices.push({normal:v.n,denominator:v.d,vertices:t.vertices.length,small,roots,strictCut:cut})}
assert(z.audit.patterns.length===6,'six total twelve occupancies');out.push({id:row.previousIndex,diagonal:d,retainedWitnesses:pairs,slices,occupancies:z.audit.patterns.length})
}
assert(out.map(x=>x.id).join(',')==='9,34','closed indices');return out
};
