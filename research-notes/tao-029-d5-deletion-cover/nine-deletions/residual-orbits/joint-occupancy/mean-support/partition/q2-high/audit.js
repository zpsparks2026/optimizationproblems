'use strict';
module.exports=function(result){
const assert=(x,m)=>{if(!x)throw Error(m)},out=[];
for(let row of result.out.filter(x=>x.best)){
let cut=row.best.cuts.find(c=>c.q2Rule),R=cut.q2Rule,center=cut.i,free=R.free,con=[0,1,2,3,4].filter(i=>i!==center&&!free.includes(i));
let D=[...Array.from({length:4},(_,i)=>Array.from({length:5},(_,j)=>j===0||j===i+1?1:0)),...row.extra],leaf=D.filter(v=>v[center]===0),pure=leaf.filter(v=>v.every((z,j)=>z===0||free.includes(j)));
assert(JSON.stringify(leaf)===JSON.stringify(R.leaf),'leaf root reconstruction');assert(JSON.stringify(pure)===JSON.stringify(R.pure),'free roots reconstruction');assert(pure.length<=1,'zero-free case fails: would need three pure-free points');
let tested=0,admissible=0,excluded=0;
for(let code=0;code<256;code++){let w=Array.from({length:4},(_,i)=>(code>>(2*i))&3);if(w.filter(z=>z===0).length>pure.length)continue;if(w.some((z,i)=>(z&w[(i+1)%4])!==0))continue;
assert(w.every(z=>z!==3),'at most one zero means every nonempty support has a nonempty neighbor');admissible++;
if(R.type==='commonSignedFree'){let [j,s]=R.common[0];assert(free.includes(j)&&leaf.every(v=>v[j]===s),'common signed free hypothesis');for(let a of [-1,0,1])for(let b of [-1,0,1]){tested++;let signs=[a,b,-a,-b];assert(!signs.every(t=>t===1),'opposite free axes force a nonpositive coordinate');excluded++}}
else{assert(pure.length===0,'clean constrained criterion needs no pure free roots');let j=R.clean[0],bit=1<<con.indexOf(j);assert(con.includes(j)&&leaf.every(v=>!v[j]||v.some((z,k)=>z&&k!==j&&!free.includes(k))),'clean support hypothesis');tested++;assert(w.some(z=>z===bit),'adjacent disjoint singleton supports must use clean leaf');excluded++}
}
assert(tested===excluded&&admissible>0,'support exclusions');assert(row.best.audit.patterns.length===1&&row.best.audit.patterns[0].proof.saturation!==undefined,'remaining occupancy has saturated q0 obstruction');out.push({id:row.previousIndex,rule:R.type,center,free,constrained:con,admissibleSupportPatterns:admissible,signOrSupportTests:tested,excluded})
}assert(out.map(x=>x.id).join(',')==='11,12','closed IDs');return out
};
