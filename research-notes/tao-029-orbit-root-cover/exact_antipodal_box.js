'use strict';
// Exact four-point feasibility when one labelled edge is fixed at -1.
function replay(orb,prior){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],edge=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),D=10000n,ck=(x,s)=>{if(!x)throw Error(s)};
 const square=x=>x*x, outside=(a,b,c,sgn)=>{a=BigInt(a);b=BigInt(b);c=BigInt(c);let s=c*D-a*b;return (sgn>0?s>0n:s<0n)&&square(s)>(square(D)-square(a))*(square(D)-square(b))};
 function triple(a,b,c){if(a.l>b.h&&outside(a.l,b.h,c.l,1))return false;if(b.l>a.h&&outside(a.h,b.l,c.l,1))return false;if(a.l+b.l>0&&outside(a.l,b.l,c.h,-1))return false;if(a.h+b.h<0&&outside(a.h,b.h,c.h,-1))return false;return true}
 function one(box,k){const [i,j]=E[k];ck(box[k].l===-10000&&box[k].h===-10000,'not exact antipodal');const [u,v]=[0,1,2,3].filter(x=>x!==i&&x!==j);
 function intersect(x,y){return {l:Math.max(x.l,-y.h),h:Math.min(x.h,-y.l)}}
 const a=intersect(box[edge(i,u)],box[edge(j,u)]),b=intersect(box[edge(i,v)],box[edge(j,v)]),c=box[edge(u,v)];
 return {possible:a.l<=a.h&&b.l<=b.h&&triple(a,b,c),a,b,c,edge:k};
 }
 const sizes=new Map(orb.records.map(r=>[r.v.join(','),r.size]));let removed=[],remaining=[],tested=0,exactAntipodal=0,weightedRemoved=0;
 for(let v of prior.remaining){let box=v.map(i=>orb.slots[i]),hit=null,results=[];
 for(let k=0;k<6;k++)if(box[k].l===-10000&&box[k].h===-10000){let r=one(box,k);tested++;results.push(r);if(!r.possible)hit=r}
 if(results.length){exactAntipodal++;ck(results.every(r=>r.possible===results[0].possible),'inconsistent exact antipodal reduction')}
 if(hit){removed.push({v,size:sizes.get(v.join(',')),...hit});weightedRemoved+=sizes.get(v.join(','))}else remaining.push(v)
 }
 const pt=x=>({l:x,h:x}),physical=[-10000,0,0,0,0,-10000].map(pt),bad=[-10000,5000,5000,-5000,-5000,-10000].map(pt);ck(one(physical,0).possible&&one(physical,5).possible&&!one(bad,0).possible,'controls');
 ck(removed.length+remaining.length===prior.remainingOrbits,'incomplete');
 return {tested,exactAntipodal,removed,remaining,weightedRemoved,remainingOrbits:remaining.length,remainingLabelled:prior.remainingLabelled-weightedRemoved,within4096:remaining.length<=4096,controls:3};
}
module.exports={replay};
