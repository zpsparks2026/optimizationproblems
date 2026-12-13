'use strict';
// Independent integer replay of the 24 inherited rank-two obstruction patterns.
function replay(orb,prior){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],edge=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),D=10000,ck=(x,s)=>{if(!x)throw Error(s)};
 const sizes=new Map(orb.records.map(r=>[r.v.join(','),r.size]));let removed=[],remaining=[],tested=0,weightedRemoved=0;
 for(let v of prior.remaining){let box=v.map(i=>orb.slots[i]),cap=(s,i,j)=>{let c=box[edge(i,j)];return s===1?c.h:-c.l},hit=null;
 for(let [p,r,u,vv] of [[0,1,2,3],[0,2,1,3],[0,3,1,2]])for(let s of [-1,1])for(let t of [-1,1])for(let w of [-1,1]){tested++;let z=-s*t*w,aa=Math.max(0,-cap(s,p,u)-cap(z,r,vv)),bb=Math.max(0,-cap(t,p,vv)-cap(w,r,u));if(aa*aa+bb*bb<=4*D*D)continue;
 let f=Array(4).fill(0n),g=f.slice();f[p]=g[r]=BigInt(2*D);f[u]=BigInt(aa*s);f[vv]=BigInt(bb*t);g[u]=BigInt(bb*w);g[vv]=BigInt(aa*z);let U=BigInt(D)*[...f,...g].reduce((a,b)=>a+b*b,0n);
 for(let i=0;i<6;i++){let [a,b]=E[i],c=2n*(f[a]*f[b]+g[a]*g[b]);U+=c*BigInt(c>=0n?box[i].h:box[i].l)}
 ck(U===2n*BigInt(D)*(4n*BigInt(D*D)-BigInt(aa*aa+bb*bb))&&U<0n,'rank-two exact trace');
 if(!hit||U<BigInt(hit.upper))hit={v,size:sizes.get(v.join(',')),f:f.map(String),g:g.map(String),upper:String(U)}
 }
 if(hit){removed.push(hit);weightedRemoved+=hit.size}else remaining.push(v)
 }
 ck(removed.length+remaining.length===prior.remainingOrbits,'incomplete');
 return {tested,removed,remaining,weightedRemoved,remainingOrbits:remaining.length,remainingLabelled:prior.remainingLabelled-weightedRemoved,within4096:remaining.length<=4096};
}
module.exports={replay};
