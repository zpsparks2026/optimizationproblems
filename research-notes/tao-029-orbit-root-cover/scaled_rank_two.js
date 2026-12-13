'use strict';
// Independently scaled pivots and orthogonal column rank-two PSD witnesses.
function replay(orb,prior){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],edge=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),D=10000,ck=(x,s)=>{if(!x)throw Error(s)},gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 const pool=[];for(let a=1;a<=6;a++)for(let b=-6;b<=6;b++)if(b&&gcd(a,b)===1)for(let e of [-1,1])for(let h of [-1,1])pool.push([e*a,e*b,-h*b,h*a]);
 const ratios=[];for(let P=1;P<=4;P++)for(let R=1;R<=4;R++)if(P!==R&&gcd(P,R)===1)ratios.push([P,R]);
 const sizes=new Map(orb.records.map(r=>[r.v.join(','),r.size]));let removed=[],remaining=[],tested=0,weightedRemoved=0;
 for(let v of prior.remaining){let box=v.map(i=>orb.slots[i]),cap=(s,i,j)=>{let c=box[edge(i,j)];return s*(s>=0?c.h:c.l)},hit=null;
 outer:for(let [p,r,u,vv] of [[0,1,2,3],[0,2,1,3],[0,3,1,2]])for(let [a,b,c,d] of pool)for(let [P,R] of ratios){tested++;let L=a*a+b*b;ck(a*c+b*d===0&&c*c+d*d===L,'orthogonal columns');let A=Math.max(0,-P*cap(a,p,u)-R*cap(b,r,u)),B=Math.max(0,-P*cap(c,p,vv)-R*cap(d,r,vv));if(A*A+B*B<=(P*P+R*R)*D*D*L)continue;
 let f=Array(4).fill(0n),g=f.slice();f[p]=BigInt(P*D*L);g[r]=BigInt(R*D*L);f[u]=BigInt(A*a);f[vv]=BigInt(B*c);g[u]=BigInt(A*b);g[vv]=BigInt(B*d);let U=BigInt(D)*[...f,...g].reduce((a,b)=>a+b*b,0n);
 for(let i=0;i<6;i++){let [j,k]=E[i],m=2n*(f[j]*f[k]+g[j]*g[k]);U+=m*BigInt(m>=0n?box[i].h:box[i].l)}
 ck(U===BigInt(D*L)*(BigInt((P*P+R*R)*D*D*L)-BigInt(A*A+B*B))&&U<0n,'anisotropic exact trace');
 hit={v,size:sizes.get(v.join(',')),f:f.map(String),g:g.map(String),upper:String(U),basis:[p,r,u,vv],rotation:[a,b,c,d],pivots:[P,R]};break outer;
 }
 if(hit){removed.push(hit);weightedRemoved+=hit.size}else remaining.push(v)
 }
 ck(removed.length+remaining.length===prior.remainingOrbits,'incomplete');
 return {rotationCount:pool.length,ratioCount:ratios.length,tested,removed,remaining,weightedRemoved,remainingOrbits:remaining.length,remainingLabelled:prior.remainingLabelled-weightedRemoved,within4096:remaining.length<=4096};
}
module.exports={replay};
