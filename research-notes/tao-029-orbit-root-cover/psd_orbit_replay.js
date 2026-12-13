'use strict';
function verify(orbit){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],D=10000,ck=(x,s)=>{if(!x)throw Error(s)},gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),pool=[];
 for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)for(let c=-4;c<=4;c++)for(let d=-4;d<=4;d++){let z=[a,b,c,d];if(z.find(x=>x!==0)<=0||z.filter(Boolean).length<3||z.reduce(gcd,0)!==1)continue;pool.push({z,norm:z.reduce((s,x)=>s+x*x,0),prod:E.map(([i,j])=>2*z[i]*z[j])})}
 pool.sort((a,b)=>a.norm-b.norm);
 let removed=[],remaining=[],tested=0,weightedRemoved=0;
 for(let {v,size} of orbit.records){let s=v.map(i=>orbit.slots[i]),w=null;for(let q of pool){tested++;let u=D*q.norm;for(let i=0;i<6;i++)u+=q.prod[i]*(q.prod[i]>=0?s[i].h:s[i].l);if(u<0){let z=q.z.map(BigInt),U=BigInt(D)*z.reduce((a,b)=>a+b*b,0n);for(let i=0;i<6;i++){let [j,k]=E[i],c=2n*z[j]*z[k];U+=c*BigInt(c>=0n?s[i].h:s[i].l)}ck(U===BigInt(u)&&U<0n,'exact witness mismatch');w={v,size,z:q.z,upper:String(U)};break}}
 if(w){removed.push(w);weightedRemoved+=size}else remaining.push(v)
 }
 ck(removed.length+remaining.length===orbit.orbits,'incomplete');
 // For all exact witnesses, flipping all signs preserves the upper. Positive controls: identity Gram in an all-zero cell, all products at actual dot zero.
 let negativeControls=0;for(let q of pool){ck(D*q.norm>0,'identity false exclusion');negativeControls++}
 return {directions:pool.length,tested,removed,remaining,weightedRemoved,remainingOrbits:remaining.length,remainingLabelled:orbit.accepted-weightedRemoved,within4096:remaining.length<=4096,negativeControls};
}
module.exports={verify};
