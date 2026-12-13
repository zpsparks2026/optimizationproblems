'use strict';
// Exact complete rank-one box separation after all four triple hulls pass.
function check(orb,prior){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],D=10000n,ck=(x,s)=>{if(!x)throw Error(s)};
 const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]],ps=perms([0,1,2,3]).map(p=>({p,s:p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2?-1n:1n}));
 function det(M){let d=0n;for(let {p,s} of ps){let z=s;for(let i=0;i<4;i++)z*=M[i][p[i]];d+=z}return d}
 function make(box,sign){let M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?D:0n));for(let k=0;k<6;k++){let [i,j]=E[k],s=sign[i]*sign[j];M[i][j]=M[j][i]=s===1n?BigInt(box[k].h):-BigInt(box[k].l)}return M}
 const replace=(M,j)=>M.map(row=>row.map((v,k)=>k===j?-1n:v));
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 function find(box){let singular=0,orthants=0;for(let t=0;t<8;t++){let sign=[1n,...[0,1,2].map(i=>t&(1<<i)?-1n:1n)],M=make(box,sign),d=det(M);orthants++;if(!d){singular++;continue}let nums=Array.from({length:4},(_,i)=>det(replace(M,i)));if(!nums.every(n=>n*d>0n))continue;let z=nums.map((n,i)=>sign[i]*(d>0n?n:-n)),g=z.reduce(gcd,0n);z=z.map(n=>n/g);let u=D*z.reduce((s,v)=>s+v*v,0n);for(let k=0;k<6;k++){let [i,j]=E[k],c=2n*z[i]*z[j];u+=c*BigInt(c>=0n?box[k].h:box[k].l)}ck(u<0n,'stationary witness sign');for(let i=0;i<4;i++)ck(M[i].reduce((s,v,j)=>s+v*nums[j],0n)===-d,'Cramer exact identity');return {orthants,singular,z:z.map(String),upper:String(u)}}return {orthants,singular}}
 let key=v=>v.join(','),sizes=new Map(orb.records.map(r=>[key(r.v),r.size])),removed=[],remaining=[],orthants=0,singular=0,weightedRemoved=0;
 for(let v of prior.remaining){let w=find(v.map(i=>orb.slots[i]));orthants+=w.orthants;singular+=w.singular;if(w.z){removed.push({v,size:sizes.get(key(v)),z:w.z,upper:w.upper});weightedRemoved+=sizes.get(key(v))}else remaining.push(v)}
 const identity=Array(6).fill({l:0,h:0}),singularPhysical=Array(6).fill({l:10000,h:10000});ck(!find(identity).z&&!find(singularPhysical).z,'physical controls');const bad=Array(6).fill({l:-5000,h:-5000});ck(find(bad).z,'negative control');
 ck(remaining.length+removed.length===prior.remainingOrbits,'coverage');
 return {orthants,singular,removed,remaining,weightedRemoved,remainingOrbits:remaining.length,remainingLabelled:prior.remainingLabelled-weightedRemoved,within4096:remaining.length<=4096,physicalControls:2,negativeControls:1};
}
module.exports={check};
