'use strict';
const check=function check(t){
 const labels=[0,1,7,0,8,2,0,4,5,4,4,3,1,2,1,7,5,4,4,3,1,2,1,8,4,0,8,7,4,1,4,1,0,9,0,8,4,1,5,2,5,8,0,9,4,2,4,2,1,1,0,8,8,6,7,6,0,1,9,7,4,1,4,1,8,7,7,0,5,2,4,1,7,2,0,0,5,2,5,2,0,5,5,4,5,2,5,2];
 function req(p,m){if(!p)throw Error(m)}
 function neg(a,b){let c=0,w=1;for(let i=0;i<7;i++,w*=3,a=Math.floor(a/3),b=Math.floor(b/3))c+=((6-a%3-b%3)%3)*w;return c}
 function lines(A){let a=[...A].sort((a,b)=>a-b),s=new Set(a),L=[];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let k=neg(a[i],a[j]);if(k>a[j]&&s.has(k))L.push([a[i],a[j],k])}return L}
 const O=[...Object.keys(t.ordinary).map(Number),...t.ordinary_isolated],M=Object.keys(t.marked).map(Number),P=new Set(t.positive),U=new Set(Array.from({length:2187},(_,i)=>i));
 for(const a of M)for(const b of O)U.delete(neg(a,b));const V=new Set(U);for(const a of O)for(const b of O)if(P.has(a)===P.has(b))V.delete(neg(a,b));
 const vv=[...V].sort((a,b)=>a-b);req(O.length===200&&new Set(O).size===200&&M.length===183&&P.size===100&&[...P].every(x=>O.includes(x)),"source sizes");req(U.size===229&&V.size===88&&M.every(x=>U.has(x))&&O.every(x=>!U.has(x))&&vv.filter(x=>M.includes(x)).length===56,"pool sizes");for(const a of U)for(const b of U)req(!O.includes(neg(a,b)),"U U O");
 const T=vv.filter((x,i)=>labels[i]),TL=lines(T),lab=new Map(vv.map((x,i)=>[x,labels[i]]));const outer=x=>Math.floor((lab.get(x)-1)/3),inner=x=>(lab.get(x)-1)%3;
 req(labels.length===88&&T.length===75&&T.filter(x=>!M.includes(x)).length===22&&TL.length===132&&TL.every(l=>new Set(l.map(outer)).size!==2)&&TL.filter(l=>new Set(l.map(outer)).size===3).length===104,"outer");
 const stats=[];for(let k=0;k<3;k++){let A=T.filter(x=>outer(x)===k),L=lines(A),inv=new Set(L.flat());req(L.every(l=>new Set(l.map(inner)).size===3),"inner");stats.push([A.length,L.length,A.length-inv.size,...[0,1,2].map(j=>[...inv].filter(x=>inner(x)===j).length)])}
 req(JSON.stringify(stats)===JSON.stringify([[28,10,11,7,8,2],[28,10,11,8,7,2],[19,8,4,6,6,3]]),"counts");
 const S=new Set([...M,...T]),A=new Set(Array.from({length:2187},(_,i)=>i));for(const a of S)for(const b of S)A.delete(neg(a,b));req(A.size===200&&O.every(x=>A.has(x)),"O extension");
 let minConflict=999;for(const x of U)if(!M.includes(x)){let count=[0,0,0];for(const a of M){let b=neg(a,x);if(a<b&&M.includes(b))count[(-(t.marked[a]+t.marked[b])+6)%3]++}for(let c=0;c<3;c++)minConflict=Math.min(minConflict,count.reduce((s,v,j)=>s+(j===c?0:v),0))}req(minConflict===6,"M extension");
 return {U:229,V:88,T:75,outsideM:22,lines:132,transversal:104,stats,ordinaryExtensionPool:200,markedMinimumDeletionWithFixedLabels:minConflict};
};
const fs=require('node:fs'),crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source SHA-256');
console.log(JSON.stringify(check(JSON.parse(raw)),null,2));
