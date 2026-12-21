/* Independent 74-point selection derived from earlier authored 75-point witness. Source tables not redistributed. */
function special74(t,mut=null){
 const labels=[0,1,7,0,8,2,0,4,5,4,4,3,1,2,1,7,5,4,4,3,1,2,1,8,4,0,8,7,4,1,4,1,0,9,0,8,4,1,5,2,5,8,0,9,4,2,4,2,1,1,0,8,8,6,7,6,0,1,0,7,4,1,4,1,8,7,7,0,5,2,4,1,7,2,0,0,5,2,5,2,0,5,5,4,5,2,5,2];
 const ck=(v,m)=>{if(!v)throw Error(m)};
 function neg(a,b){let c=0,w=1;for(let i=0;i<7;i++,w*=3,a=Math.floor(a/3),b=Math.floor(b/3))c+=((6-a%3-b%3)%3)*w;return c}
 function lines(A){let a=[...A].sort((a,b)=>a-b),s=new Set(a),L=[];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let k=neg(a[i],a[j]);if(k>a[j]&&s.has(k))L.push([a[i],a[j],k])}return L}
 const O=[...Object.keys(t.ordinary).map(Number),...t.ordinary_isolated],M=Object.keys(t.marked).map(Number),P=new Set(t.positive),U=new Set(Array.from({length:2187},(_,i)=>i));
 for(const a of M)for(const b of O)U.delete(neg(a,b));const V=new Set(U);for(const a of O)for(const b of O)if(P.has(a)===P.has(b))V.delete(neg(a,b));const vv=[...V].sort((a,b)=>a-b);
 ck(vv.length===88&&U.size===229&&labels.length===88,"pool");
 if(mut==="restore")labels[58]=9;
 if(mut==="outer")labels[2]=1;
 if(mut==="inner")labels[2]=9;
 const T=vv.filter((x,i)=>labels[i]),lab=new Map(vv.map((x,i)=>[x,labels[i]])),outer=x=>Math.floor((lab.get(x)-1)/3),inner=x=>(lab.get(x)-1)%3;
 ck(T.length===74&&T.filter(x=>!M.includes(x)).length===22,"74-point size");
 const TL=lines(T);ck(TL.every(l=>new Set(l.map(outer)).size!==2),"outer sum");
 const stats=[];
 for(let k=0;k<3;k++){const A=T.filter(x=>outer(x)===k),L=lines(A),used=new Set(L.flat());ck(L.every(l=>new Set(l.map(inner)).size===3),"inner sum");stats.push([A.length,L.length,A.length-used.size,...[0,1,2].map(j=>[...used].filter(x=>inner(x)===j).length)])}
 ck(JSON.stringify(stats)===JSON.stringify([[28,10,11,7,8,2],[28,10,11,8,7,2],[18,6,6,5,5,2]]),"rate fibres");
 const OO=new Set(O),MM=new Set([...M,...T]);let n=0,m=0;for(const a of MM)for(const b of MM){ck(!OO.has(neg(a,b)),"exactly two marks");n++}for(const a of O)for(const b of O){if(T.includes(neg(a,b)))ck(P.has(a)!==P.has(b),"special sign");m++}
 return {size:T.length,outsideM:T.filter(x=>!M.includes(x)).length,deleted_sorted_V_index:58,proper_lines:TL.length,transversal:TL.filter(l=>new Set(l.map(outer)).size===3).length,stats,marked_union_size:MM.size,marked_pairs:n,ordinary_pairs:m,rate:"B_37(22+B_85(30,4),6+B_57(10,2))"};
}
if(require.main===module){const fs=require('node:fs'),crypto=require('node:crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source hash');const t=JSON.parse(raw);const result=special74(t);const controls=[];for(const m of ['restore','outer','inner']){try{special74(t,m);throw Error('control accepted')}catch(e){if(e.message==='control accepted')throw e;controls.push([m,true,String(e)])}}console.log(JSON.stringify({result,controls},null,2));}
