// Original finite source-interface audit; no data bundled. Usage: node star_interface_audit.js tables.json c4a_v3_cert.json
const fs=require('node:fs'),crypto=require('node:crypto');
function checkStars(t,c){
 const ck=(v,m)=>{if(!v)throw Error(m)},bits=(p,n=9)=>Array.from({length:n},(_,i)=>i).filter(i=>(p>>i)&1),count=p=>bits(p).length;
 function weight(s,d){let num=31n,k=0;for(let i=0;i<9;i++){const b=Boolean(s&(1<<i));num*=BigInt(b?16-2**k:2**k);k+=Number(b)}return [num,32n*16n**9n*2n**BigInt(d+1-count(s&((1<<d)-1)))];}
 let orders=0,ratios=0,labels=0;
 const starWeights=t.stars.map(([side,p,arms])=>{
  ck(arms.length>0&&arms.length<=6,"rank bound");const avail=side?bits(p).reverse():bits(511^p);
  const start=avail.indexOf(arms[0]);ck(start>=0&&arms.every((d,i)=>d===avail[start+i]),"nonconsecutive arm order");orders++;
  const v=arms.map(d=>weight(p-side*(1<<d),d));const r=v.length;
  for(let i=0;i<r;i++){const [a,b]=v[i];ck(a>0n&&b>0n,"nonpositive weight");
   if(i+1<r){const [x,y]=v[i+1];ck(a*y===2n*b*x,"arm ratio");ratios++}
   const [u,w]=v[r-1];ck(a*w===u*b*2n**BigInt(r-1-i),"label mass");labels+=2**(r-1-i);
  }
  return v[r-1];
 });
 const old=t.stars.flatMap(([side,p,ds],star)=>ds.map(d=>({s:p-side*(1<<d),d,star,comp:star,kind:"o"})));
 const edges=old.map(x=>({...x}));let widths=0;
 for(const [s,d,e,g,j] of c.extra_base){
  ck(Number.isInteger(j)&&j>0,"width");
  ck(t.stars[e][2].length===1&&e!==g,"joined e arm");widths++;
  for(const x of edges){if(x.star===e){x.comp=e;x.kind="e"}if(x.star===g){x.comp=e;x.kind="g"}}
  edges.push({s,d,star:-1,comp:e,kind:"f"});
 }
 ck(new Set(edges.map(x=>`${x.s}:${x.d}`)).size===423,"duplicate edge");
 const adj=edges.map(x=>edges.flatMap((y,i)=>count(x.s)===count(y.s)&&(y.s&~(x.s|(1<<x.d)))===0?[i]:[]));
 const cycles={};let oldCount=0,orderCount=0;
 for(let i=0;i<edges.length;i++)for(const j of adj[i])for(const k of adj[j]){
   if(!adj[k].includes(i))continue;const a=[edges[i],edges[j],edges[k]];
   ck(a.every(x=>x.comp===a[0].comp),"cross component cycle");
   const pat=a.map(x=>x.kind).sort().join("");
   if(!pat.includes("f")){ck(a.every(x=>x.star===a[0].star),"cross old-star cycle");oldCount++;continue}
   cycles[pat]=(cycles[pat]||0)+1;
   if(pat==="efg")continue;if(pat==="fff"){ck(i===j&&j===k,"fff");continue}
   const low=a.every(x=>x.s===a[0].s),high=a.every(x=>(x.s|(1<<x.d))===(a[0].s|(1<<a[0].d)));
   ck(low!==high,"common endpoint");const order=[...a].sort((x,y)=>low?x.d-y.d:y.d-x.d);
   ck(order.map(x=>x.kind).join("")===pat,"edge order");
   ck((order[0].d===order[1].d)===(pat==="eef"||pat==="ffg"),"tie at first arms");
   if(pat==="eef")ck(order[0]===order[1]&&order[1].d!==order[2].d,"eef identity");
   orderCount++;
 }
 for(const [k,v] of Object.entries({eef:69,eff:69,efg:105,fff:23,ffg:105,fgg:183}))ck(cycles[k]===v,"cycle count");
 ck(oldCount===4342,"old cycle total");
 // Uniform lower bound for finite-rank products; exact rational tail.
 let num=1n,den=1n;for(let i=1n;i<=34n;i++){num*=2n**i-1n;den*=2n**i}num*=2n**34n-1n;den*=2n**34n;
 ck(num*100000000n>den*28878807n,"rank constant");
 return {stars_ordered:orders,arm_weight_ratios:ratios,nonzero_label_bounds:labels,old_cycle_count:oldCount,extra_cycle_counts:cycles,joined_endpoint_order_checks:orderCount,joined_widths:widths,rank_constant_verified:true};
}
const raw=process.argv.slice(2).map(p=>fs.readFileSync(p));
const hashes=raw.map(b=>crypto.createHash('sha256').update(b).digest('hex'));
if(JSON.stringify(hashes)!==JSON.stringify(['d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f','7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17']))throw Error('source digest mismatch');
console.log(JSON.stringify(checkStars(...raw.map(b=>JSON.parse(b))),null,2));
