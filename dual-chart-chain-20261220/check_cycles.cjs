'use strict';
// Run node check_cycles.cjs TABLES.json CERT.json; obtain pinned source files lawfully, not bundled.
const fs=require('fs'),crypto=require('crypto');
const read=(p,sha)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha256').update(b).digest('hex')!==sha)throw Error('source SHA256');return JSON.parse(b)};
function checkCycles(t,c) {
 const A=(x,m)=>{if(!x)throw Error(m)},pop=n=>{let q=0;while(n){n&=n-1;q++}return q};
 let rows=[],keys=new Set();
 const push=(p,d,star,comp,cls)=>{A(pop(p)<=4&&p>=0&&p<512&&!(p&(1<<d))&&d>=0&&d<9,"edge");const id=`${p}:${d}`;A(!keys.has(id),"duplicate");keys.add(id);rows.push({id,p,d,q:p|(1<<d),rank:pop(p),star,comp,cls})};
 const joins=new Map();
 c.extra_base.forEach(([s,d,e,g,j],i)=>{A(t.stars[e][2].length===1,"e singleton");A(!joins.has(e)&&!joins.has(g)&&e!==g,"disjoint");joins.set(e,{comp:i,cls:"e"});joins.set(g,{comp:i,cls:"g"});A(j>=1&&Number.isInteger(j),"join width");});
 t.stars.forEach(([side,s,arms],i)=>{A(side===0||side===1,"side");const {comp,cls}=joins.get(i)??{comp:23+i,cls:"u"};A(new Set(arms).size===arms.length,"arms");for(let q=1;q<arms.length;q++)A(side===0?arms[q]>arms[q-1]:arms[q]<arms[q-1],"order");for(const d of arms)push(s-side*(1<<d),d,i,comp,cls);});
 A(rows.length===400&&t.stars.length===187&&c.extra_base.length===23,"source sizes");
 function cycles(rs,fn){const next=rs.map(x=>rs.map((y,j)=>y.rank===x.rank&&((y.p&x.q)===y.p)?j:-1).filter(j=>j>=0));let n=0;for(let i=0;i<rs.length;i++)for(const j of next[i])for(const k of next[j])if((rs[i].p&rs[k].q)===rs[i].p){fn(rs[i],rs[j],rs[k]);n++}return n}
 let base=[0,0,0];const nb=cycles(rows,(x,y,z)=>{A(x.star===y.star&&y.star===z.star,"cross-star cycle");base[new Set([x.id,y.id,z.id]).size-1]++});
 A(base.join(",")==="400,2256,1686","base cycle totals");
 c.extra_base.forEach(([s,d,e,g,j],i)=>push(s,d,-1,i,"f"));
 let extra={},common=0,readers=0,uniqueF=0;
 const nall=cycles(rows,(x,y,z)=>{A(x.comp===y.comp&&y.comp===z.comp,"cross-component cycle");const a=[x,y,z];if(!a.some(v=>v.cls==="f"))return;const typ=a.map(v=>v.cls).sort().join("");extra[typ]=(extra[typ]??0)+1;
 if(typ==="fff"){A(x.id===y.id&&y.id===z.id,"fff");uniqueF++;return}
 if(["eef","eff","ffg","fgg"].includes(typ)){
  const lower=a.every(v=>v.p===x.p),upper=a.every(v=>v.q===x.q);
  A(lower!==upper,"common endpoint");common++;
  const order=a.slice().sort((v,w)=>lower?v.d-w.d:w.d-v.d).map(v=>v.cls).join("");
  A(order===typ,"e/f/g reading order");readers++;
  if(typ==="eef"){const es=a.filter(v=>v.cls==="e");A(es[0].id===es[1].id,"same e arm");}
 }
 A(["eef","eff","efg","fff","ffg","fgg"].includes(typ),"unexpected class pattern");
 });
 const expected={eef:69,eff:69,efg:105,fff:23,ffg:105,fgg:183};for(const [k,v] of Object.entries(expected))A(extra[k]===v,"extra cycle count "+k);
 A(Object.keys(extra).length===6,"six classes");
 const hist={};for(const x of rows)hist[x.rank]=(hist[x.rank]??0)+1;
 return {old_edges:400,all_edges:423,old_ordered_cycles:nb,all_ordered_cycles:nall,old_distinct_edge_hist:base,new_cycle_classes:extra,common_endpoint_checks:common,reading_order_checks:readers,constant_f_cycles:uniqueF,window_lower_rank_hist:hist};
}
console.log(JSON.stringify(checkCycles(read(process.argv[2],'d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f'),read(process.argv[3],'7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17')),null,2));
