'use strict';
const labels=[0,1,7,0,8,2,0,4,5,4,4,3,1,2,1,7,5,4,4,3,1,2,1,8,4,0,8,7,4,1,4,1,0,9,0,8,4,1,5,2,5,8,0,9,4,2,4,2,1,1,0,8,8,6,7,6,0,1,9,7,4,1,4,1,8,7,7,0,5,2,4,1,7,2,0,0,5,2,5,2,0,5,5,4,5,2,5,2];
function audit(t,labels){
 const req=(p,m)=>{if(!p)throw Error(m)};
 function neg(a,b){let c=0,w=1;for(let i=0;i<7;i++,w*=3,a=Math.floor(a/3),b=Math.floor(b/3))c+=((6-a%3-b%3)%3)*w;return c}
 const O=new Set([...Object.keys(t.ordinary).map(Number),...t.ordinary_isolated]),M=new Set(Object.keys(t.marked).map(Number)),P=new Set(t.positive);
 const U=new Set(Array.from({length:2187},(_,i)=>i));for(const x of M)for(const y of O)U.delete(neg(x,y));const V=new Set(U);for(const x of O)for(const y of O)if(P.has(x)===P.has(y))V.delete(neg(x,y));
 req(V.size===labels.length,"indexed labels");
 const T=new Set([...V].sort((a,b)=>a-b).filter((x,i)=>labels[i]));
 req(O.size===200&&M.size===183&&T.size===75,"sizes");
 function alphabet(O,M,T,P){let sets={O,M,T};let counts={},signs={},bad=[],n=0;const s=x=>P.has(x)?1:-1;
 for(const a of "OMT")for(const b of "OMT")for(const c of "OMT"){let count=0;const k=a+b+c;let ss=new Set();for(const x of sets[a])for(const y of sets[b]){n++;let z=neg(x,y);if(!sets[c].has(z))continue;count++;ss.add(JSON.stringify([a==="O"?s(x):0,b==="O"?s(y):0,c==="O"?s(z):0]));if([a,b,c].filter(x=>x!=="O").length===2)bad.push(["two_marked",k,x,y,z]);if(k==="OOO"&&!(s(x)===s(y)&&s(y)===s(z)))bad.push(["ordinary_sign",x,y,z]);if(k==="OOT"&&s(x)===s(y))bad.push(["special_sign",x,y,z]);}counts[k]=count;signs[k]=[...ss].map(JSON.parse);}return {n,counts,signs,bad_count:bad.length,first:bad[0]??null};}
 const base=alphabet(O,M,T,P);req(base.bad_count===0,"alphabet contract");
 const badP=new Set(P);badP.delete([...P].find(x=>Object.hasOwn(t.ordinary,x)));
 const badT=new Set(T);let o=[...O][0],same=[...O].find(x=>!O.has(neg(x,o))&&P.has(x)===P.has(o));badT.add(neg(same,o));
 const badM=new Set(M);badM.add(o);
 const controls=[alphabet(O,M,T,badP),alphabet(O,M,badT,P),alphabet(O,badM,T,P)].map(x=>({bad_count:x.bad_count,first:x.first}));req(controls.every(x=>x.bad_count>0),"controls");
 const masks=[7,14,19,25,28,37,41,42,50,52], rows=[];
 const add=(type,mask,s,marked)=>rows.push({type,mask,s,marked,id:rows.length,read:type==="E"?[0,1,2].find(i=>!(mask&(1<<i))):-1});
 add("A",0,0,false);for(const m of masks)for(const s of [-1,1])add("B",m,s,false);for(const s of [-1,1])add("C",0,s,false);
 for(let i=0;i<6;i++)for(const s of [-1,1])add("D",63-(1<<i),s,true);for(const m of masks)add("E",63-m,0,true);for(const m of [55,47,31])add("Z",m,0,true);
 req(rows.length===48&&rows.filter(x=>x.type==="E").every(x=>x.read!==undefined),"row table");
 const bit=(a,i)=>(a.mask>>i)&1, kind=(a,i)=>bit(a,i)?(a.type==="Z"&&i<3?"T":"M"):"O";
 const mod=x=>((x%3)+3)%3;
 function checkRows(mutant=false){
 let all=0,zero=0,allowed=0,marked=0,labelCases=0,ordinary=0,mixed=0,types={},bad=null;
 for(const a of rows)for(const b of rows)for(const c of rows){all++;const rs=[a,b,c];if(mod(a.s+b.s+c.s))continue;zero++;if(rs.reduce((k,x)=>k+bit(x,5),0)===2)continue;
 const ks=Array.from({length:5},(_,i)=>rs.map(x=>kind(x,i)).join(""));if(ks.some(k=>base.counts[k]===0))continue;allowed++;
 const m=rs.filter(x=>x.marked).length,ty=rs.map(x=>x.type).sort().join(""),diag=rs.every(x=>x.id===a.id);types[ty]=(types[ty]??0)+1;
 if(m===2)bad??={kind:"two marked input",rs};
 if(m===0){ordinary++;if(!diag&&!["ABC","ACC","BCC"].includes(ty))bad??={kind:"ordinary types",rs};if(new Set(rs.map(x=>x.type)).size===1&&!diag)bad??={kind:"ordinary equal types unequal signed rows",rs};}
 else if(m===3){marked++;if(!diag&&!["DDZ","EEZ"].includes(ty))bad??={kind:"marked types",rs};
 const init=rs.map(x=>x.type==="D"?x.s:0);let opts=[init];
 for(let i=0;i<5;i++){if(!rs.some(x=>x.read===i))continue;const next=new Map();for(const prev of opts)for(const ss of base.signs[ks[i]]){const v=prev.map((x,j)=>rs[j].read===i?(mutant&&j===0?-ss[j]:ss[j]):x);next.set(JSON.stringify(v),v);}opts=[...next.values()];}
 for(const v of opts){labelCases++;if(mod(v.reduce((x,y)=>x+y,0)))bad??={kind:"label nonzero",rs,v};if(v.every(x=>x===v[0])&&!diag)bad??={kind:"equal labels unequal rows",rs,v};}
 }else mixed++;
 }
 return {all,zero,allowed,marked,ordinary,mixed,labelCases,types,bad};
 }
 const row=checkRows();req(row.bad===null,"row contract");const badRow=checkRows(true);req(badRow.bad!==null,"reader mutation");
 return {alphabet:{n:base.n,counts:base.counts,bad_count:base.bad_count},row,controls:[...controls,{first:badRow.bad}],scope:"exact ordered source-alphabet and signed-row interface, including repeated points; not full capacity theorem"};
}
const fs=require('node:fs'),crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source SHA256');
console.log(JSON.stringify(audit(JSON.parse(raw),labels),null,2));
