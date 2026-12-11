'use strict';
// Original independent verifier. Source: Lu Appendix B; FunSearch 512-cap, fetched separately.
function certify(raw, fault="none") {
 const req=(p,m)=>{if(!p)throw Error(m)};
 const enc=v=>v.reduceRight((a,b)=>3*a+b,0);
 const third=(a,b,n)=>{let z=0,q=1;for(let j=0;j<n;j++,q*=3){z+=q*((6-a%3-b%3)%3);a=Math.floor(a/3);b=Math.floor(b/3)}return z};
 const pts=raw.trim().split(/\r?\n/).map(JSON.parse);
 req(pts.length===512&&pts.every(v=>v.length===8&&v.every(x=>Number.isInteger(x)&&x>=0&&x<3)),"source shape");
 const cap=new Set(pts.map(enc));req(cap.size===512,"source duplicates");
 let pairs=0;
 for(const a of cap)for(const b of cap)if(a<b){req(!cap.has(third(a,b,8)),"source cap violation");pairs++}
 const fibers=new Map();
 for(const v of pts){const j=enc(v.slice(1));if(!fibers.has(j))fibers.set(j,[]);fibers.get(j).push(v[0]);}
 const T=[...fibers].filter(([_,f])=>f.length===2).map(([j,f])=>{req(f.includes(1)&&f.includes(2),"bad double fiber");return j});
 req(T.length===160&&fibers.size===352&&[...fibers.values()].every(f=>f.length===2||f.length===1&&f[0]===0),"reflection pattern");
 // Small coordinate parameters from Lu Appendix B, not a distributed input table.
 const E=[9,18,81,162],C=[247,494,733,973,975,980,1222,1466,1706,1946,1948,1950],P=[4,972,1952],N=[8,976,1944];
 const M=[...T,...E,...C,...P,...N],bad=new Set();
 for(const a of T)for(const b of T)bad.add(third(a,b,7));
 const U=Array.from({length:3**7},(_,i)=>i).filter(x=>!bad.has(x));
 if(fault==="exclusion")U[0]=M[0];
 req(new Set(M).size===182&&new Set(U).size===200,"alphabet cardinality");
 const us=new Set(U);let cross=0;
 for(const a of M)for(const b of M){req(!us.has(third(a,b,7)),"cross alphabet exclusion");cross++}
 function graph(A){
  const S=new Set(A),lines=[],adj=new Map(A.map(a=>[a,[]]));
  for(const a of S)for(const b of S)if(a<b){const c=third(a,b,7);if(b<c&&S.has(c)){const e=[a,b,c];lines.push(e);for(const x of e)adj.get(x).push(e);}}
  return {lines,adj,isolated:A.filter(x=>!adj.get(x).length),active:A.filter(x=>adj.get(x).length)};
 }
 function solve(A,zeros,anchors=[]){
  const G=graph(A),z=new Set(zeros),color=new Map(zeros.map(x=>[x,0])),links=new Map(A.filter(x=>!z.has(x)).map(x=>[x,[]]));
  req(zeros.every(x=>A.includes(x)),"zero outside alphabet");
  for(const e of G.lines){const u=e.filter(x=>!z.has(x));req(u.length!==1,"line with two zero colors");
   if(u.length>1){const factor=u.length===2?-1:1;for(const y of u.slice(1)){links.get(u[0]).push([y,factor]);links.get(y).push([u[0],factor]);}}
  }
  function walk(root,s){let queue=[[root,s]];for(let i=0;i<queue.length;i++){const [v,c]=queue[i];if(color.has(v)){req(color.get(v)===c,"inconsistent sign assignment");continue;}color.set(v,c);for(const [w,f] of links.get(v))queue.push([w,f*c]);}}
  for(const [v,s] of anchors)walk(v,s);
  for(const v of [...links.keys()].sort((a,b)=>a-b))if(!color.has(v))walk(v,1);
  if(fault==="color"&&A.length===136){const e=G.lines[0];color.set(e.find(x=>color.get(x)!==0),0);}
  req(G.lines.every(e=>e.reduce((a,x)=>a+color.get(x),0)%3===0),"color not zero-sum preserving");
  return {G,color,by:s=>A.filter(x=>color.get(x)===s)};
 }
 const UG=graph(U),U0=UG.active.filter(x=>UG.adj.get(x).length===10),uc=solve(UG.active,U0);
 req(UG.isolated.length===64&&[-1,0,1].map(s=>uc.by(s).length).join()==="64,8,64","ordinary counts");
 req(uc.G.lines.every(e=>new Set(e.map(x=>uc.color.get(x))).size===3),"ordinary fiber contains proper line");
 const mc=solve(M,[...E,...C],[...P.map(x=>[x,1]),...N.map(x=>[x,-1])]);
 req([-1,0,1].map(s=>mc.by(s).length).join()==="83,16,83","marked counts");
 const zg=graph(mc.by(0));
 req(zg.isolated.length===4&&zg.active.length===12&&E.every(x=>zg.isolated.includes(x))&&C.every(x=>zg.active.includes(x)),"zero isolation");
 const lin=x=>(Math.floor(x/3)%3+Math.floor(x/729)%3)%3;
 const proj=fault==="projection"?x=>0:lin;
 const zcounts=[0,1,2].map(s=>C.filter(x=>proj(x)===s).length);
 req(zcounts.join()==="4,4,4"&&zg.lines.every(e=>new Set(e.map(proj)).size===3&&e.reduce((a,x)=>a+proj(x),0)%3===0),"zero projection");
 const sides=[];
 for(const s of [-1,1]){
  const F=mc.by(s),G=graph(F),ids=s===1?[4,1952,972]:[8,976,1944];
  const cc=solve(G.active,[ids[1]],[[ids[0],-1],[ids[2],1]]);
  req(G.isolated.length===24&&[-1,0,1].map(t=>cc.by(t).length).join()==="29,1,29","signed parent counts");
  const stars=[];
  for(const t of [-1,1]){
   const S=graph(cc.by(t)),centers=S.active.filter(v=>S.adj.get(v).length===11);
   req(S.isolated.length===6&&S.active.length===23&&S.lines.length===11&&centers.length===1,"star size");
   const center=centers[0],leaves=S.active.filter(v=>v!==center);
   req(S.lines.every(e=>e.includes(center))&&leaves.every(x=>S.adj.get(x).length===1),"star arms not disjoint");
   const sc=new Map([[center,0]]);
   for(const e of S.lines){let arm=e.filter(x=>x!==center).sort((a,b)=>a-b);sc.set(arm[0],-1);sc.set(arm[1],1)}
   if(fault==="star"&&s===-1&&t===-1)sc.set(leaves[0],0);
   req(sc.size===23&&[-1,0,1].map(k=>[...sc.values()].filter(x=>x===k).length).join()==="11,1,11"&&S.lines.every(e=>new Set(e.map(x=>sc.get(x))).size===3),"star color");
   stars.push({color:t,isolated:S.isolated.length,active:S.active.length,lines:S.lines.length,center});
  }
  sides.push({color:s,isolated:G.isolated.length,active:G.active.length,lines:G.lines.length,fibers:[29,1,29],stars});
 }
 return {sourcePoints:cap.size,sourcePairChecks:pairs,projectionFibers:fibers.size,doubleFibers:T.length,crossAlphabetChecks:cross,ordinary:{size:U.length,lines:UG.lines.length,isolated:UG.isolated.length,activeFibers:[64,8,64]},marked:{size:M.length,lines:mc.G.lines.length,fibers:[83,16,83],zero:{isolated:zg.isolated.length,active:zg.active.length,lines:zg.lines.length,projectionFibers:zcounts},sides}};
}
if(require.main===module){const fs=require('node:fs'),crypto=require('node:crypto');const raw=fs.readFileSync(process.argv[2]);const sha=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');if(sha!=='c3223715044c50da299e9fd68ef2324bdf3784d5')throw Error('pinned source mismatch');console.log(JSON.stringify(certify(raw.toString('utf8')),null,2));}
module.exports={certify};
