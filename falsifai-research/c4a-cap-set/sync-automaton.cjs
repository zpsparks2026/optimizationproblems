"use strict";
function audit(C) {
 const R=C.gadgets.A.rows, N=C.n, L=N-2, bit=(r,k)=>(r>>k)&1, s=r=>bit(r,0), t=r=>1-bit(r,1), score=r=>2-s(r)-t(r), pack=a=>a[0]+2*a[1]+4*a[2], pop=v=>bit(v,0)+bit(v,1)+bit(v,2), same=a=>a[0]===a[1]&&a[1]===a[2], assert=(p,m)=>{if(!p)throw Error(m)};
 const edges=Array.from({length:8},()=>Array.from({length:8},()=>[]));let triples=0,compatible=0;
 for(const a of R)for(const b of R)for(const c of R){
  triples++;let r=[a,b,c];if([2,3,4,5,6,7].some(j=>r.reduce((x,y)=>x+bit(y,j),0)===2))continue;
  compatible++;edges[pack(r.map(s))][pack(r.map(t))].push(r);
 }
 const reach=edges.map((e,i)=>e.map((v,j)=>v.length>0||i===j));
 for(let k=0;k<8;k++)for(let i=0;i<8;i++)for(let j=0;j<8;j++)reach[i][j] ||= reach[i][k]&&reach[k][j];
 const scc=[];for(let i=0;i<8;i++)if(!scc.some(a=>a.includes(i)))scc.push(Array.from({length:8},(_,j)=>j).filter(j=>reach[i][j]&&reach[j][i]));
 const live=new Set(), cyclic=Array.from({length:8},()=>Array(8).fill(false));let cycleEdges=0,nonuniformEdges=0;
 for(let i=0;i<8;i++)for(let j=0;j<8;j++)if(reach[j][i]&&edges[i][j].length){
  cyclic[i][j]=true;cycleEdges++;let uniform=pop(i)===0||pop(i)===3;
  for(const r of edges[i][j]){if(uniform){assert(same(r),"nonidentical uniform cycle");assert(pop(j)===0||pop(j)===3,"uniform crosses");}
  else{assert(pop(i)===pop(j),"mixed cycle changes state");assert(!same(r),"mixed triple identical");r.forEach(v=>live.add(v));nonuniformEdges++;}}
 }
 const ty=r=>[s(r),t(r),[2,3,5,6,7].reduce((v,k)=>v+bit(r,k),0),1-bit(r,4),1-bit(r,4)],cmp=(a,b)=>{for(let i=0;i<a.length;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;};
 const types=[...new Map([...live].map(r=>[ty(r).join(","),ty(r)])).values()].sort(cmp),heads=[];
 for(const a of types)for(const b of types)if(a[1]===b[0])heads.push([...a,...b].join(","));
 const head=(r,v)=>heads.indexOf([...ty(r),...ty(v)].join(","));
 assert(heads.length===C.upper.length&&heads.length===C.lower.length,"head dimensions");
 // Suffix DP. For given port states, the three individual score increments depend only on ports, not row identities.
 // Store predecessor and one concrete row triple per state pair for reconstruction.
 const W=2*L+1, encode=(v,a,b,c)=>(((v*W+a)*W+b)*W+c),decode=k=>{let c=k%W;k=(k-c)/W;let b=k%W;k=(k-b)/W;let a=k%W;return [(k-a)/W,a,b,c];};
 const layers=new Map();let dpStates=0;
 for(let start=1;start<7;start++){if(pop(start)===3)continue;let seq=[new Map([[encode(start,0,0,0),null]])];
  for(let h=0;h<L;h++){let next=new Map();for(const key of seq[h].keys()){
   let [i,a,b,c]=decode(key);
   for(let j=1;j<7;j++)if(cyclic[i][j]){
    let r=edges[i][j][0],z=encode(j,a+score(r[0]),b+score(r[1]),c+score(r[2]));
    if(!next.has(z))next.set(z,{prev:key,rows:r});
   }
  }seq.push(next);dpStates+=next.size;}
  layers.set(start,seq);
 }
 // Unique head-state/interval combinations: exact existential test, not a bound via total score.
 const headCases=new Map();
 for(let i=1;i<7;i++)for(let j=1;j<7;j++)if(cyclic[i][j])for(let k=1;k<7;k++)if(cyclic[j][k])
  for(const r of edges[i][j])for(const v of edges[j][k]){
   const h=r.map((a,x)=>head(a,v[x]));assert(h.every(x=>x>=0),"live head");
   const key=[i,k,...h].join(",");
   if(!headCases.has(key))headCases.set(key,{i,k,h,r,v});
  }
 let accepted=0,checks=0,neg=null,nearest=null;
 for(const H of headCases.values()){
  let seq=layers.get(H.k);
  for(const key of seq[L].keys()){
   const [i,...a]=decode(key);if(i!==H.i)continue;checks++;
   let violations=a.map((x,j)=>Math.max(C.lower[H.h[j]]-x, x-C.upper[H.h[j]],0));
   let gap=violations.reduce((x,y)=>x+y,0);
   if(gap===0)accepted++;
   if(nearest===null||gap<nearest.gap){
    let k=key,suffix=[];for(let d=L;d>0;d--){const p=seq[d].get(k);suffix.push(p.rows);k=p.prev;}suffix.reverse();
    nearest={gap,portState:pop(H.i),heads:H.h,scores:a,violations,walks:[0,1,2].map(j=>[H.r[j],H.v[j],...suffix.map(x=>x[j])])};
   }
  }
 }
 assert(accepted===0,"synchronizer counterexample");assert(nearest&&nearest.gap>0,"missing mutation witness");
 const A=nearest.walks;for(let h=0;h<N;h++){const rr=A.map(a=>a[h]);assert(rr.every((r,j)=>t(r)===s(A[j][(h+1)%N])),"negative closure");assert([2,3,4,5,6,7].every(j=>rr.reduce((v,r)=>v+bit(r,j),0)!==2),"negative compatibility");}
 assert(A.some(a=>a.some((r,i)=>r!==A[0][i])),"negative identical");
 const exactScores=A.map(a=>a.slice(2).reduce((v,r)=>v+score(r),0));assert(exactScores.every((s,j)=>s===nearest.scores[j]),"negative scores");
 // Expand only the violated endpoint windows enough to admit this explicit bad triple.
 let lo=C.lower.slice(),hi=C.upper.slice();for(let j=0;j<3;j++){let h=nearest.heads[j],a=exactScores[j];lo[h]=Math.min(lo[h],a);hi[h]=Math.max(hi[h],a);}
 assert(exactScores.every((a,j)=>lo[nearest.heads[j]]<=a&&a<=hi[nearest.heads[j]]),"mutation failed");
 const edits=lo.map((a,j)=>({head:j,old:[C.lower[j],C.upper[j]],new:[a,hi[j]]})).filter(x=>x.old.some((a,i)=>a!==x.new[i]));
 nearest.walkRowIndices=nearest.walks.map(w=>w.map(r=>R.indexOf(r))); delete nearest.walks;
 return {sourceBlob:"1d9d4ff8c875a97d1369a4a84d3115ce37a845ab",method:"full ordered triple transition graph, SCC closure, direct individual suffix-score reachability; no aggregate score bound or coefficient replay",triples,compatible,scc,cycleEdges,nonuniformEdges,liveRows:live.size,headTypes:heads.length,headCases:headCases.size,dpStates,closedSuffixWindowChecks:checks,admissibleNonidenticalTriples:accepted,nearestCounterexample:nearest,negativeControlWindowEdits:edits};
}
if(require.main===module){const fs=require("fs"),crypto=require("crypto"),raw=fs.readFileSync(process.argv[2]);const hash=crypto.createHash("sha1").update(Buffer.from("blob "+raw.length+"\0")).update(raw).digest("hex");if(hash!=="1d9d4ff8c875a97d1369a4a84d3115ce37a845ab")throw Error("pinned input mismatch");console.log(JSON.stringify(audit(JSON.parse(raw)),null,2));}
module.exports=audit;
