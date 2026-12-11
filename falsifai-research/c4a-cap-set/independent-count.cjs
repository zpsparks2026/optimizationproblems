"use strict";
// Original independent checker. Inputs retrieved by user from pinned sources, not bundled.
function independentCount(C, previous){
 const R=C.gadgets.A.rows,N=C.n,E=C.te,b=(r,j)=>Math.floor(r/2**j)%2, s=r=>b(r,0),t=r=>1-b(r,1),m=r=>[2,3,5,6,7].reduce((z,j)=>z+b(r,j),0),sc=r=>2-b(r,4), e=r=>2-s(r)-t(r);
 const assert=(p,msg)=>{if(!p)throw Error(msg)};
 const live=new Set(), T=[[],[],[]];let checked=0; 
 for(let i=0;i<R.length;i++)for(let j=i;j<R.length;j++)for(let k=j;k<R.length;k++){
  let a=[R[i],R[j],R[k]],w=Array.from({length:8},(_,p)=>a.reduce((v,r)=>v+b(r,p),0));checked++;
  if(i===k)continue;assert(w.includes(2),"row witness");if(w.slice(2).includes(2))continue;
  let u=w[0],v=3-w[1];assert(u===2||v===1,"port witness");
  if(u===v&&(u===1||u===2)){a.forEach(r=>live.add(r));for(let p of [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]])T[u].push(p.map(i=>a[i]));}
 }
 for(let u of [1,2])T[u]=[...new Map(T[u].map(a=>[a.join(","),a])).values()];
 const ty=r=>[s(r),t(r),m(r),1-b(r,4),1-b(r,4)],sort=(a,b)=>{for(let i=0;i<a.length;i++){if(a[i]!==b[i])return a[i]-b[i]}return 0},types=[...new Map([...live].map(r=>[ty(r).join(","),ty(r)])).values()].sort(sort);
 const heads=[];for(let a of types)for(let b of types)if(a[1]===b[0])heads.push([...a,...b].join(","));
 const h=(r,v)=>heads.indexOf([...ty(r),...ty(v)].join(","));
 assert(heads.length===C.upper.length&&heads.length===C.lower.length,"head length");
 let maxU=-Infinity,minL=Infinity,headSets=[new Set(),new Set(),new Set()];
 for(let u of [1,2])for(let a of T[u])for(let v of T[u])if(a.every((r,i)=>t(r)===s(v[i]))){let hh=a.map((r,i)=>h(r,v[i]));assert(hh.every(x=>x>=0),"head");headSets[u].add(hh.slice().sort((a,b)=>a-b).join(","));let val=hh.reduce((z,k)=>z+(u===1?C.upper[k]:C.lower[k]),0);if(u===1)maxU=Math.max(maxU,val);else minL=Math.min(minL,val)}
 assert(maxU<4*(N-2)&&minL>2*(N-2),"head margins");
 // Independent all-minus-live count. Suffix polynomial in x = marked count, u = number of source 1 ports.
 // Calculate the entire transfer polynomial for each start and embedded colour. No running scores or blocking sentinel.
 const L=N-2, stride=L+1, add=(M,k,v)=>M.set(k,(M.get(k)||0n)+v);
 function product(onlyLive,emb,start){
  let dp=[new Map(),new Map()];dp[start].set(0,1n);
  for(let j=2;j<N;j++){
   const q=[new Map(),new Map()];
   for(let p of [0,1]){
    let transitions=new Map();
    for(let r of R){if(s(r)!==p||(onlyLive&&!live.has(r))||(j===E&&b(r,5)!==emb))continue;let k=m(r)-(j===E?emb:0),code=t(r)*10+k;add(transitions,code,BigInt(sc(r)))}
    for(let [code,w] of transitions){let dst=Math.floor(code/10),k=code%10,shift=k*stride+p;for(let [key,value] of dp[p])add(q[dst],key+shift,w*value);}
   }dp=q;
  }return dp;
 }
 const all={},liv={};for(let j of [0,1])for(let c of [0,1]){all[j+","+c]=product(false,c,j);liv[j+","+c]=product(true,c,j)}
 const mk=()=>Array.from({length:2},()=>Array.from({length:2},()=>Array(5*N).fill(0n))),good=mk(),unrestricted=mk(),removed=mk(),badScalar=mk(),noWindows=mk();
 let parityChecks=0,negativeDifference=false,invalidHeadRows=0;
 for(let r of R)for(let v of R){if(t(r)!==s(v))continue;const j=t(v),end=s(r),a=1-b(r,4),k0=m(r)+m(v),mult=BigInt(sc(v)),isLive=live.has(r)&&live.has(v),head=isLive?h(r,v):-1;if(!isLive)invalidHeadRows++;
  for(let c of [0,1]){
   const A=all[j+","+c][end],B=liv[j+","+c][end];
   for(let [key,x] of A){let k=Math.floor(key/stride),q=key%stride,idx=k+k0,score=2*L-2*q+j-end;
     assert(score>=0&&score<=2*L,"score range");assert((score-j+end)%2===0,"score parity");parityChecks++;
     const liveWeight=B.get(key)||0n;assert(liveWeight<=x,"subtraction nonnegative");
     const reject=isLive&&(score<C.lower[head]||score>C.upper[head])?liveWeight:0n;
     unrestricted[a][c][idx]+=x*mult;removed[a][c][idx]+=reject*mult;good[a][c][idx]+=(x-reject)*mult;badScalar[a][c][idx]+=(x-reject)*mult*BigInt(sc(r));noWindows[a][c][idx]+=x*mult;
   }
  }
 }
 let compared=0, mismatches=0,nonzero=0,wrongScalar=0,wrongWindow=0,removedMass=0n;
 for(let a of [0,1])for(let c of [0,1])for(let k=0;k<5*N;k++){
  compared++;let v=good[a][c][k];if(v!==BigInt(previous[a][c][k]))mismatches++;
  assert(v+removed[a][c][k]===unrestricted[a][c][k],"partition");if(v>0n)nonzero++;if(badScalar[a][c][k]!==v)wrongScalar++;if(noWindows[a][c][k]!==v)wrongWindow++;removedMass+=removed[a][c][k];
 }
 assert(mismatches===0,"histogram mismatch");assert(wrongScalar>0&&wrongWindow>0,"negative controls not detected");
 return {method:"all unrestricted paths minus rejected all-live paths; transfer polynomial in marked count and source occupancy; endpoint telescoping",unorderedTriples:checked,stateTriples:[T[1].length,T[2].length],live:live.size,headTypes:heads.length,headTriples:[headSets[1].size,headSets[2].size],maxU,minL,scoreParityChecks:parityChecks,headPairsWithBlocking:invalidHeadRows,coefficientsCompared:compared,mismatches,nonzero,negativeControls:{deletedScalarIncorrectlyWeighted:wrongScalar,scoreWindowsRemoved:wrongWindow},removedMass:removedMass.toString(),coefficientTotals:good.map(row=>row.map(x=>x.reduce((a,b)=>a+b,0n).toString())),coefficients:good.map(row=>row.map(x=>x.map(String)))};
}
if(require.main===module){const fs=require("fs");const c=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));const p=JSON.parse(fs.readFileSync(process.argv[3],"utf8"));console.log(JSON.stringify(independentCount(c,p.results.histogram.coefficients),null,2));}
module.exports=independentCount;
