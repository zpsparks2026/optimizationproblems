'use strict';
function run(){
 const D=10000n, cuts=[-10000,-9950,-9900,-9700,-9500,-9000,-8700,-8624,-5000,-4900,0,4000,5000],E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],edge=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),ck=(v,s)=>{if(!v)throw Error(s)};
 function perms(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p]))}
 const vertexPerms=perms([0,1,2,3]),G=vertexPerms.map(p=>E.map(([a,b])=>edge(p[a],p[b])));
 ck(new Set(G.map(x=>x.join(','))).size===24,'faithful group');
 const slots=[];function add(l,h,s){const flags=cuts.map(t=>+(s<=2*t)).join(''),c=s<=-17400?2:s<=-17248?1:0,last=slots.at(-1);if(last&&last.flags===flags&&last.h>=l)last.h=h;else slots.push({l,h,flags,c})}
 for(let i=0;i<cuts.length;i++){add(cuts[i],cuts[i],2*cuts[i]);if(i+1<cuts.length)add(cuts[i],cuts[i+1],cuts[i]+cuts[i+1])}
 const S=slots.length,groups=[0,1,2].map(c=>slots.flatMap((s,i)=>s.c===c?[i]:[]));
 function graph(v){let deg=[0,0,0,0],strong=[0,0,0,0];for(let i=0;i<6;i++)if(v[i])for(let k of E[i]){deg[k]++;strong[k]+=+(v[i]===2)}if(deg.some((d,i)=>d>2||(strong[i]&&d>1))||v.filter(Boolean).length>=4)return false;return ![[0,1,3],[0,2,4],[1,2,5],[3,4,5]].some(t=>t.every(i=>v[i]))}
 let patterns=[];for(let n=0;n<729;n++){const v=E.map((_,k)=>Math.floor(n/3**k)%3);if(graph(v))patterns.push(v)}ck(patterns.length===49,'graph');
 const sq=x=>x*x, outside=(a,b,c,sgn)=>{a=BigInt(a);b=BigInt(b);c=BigInt(c);let s=c*D-a*b;return (sgn>0?s>0n:s<0n)&&sq(s)>(sq(D)-sq(a))*(sq(D)-sq(b))};
 function tri(x,y,z){const a=slots[x],b=slots[y],c=slots[z];if(a.l>b.h&&outside(a.l,b.h,c.l,1))return false;if(b.l>a.h&&outside(a.h,b.l,c.l,1))return false;if(a.l+b.l>0&&outside(a.l,b.l,c.h,-1))return false;if(a.h+b.h<0&&outside(a.h,b.h,c.h,-1))return false;return true}
 const T=Array.from({length:S},(_,i)=>Array.from({length:S},(_,j)=>Array.from({length:S},(_,k)=>tri(i,j,k))));
 const key=v=>v.reduce((s,i)=>s*S+i,0),act=(v,g)=>g.map(i=>v[i]),fixed=Array(24).fill(0),seen=new Set(),reps=new Map(),hist={};let raw=0,accepted=0,comparisons=0;
 for(let p of patterns){let row=[];function visit(i){if(i===6){accepted++;const k=key(row);ck(!seen.has(k),'duplicate');seen.add(k);let o=new Set(),m=Infinity;for(let j=0;j<24;j++){let t=key(act(row,G[j]));m=Math.min(m,t);o.add(t);fixed[j]+=+(k===t);comparisons++}if(!reps.has(m))reps.set(m,o);return}for(let a of groups[p[i]]){row[i]=a;if(i===3&&!T[row[0]][row[1]][a])continue;if(i===4&&!T[row[0]][row[2]][a])continue;if(i===5&&(!T[row[1]][row[2]][a]||!T[row[3]][row[4]][a]))continue;visit(i+1)}}raw+=p.reduce((n,c)=>n*groups[c].length,1);visit(0)}
 let cover=0;for(let [m,o] of reps){for(let k of o)ck(seen.has(k),'orbit escapes admissible domain');hist[o.size]=(hist[o.size]||0)+1;cover+=o.size}
 ck(cover===accepted&&accepted===90409&&raw===294625,'baseline/partition mismatch');let burnside=fixed.reduce((a,b)=>a+b,0)/24;ck(burnside===reps.size,'Burnside mismatch');
 // Negative control: arbitrary edge transposition is not a vertex permutation.
 const invalid=[1,0,2,3,4,5];ck(!G.some(g=>g.join(',')===invalid.join(',')),'nonvertex symmetry accepted');
 const records=[...reps].map(([k,o])=>{let v=Array(6);for(let i=5;i>=0;i--){v[i]=k%S;k=Math.floor(k/S)}return {v,size:o.size}}); return {records,slotCount:S,graphPatterns:patterns.length,raw,accepted,orbits:reps.size,orbitSizeHistogram:hist,fixed,burnside,exactActionComparisons:comparisons,covered:cover,within4096:reps.size<=4096,nonvertexPermutationRejected:true,slots};
}
if(typeof require!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
module.exports={run};