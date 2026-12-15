'use strict';
function audit(source){
 const requireOK=(x,m)=>{if(!x)throw Error(m)};
 const masks=source.match(/def outgoing\s*:\s*Array ℕ\s*:=\s*#\[([\s\S]*?)\]/)[1].match(/\d+/g).map(Number);
 requireOK(masks.length===200,"table length");
 const widths=[1,2,2,1,1],shifts=[0,1,3,5,6],rad=[1,2,10,50,100],bases=[0,1,4,7,8],dims=[0,1,1,1,2],local=[[[0],[0,1]],[[0],[0,1],[0,2],[0,3],[0,1,2,3]]];
 const decode=p=>rad.map((r,i)=>Math.floor(p/r)%(widths[i]===1?2:5));
 const edges=Array.from({length:200},()=>new Set()),changes=Array.from({length:200},()=>new Set());let edgeCount=0;
 for(let p=0;p<200;p++){
  const d=decode(p);let seen=0;
  for(let i=0;i<5;i++)for(let j=0;j<local[widths[i]-1].length;j++){
   let lo=local[widths[i]-1][d[i]],hi=local[widths[i]-1][j];
   if(hi.length!==2*lo.length||!lo.every(v=>hi.includes(v)))continue;
   let bit=bases[i]+(d[i]===0?j-1:0);
   if((masks[p]>>bit)&1){edges[p].add(p+rad[i]*(j-d[i]));changes[p].add(i);seen|=1<<bit;edgeCount++}
  }
  requireOK(seen===masks[p],"invalid edge mask");requireOK(edges[p].size<=2&&changes[p].size<=1,"outgoing condition");
 }
 requireOK(edgeCount===114,"edge count");
 const powers=Array.from({length:128},(_,i)=>1n<<BigInt(i));
 const blockCode=(mask,w)=>{let k=local[w-1].findIndex(a=>a.reduce((m,v)=>m|(1<<v),0)===mask);requireOK(k>=0,"invalid local subspace");return k};
 const cache=new Map();let profileChecks=0;
 function profile(key,vs){
  if(cache.has(key))return cache.get(key);
  let p=0;
  for(let i=0;i<5;i++){let s=shifts[i],w=widths[i],mask=0;for(let v of vs)if((v&((1<<s)-1))===0)mask|=1<<((v>>s)&((1<<w)-1));p+=rad[i]*blockCode(mask,w)}
  // Independent first-pivot elimination, then span of the local pivot vectors.
  let basis=Array(7).fill(0);
  for(let v of vs){let x=v;for(let j=0;j<7&&x;j++)if((x>>j)&1){if(basis[j])x^=basis[j];else{basis[j]=x;break}}}
  let q=0;
  for(let i=0;i<5;i++){let s=shifts[i],w=widths[i],a=[0];for(let j=s;j<s+w;j++)if(basis[j])a=a.concat(a.map(v=>v^((basis[j]>>s)&((1<<w)-1))));q+=rad[i]*blockCode(a.reduce((m,v)=>m|(1<<v),0),w)}
  requireOK(p===q,"profile methods disagree");profileChecks++;
  cache.set(key,p);return p;
 }
 const keyOf=vs=>vs.reduce((m,v)=>m|powers[v],0n);
 const extend=(vs,v)=>vs.concat(vs.map(x=>x^v));
 let spaces=[{key:1n,vs:[0]}],summary=[],badWitness=null,mutationWitness=null;
 for(let r=0;r<=2;r++){
  let next=new Map(),counts={rank:r,spaces:spaces.length,vertices:0,unorderedPairs:0,selectedArcs:0,cycleIntersectionTests:0,cycles:0};
  for(let {key,vs} of spaces){
   let cosets=[],index=new Int16Array(128).fill(-1);for(let v of vs)index[v]=0;
   for(let v=1;v<128;v++)if(index[v]<0){let j=cosets.length+1,a=vs.map(x=>x^v);for(let x of a)index[x]=j;let bits=keyOf(a),full=key|bits,all=vs.concat(a),p=profile(full,all);cosets.push({rep:v,vs:a,bits,p});if(r<2)next.set(full,{key:full,vs:all})}
   const n=cosets.length,out=Array(n).fill(0n),inc=Array(n).fill(0n),allOut=Array(n).fill(0n);
   counts.vertices+=n;
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    counts.unorderedPairs++;const a=cosets[i],b=cosets[j],c=cosets[index[a.rep^b.rep]-1],full=key|a.bits|b.bits|c.bits;
    let q=profile(full,vs.concat(a.vs,b.vs,c.vs));
    if(edges[a.p].has(q)){out[i]|=powers[j];inc[j]|=powers[i];counts.selectedArcs++}
    if(edges[b.p].has(q)){out[j]|=powers[i];inc[i]|=powers[j];counts.selectedArcs++}
    if(r===0){allOut[i]|=powers[j];allOut[j]|=powers[i]}
   }
   for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(out[i]&powers[j]){counts.cycleIntersectionTests++;let hit=out[j]&inc[i];if(hit){counts.cycles++;badWitness={K:vs,a:cosets[i].rep,b:cosets[j].rep,c:cosets.find((_,k)=>hit&powers[k]).rep}}}
   if(r===0){for(let i=0;i<n&&!mutationWitness;i++)for(let j=0;j<n&&!mutationWitness;j++)if(allOut[i]&powers[j]){let hit=allOut[j]&allOut[i];if(hit)mutationWitness={K:vs,a:cosets[i].rep,b:cosets[j].rep,c:cosets.find((_,k)=>hit&powers[k]).rep}}}
  }
  summary.push(counts);spaces=[...next.values()];
 }
 requireOK(JSON.stringify(summary.map(x=>x.spaces))==="[1,127,2667]","space coverage");
 requireOK(summary.every(x=>x.cycles===0),"source cyclic witness "+JSON.stringify(badWitness));
 requireOK(!!mutationWitness,"all-extensions control missed");
 // Every outgoing edge changes one local dimension. The common-quotient
 // three-difference obstruction needs at most two nonzero lines.
 let quotientCases=0;
 for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let c=1;c<=3;c++){if(new Set([a,b,c]).size<=2){quotientCases++;requireOK((a^b^c)!==0,"two-line zero sum")}}
 requireOK((1^2^3)===0,"three-line control");
 return {edgeCount,profileChecks,summary,quotientCases,controls:{allExtensionsCycle:mutationWitness,threeLineZeroSum:[1,2,3]},sourceCycle:badWitness};
}
const fs=require('node:fs');
console.log(JSON.stringify(audit(fs.readFileSync(process.argv[2],'utf8')),null,2));
