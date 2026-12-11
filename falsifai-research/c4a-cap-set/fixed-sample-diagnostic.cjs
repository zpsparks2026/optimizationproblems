'use strict';
// Diagnostic only, NOT the source flag law or proof of capacity.
function diagnostic(){
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  // Surrogate map for enumeration testing ONLY; no source map or recovery assertion.
  const mod=x=>((x%3)+3)%3;
  const chi=(w,f)=>{const z=w.filter(x=>x===0).length,s=mod(w.reduce((a,b)=>a+b,0));return z===0?(mod(s+f)===1?null:0):z===1?1+((s+f)%2):null};
  const signed=(w,mask)=>w.map((x,i)=>mask[i]?mod(-x):x);
  const cart=(xs,fn,pre=[])=>{if(xs.length===0)return fn(pre);for(const a of xs[0])cart(xs.slice(1),fn,pre.concat([a]))};
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  function graph(ray,D,full=false){
    let leaf=0,nodes=[],roots=[];
    const fresh=k=>Array.from({length:k},()=>({leaf:leaf++}));
    for(const [b,u,v] of ray){
      let p={seed:true};
      for(let t=0;t<D;t++){
        const bottom=nodes.length;nodes.push({layer:0,ins:fresh(b),b});
        const main=nodes.length;nodes.push({layer:t+1,ins:[{node:bottom},p,...fresh(b-2)],b});
        p={node:main};
      }
      roots.push(p.node);
    }
    const domains=Array.from({length:leaf},(_,i)=>i===0?[[0,3],[1,2]]:i===leaf-1?[[1,2],[2,5]]:[[1,2]]);
    const samples=nodes.map(({b})=>{
      let masks=full?Array.from({length:2**b},(_,m)=>Array.from({length:b},(_,i)=>(m>>i)&1)):[Array(b).fill(0),Array(b).fill(1),Array.from({length:b},(_,i)=>i%2)];
      return masks.flatMap(m=>[0,1].map(f=>({m,f})));
    });
    return {nodes,roots,domains,samples,leaf};
  }
  const configs=[{ray:[[3,1,1]],D:2,full:true},{ray:[[144,138,135]],D:2,full:false},{ray:[[182,6,3]],D:2,full:false},{ray:[[144,138,135],[182,6,3]],D:1,full:false}];
  let comparisons=0,successfulPairs=0,translationChecks=0,controls=0,originalPairs=0,caseResults=[];
  for(const c of configs){
    const G=graph(c.ray,c.D,c.full);
    // Direct physical-word × raw-sample enumeration, without projected atoms.
    const raw=new Map();let sampleTotal=0,first=null;
    const allWords=[];cart(G.domains,w=>allWords.push({w:w.map(x=>x[0]),weight:w.reduce((a,b)=>a*BigInt(b[1]),1n)}));
    cart(G.samples.map(a=>a.map((_,i)=>i)),s=>{
      sampleTotal++;
      for(const {w,weight} of allWords){
        const out=[],sum=[];let ok=true;
        for(const n of G.nodes){
          const i=out.length,p=G.samples[i][s[i]];
          const x=signed(n.ins.map(a=>a.seed?1:a.leaf!==undefined?w[a.leaf]:out[a.node]),p.m);
          sum[i]=mod(x.reduce((a,b)=>a+b,0));const y=chi(x,p.f);
          if(y===null){ok=false;break}out.push(y);
        }
        if(!ok||G.roots.some(i=>out[i]===0))continue;
        const key=JSON.stringify([w,s]);assert(!raw.has(key),"direct duplicate");raw.set(key,{weight,out:G.roots.map(i=>out[i])});
        if(!first)first={w,s,sum};
      }
    });
    originalPairs+=sampleTotal*allWords.length;
    // Tree enumeration indexed by list position; labels kept separately from output.
    function sub(n){
      if(n.seed)return [{w:[],s:[],out:1,mass:1n}];
      if(n.leaf!==undefined)return G.domains[n.leaf].map(([v,m])=>({w:[[n.leaf,v]],s:[],out:v,mass:BigInt(m)}));
      const k=n.node,children=G.nodes[k].ins.map(sub),xs=[];
      cart(children,cs=>{
        const w=cs.flatMap(a=>a.w),s=cs.flatMap(a=>a.s),mass=cs.reduce((a,b)=>a*b.mass,1n);
        for(let j=0;j<G.samples[k].length;j++){
          const p=G.samples[k][j],x=signed(cs.map(a=>a.out),p.m),v=chi(x,p.f);
          if(v!==null)xs.push({w,s:s.concat([[k,j]]),mass,out:v});
        }
      });return xs;
    }
    const tree=new Map();cart(G.roots.map(i=>sub({node:i}).filter(a=>a.out!==0)),cs=>{
      const w=cs.flatMap(a=>a.w).sort((a,b)=>a[0]-b[0]),s=cs.flatMap(a=>a.s).sort((a,b)=>a[0]-b[0]);
      assert(w.length===G.leaf&&s.length===G.nodes.length,"missing coordinates or choices");
      assert(w.every((a,i)=>a[0]===i)&&s.every((a,i)=>a[0]===i),"duplicate coordinate or choice");
      const key=JSON.stringify([w.map(a=>a[1]),s.map(a=>a[1])]);
      assert(!tree.has(key),"tree duplicate");tree.set(key,{weight:cs.reduce((a,b)=>a*b.mass,1n),out:cs.map(a=>a.out)});
    });
    assert(raw.size===tree.size,"pair count mismatch");
    for(const [k,v] of raw){const u=tree.get(k);assert(u&&u.weight===v.weight&&eq(u.out,v.out),"pair projection mismatch");comparisons++}
    successfulPairs+=raw.size;
    assert(raw.size>0,"empty regression case");
    // Mutation: append a successful history with the same word and sample; set count must reject it.
    const rows=[...tree.keys(),tree.keys().next().value];assert(new Set(rows).size!==rows.length,"duplicate control");controls++;
    // Mutation: coalesce successful histories by word alone before averaging.
    const perWord=new Set([...tree.keys()].map(k=>JSON.stringify(JSON.parse(k)[0])));assert(perWord.size<tree.size,"sample quotient control");controls++;
    // Mutation: denominator of accepted pairs is not the original denominator.
    assert(raw.size<sampleTotal*allWords.length,"rejection denominator control");controls++;
    if(first){
      for(let l=0;l<=c.D;l++){
        const v=G.nodes.map((n,i)=>n.layer===l?first.sum[i]:null).filter(x=>x!==null),g=v.length;
        let good=0,total=0;cart(Array.from({length:g},()=>[0,1,2]),t=>{total++;if(v.every((x,i)=>mod(x-t[i])!==2))good++});
        assert(total===3**g&&good===2**g,"translation cardinality");translationChecks++;
      }
    }
    caseResults.push({arities:c.ray.map(x=>x[0]),depth:c.D,leafCount:G.leaf,nodeCount:G.nodes.length,allSigns:c.full,originalPairs:sampleTotal*allWords.length,successfulPairs:raw.size});
  }
  return {scope:"enumeration identity only; surrogate deterministic map, restricted sign support at actual arities; no source rate/recovery test",caseResults,originalPairs,successfulPairs,comparisons,translationChecks,controls};
}
console.log(JSON.stringify(diagnostic(),null,2));
