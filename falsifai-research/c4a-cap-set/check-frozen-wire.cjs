#!/usr/bin/env node
"use strict";
// Exact finite regression and mutation controls; no universal or native claim.
const assert = require("node:assert/strict");
const rays=[[144,138,135],[182,6,3]];
const key=x=>x.join(":");
function build(b,a,m,c,d,mutation="") {
  const nodes=[], ports=[];
  for(let j=0;j<c;j++)for(let t=0;t<d;t++)for(let k=0;k<2;k++){
    nodes.push([j,t,k]);
    for(let i=0;i<b;i++){
      let src=null,slot=null,mark=false,seed=false;
      if(k===0){slot=i;mark=i<a;}
      else if(i===0) src=[j,t,0];
      else if(i===1){
        if(mutation==="duplicate")src=[j,t,0];
        else if(t>0)src=[j,t-1,1];
        else seed=true;
      }else{
        slot=b+i-2;mark=i-2<m;
        if(mutation==="slot-alias"&&i===2)slot=b-1;
      }
      if(slot!==null)slot+=(j*d+t)*(2*b-2);
      ports.push({n:[j,t,k],i,src,slot,mark,seed});
    }
  }
  return {nodes,ports};
}
function verify(b,a,m,c,d,g,expectedA=a+m){
  const all=new Set(g.nodes.map(key)), used=new Set(), phys=new Set(), seeds=new Set();
  let marked=0, internal=0;
  const inputs=new Set();
  for(const p of g.ports){
    const [j,t,k]=p.n, i=p.i, port=key([...p.n,i]);
    assert(all.has(key(p.n)));assert(!inputs.has(port));inputs.add(port);
    assert.equal(Number(p.src!==null)+Number(p.slot!==null)+Number(p.seed),1);
    if(p.src!==null){
      const s=key(p.src);assert(all.has(s));assert(!used.has(s));used.add(s);internal++;
      assert(2*p.src[1]+p.src[2]<2*t+k);
    }
    if(p.slot!==null){
      assert(!phys.has(p.slot));phys.add(p.slot);if(p.mark)marked++;
      const q=p.slot%(2*b-2), block=Math.floor(p.slot/(2*b-2));
      assert.equal(block,j*d+t);
      assert.deepEqual(q<b?[0,q]:[1,q-b+2],[k,i]);
    }
    if(p.seed){assert.deepEqual([t,k,i],[0,1,1]);assert(!seeds.has(j));seeds.add(j);}
  }
  assert.equal(inputs.size,2*c*d*b);
  assert.equal(seeds.size,c);
  for(const n of g.nodes)assert.equal(used.has(key(n)),!(n[1]===d-1&&n[2]===1));
  assert.equal(phys.size,c*d*(2*b-2));
  for(let i=0;i<phys.size;i++)assert(phys.has(i));
  assert.equal(marked,c*d*expectedA);
  return {nodes:g.nodes.length,ports:g.ports.length,leaves:phys.size,seed:seeds.size,internal,marked,ordinary:phys.size-marked};
}
const detail={}, total={nodes:0,ports:0,leaves:0,seed:0,internal:0};
for(const [b,a,m] of rays){
  detail[b]=[];
  for(const c of [0,1,2,3])for(const d of [1,2,3,7]){
    const v=verify(b,a,m,c,d,build(b,a,m,c,d));detail[b].push({c,d,...v});
    for(const k in total)total[k]+=v[k];
  }
}
const mutations=[];
for(const [b,a,m] of rays){
  for(const mode of ["duplicate","slot-alias"]){
    assert.throws(()=>verify(b,a,m,2,3,build(b,a,m,2,3,mode)));
    mutations.push([b,mode]);
  }
  for(const [da,dm] of [[1,0],[0,-1]]){
    assert.throws(()=>verify(b,a+da,m+dm,2,3,build(b,a+da,m+dm,2,3),a+m));
    mutations.push([b,"wrong-composition",da,dm]);
  }
}
const vectors=rays.map(([b,a,m])=>[a+m,2*b-2-a-m]);
assert.deepEqual(vectors,[[273,13],[9,353]]);
assert.equal(273*353-9*13,96252);
// Compare the independent bounded cone packing proof on integer examples.
let coneChecks=0;
for(let A=0;A<=800;A+=11)for(let B=0;B<=900;B+=13){
  const u=353*A-9*B,v=273*B-13*A;if(u<0||v<0)continue;
  for(const d of [1,2,7,13]){
    const i=Math.floor(u/(96252*d)),j=Math.floor(v/(96252*d));
    const ra=A-d*(273*i+9*j),rb=B-d*(13*i+353*j);
    assert(ra>=0&&ra<282*d&&rb>=0&&rb<366*d);coneChecks++;
  }
}
console.log(JSON.stringify({vectors,old:[[137,6],[9,718]],cases:32,total,mutations,coneChecks,detail},null,2));
