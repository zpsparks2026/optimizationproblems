'use strict';
function rowSpanCycleAudit(source){
  // Independent representation: prefix row span in the dual, rather than the kernel in the primal.
  const widths=[1,2,2,1,1],strides=[1,2,10,50,100],radices=[2,5,5,2,2],offset=[0,1,4,7,8];
  const data=source.split("def outgoing : Array ℕ := #[")[1].split("]")[0].split(",").map(s=>s.trim()).filter(Boolean).map(Number);
  if(data.length!==200||data.some(n=>!Number.isInteger(n)||n<0||n>=512))throw Error("bad source table");
  const getDigit=(i,j)=>Math.floor(i/strides[j])%radices[j];
  const prefix=(x,n)=>x%(n===5?200:strides[n]);
  const add=(list,x)=>list.includes(x)?list:[...list,...list.map(v=>v^x)].sort((a,b)=>a-b);
  const odd=x=>x.toString(2).split("1").length%2===0?1:0;
  const restrict=(x,b)=>b.reduce((a,v,j)=>a+(odd(x&v)<<j),0);
  const edges=[];
  for(let p=0;p<200;p++){
    let rank=0;for(let j=0;j<5;j++){let d=getDigit(p,j);rank+=d===4?2:d?1:0}
    for(let j=0;j<5;j++){
      const d=getDigit(p,j), opts=widths[j]===1?1:3;
      for(let k=0;k<opts;k++)if(data[p]&(1<<(offset[j]+k))){
        if(rank>3||d===4||(widths[j]===1&&d!==0)||(d!==0&&k!==0))throw Error("invalid edge");
        const t=p+strides[j]*((d===0?k+1:4)-d);edges.push([p,t]);
      }
    }
  }
  if(edges.length!==114)throw Error("edge count");
  const allowed=Array.from({length:6},(_,i)=>new Set(edges.map(([p,q])=>prefix(p,i)+":"+prefix(q,i))));
  const diagrams=[
    {name:"common-prefix-clears-in-K",spaces:[[1,2,4],[1,2,4,8],[1,2,8],[1,2,8,16],[1,2,16],[1,2,16,4]],control:[0,0,0,0,0,12,20]},
    {name:"common-prefix-one-dimension-outside-K",spaces:[[1,2,4],[1,2,4,8],[1,2,4],[1,2,4,16],[1,2,4],[1,2,4,24]],control:[0,0,0,0,0,8,16]}
  ];
  let results=[];
  for(const D of diagrams){
    const proj=D.spaces.map(b=>Array.from({length:32},(_,v)=>restrict(v,b)));
    const spanCache=new Map();
    function info(P){
      const key=P.join(",");if(spanCache.has(key))return spanCache.get(key);
      const basisReps=[],seen=new Set();
      for(let r=0;r<32;r++)if(!seen.has(r)){basisReps.push(r);for(let p of P)seen.add(r^p)}
      const spans=proj.map(a=>new Set(P.map(v=>a[v])));
      const z={basisReps,spans};spanCache.set(key,z);return z;
    }
    function blockDigits(P,a,b=null){
      const {spans}=info(P);
      return proj.map((m,j)=>{
        const H=spans[j],u=m[a],x=H.has(u);
        if(b===null)return x?0:1;
        const v=m[b],y=H.has(v);
        if(x&&y)return 0;if(!x&&y)return 1;if(x&&!y)return 2;
        return H.has(u^v)?3:4;
      })
    }
    function evaluate(rows){
      let P=[0],pr=Array(6).fill(0),k=0;
      for(let i=0;i<5;i++){const a=rows[k++],b=widths[i]===2?rows[k++]:null;let d=blockDigits(P,a,b);pr=pr.map((x,j)=>x+strides[i]*d[j]);P=add(P,a);if(b!==null)P=add(P,b)}
      return [0,2,4].map(i=>[pr[i],pr[i+1]])
    }
    // Dynamic programming on exact row-span and six partial profile values.
    let states=new Map([["0|0,0,0,0,0,0",{P:[0],pr:Array(6).fill(0),ways:1n}]]),seenRows=0,coverage=0n,stages=[];
    for(let i=0;i<5;i++){
      let next=new Map(),incoming=0n,passing=0n,transitions=0;
      for(const st of states.values()){
        const P=st.P,rs=info(P).basisReps;
        const multiplicity=BigInt(P.length)**BigInt(widths[i]);incoming+=st.ways*32n**BigInt(widths[i]);
        for(const a of rs)for(const b of widths[i]===2?rs:[null]){
          transitions++;let d=blockDigits(P,a,b);
          let pr=st.pr.map((x,j)=>x+strides[i]*d[j]);
          if(![0,2,4].every(j=>allowed[i+1].has(pr[j]+":"+pr[j+1])))continue;
          let Q=add(P,a);if(b!==null)Q=add(Q,b);let ways=st.ways*multiplicity;passing+=ways;
          const key=Q.join(",")+"|"+pr.join(",");
          if(next.has(key))next.get(key).ways+=ways;else next.set(key,{P:Q,pr,ways});
        }
      }
      seenRows+=widths[i];let rejected=incoming-passing;coverage+=rejected*32n**BigInt(7-seenRows);
      stages.push({block:i+1,inputStates:states.size,transitions,outputStates:next.size,rawPrefixesBeforeFilter:incoming.toString(),rawPrefixesAfterFilter:passing.toString(),excludedFullMatrices:(rejected*32n**BigInt(7-seenRows)).toString()});states=next;
    }
    const n=[...states.values()].reduce((a,b)=>a+b.ways,0n);
    if(n+coverage!==32n**7n||n!==0n)throw Error("coverage or real cycle");
    const control=evaluate(D.control);
    if(control.some(([p,q])=>{
      let diffs=0;for(let j=0;j<5;j++){let a=getDigit(p,j),b=getDigit(q,j);if(a!==b){diffs++;if(a!==0&&b!==4)return true;if(a===0&&(b===0||b===4))return true}}return diffs!==1
    }))throw Error("positive control not rank-one");
    if(control.every(([p,q])=>allowed[5].has(p+":"+q)))throw Error("real table admits control");
    results.push({diagram:D.name,stages,excludedRawMatrices:coverage.toString(),acceptedRawMatrices:n.toString(),positiveControlRows:D.control,positiveControlEdges:control});
  }
  return {schema:"row-span-cycle-audit-v1",sourceBlob:"57f231d7846da6195f0bce23b5779efb80757313",results};
}
const fs=require('node:fs'),crypto=require('node:crypto');
const bytes=fs.readFileSync(process.argv[2]);const oid=crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');if(oid!=='57f231d7846da6195f0bce23b5779efb80757313')throw Error('source blob mismatch');
console.log(JSON.stringify(rowSpanCycleAudit(bytes.toString('utf8')),null,2));
