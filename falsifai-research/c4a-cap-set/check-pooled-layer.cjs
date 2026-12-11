// Exact finite regression for pooled layer addresses and translation counts.
function run(){
  const assert=(x,m)=>{if(!x)throw new Error(m)};
  const sizes={a:144,b:182},split={a:[138,135],b:[6,3]};
  const chart=(ca,cb,D,mutation="")=>{
    const W=ca+cb, ns=[], byKey=new Map(), key=(r,j,t,k)=>[r,j,t,k].join(":");
    for(const r of ["a","b"])for(let j=0;j<(r==="a"?ca:cb);j++)for(let t=0;t<D;t++)for(const k of [0,1]){
      let l=k?t+1:0;
      if(mutation==="bottomPerTime")l=k?2*t+1:2*t;
      if(mutation==="firstMainWithBottom"&&k&&t===0)l=0;
      if(mutation==="reverseMain"&&k)l=D-t;
      let g=r==="a"?j:(mutation==="wrongSplit"?ca-1:ca)+j;
      const obj={r,j,t,k,l,g};ns.push(obj);byKey.set(key(r,j,t,k),obj);
    }
    const seen=new Set(),layerCounts=Array(D+1).fill(0);let edges=0,ports=0,leaves=0,marked=0,ordinary=0;
    for(const n of ns){
      const {r,j,t,k,l,g}=n,b=sizes[r];
      assert(l>=0&&l<=D,"layer range");
      layerCounts[l]++;
      const index=k?g:t*W+g, width=k?W:D*W;
      assert(index>=0&&index<width,"chart range");
      const addr=`${l}:${index}`;
      assert(!seen.has(addr),"chart collision");seen.add(addr);
      const t2=k?l-1:Math.floor(index/W),g2=k?index:index%W,r2=g2<ca?"a":"b",j2=g2<ca?g2:g2-ca;
      assert(r===r2&&j===j2&&t===t2&&l===(k?t+1:0),"inverse");
      for(let i=0;i<b;i++){
        ports++;
        let pred=null;
        if(k&&i===0)pred=byKey.get(key(r,j,t,0));
        if(k&&i===1&&t>0)pred=byKey.get(key(r,j,t-1,1));
        if(pred){edges++;assert(pred.l<l,"non-earlier producer")}
        if(!k||(k&&i>=2)){
          leaves++;const a=k?i-2<split[r][1]:i<split[r][0];
          if(a)marked++;else ordinary++;
        }
      }
    }
    assert(layerCounts[0]===D*W,"bottom width");
    for(let l=1;l<=D;l++)assert(layerCounts[l]===W,"main width");
    assert(seen.size===2*D*W,"chart cover");
    assert(edges===W*(2*D-1),"edge count");
    assert(marked===D*(273*ca+9*cb)&&ordinary===D*(13*ca+353*cb),"leaf composition");
    return {nodes:ns.length,edges,ports,leaves,marked,ordinary,layers:W?D+1:0};
  };
  const totals={cases:0,nodes:0,edges:0,ports:0,leaves:0,marked:0,ordinary:0,layers:0};
  for(let ca=0;ca<=4;ca++)for(let cb=0;cb<=4;cb++)for(let D=1;D<=8;D++){
    const z=chart(ca,cb,D);
    totals.cases++;for(const k of Object.keys(z))totals[k]+=z[k];
  }
  let negatives={};for(const m of ["bottomPerTime","firstMainWithBottom","reverseMain","wrongSplit"]){
    try{chart(2,3,4,m);throw new Error("mutation unexpectedly accepted")}catch(e){assert(e.message!=="mutation unexpectedly accepted",e.message);negatives[m]=e.message}
  }
  // Exact small finite translation law: C={0,1}^g, all possible vectors;
  // the number of translates retaining each vector must be 2^g.
  let vectors=0,translations=0;
  for(let g=0;g<=6;g++){
    const q=3**g, digits=n=>Array.from({length:g},(_,i)=>Math.floor(n/3**i)%3);
    const ds=Array.from({length:q},(_,n)=>digits(n));
    for(const v of ds){
      let cnt=0;for(const t of ds){translations++;if(v.every((x,i)=>(x-t[i]+3)%3!==2))cnt++}
      assert(cnt===2**g,"translate count");vectors++;
    }
  }
  return {scope:"finite regression only; not a universal proof, native receipt or Lean execution",totals,negatives,translationControl:{vectors,translations}};
}
console.log(JSON.stringify(run(),null,2));
