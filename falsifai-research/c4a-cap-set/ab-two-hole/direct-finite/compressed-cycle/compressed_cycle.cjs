'use strict';
function compressedCycleAudit(source){
  const masks=source.match(/def outgoing[^#]+#\[([\s\S]*?)\]/)[1].match(/\d+/g).map(Number);
  if(masks.length!==200)throw Error("table shape");
  const widths=[1,2,2,1,1], radix=[2,5,5,2,2], scale=[1,2,10,50,100], bl=[0,1,1,1,2,2,2,3,4], base=[0,1,4,7,8];
  const digit=(p,i)=>Math.floor(p/scale[i])%radix[i];
  const dim=d=>d===4?2:d===0?0:1;
  const rank=p=>widths.reduce((s,_,i)=>s+dim(digit(p,i)),0);
  const edgeList=(all)=>{let out=[];for(let p=0;p<200;p++)for(let d=0;d<9;d++){
    if(!all&&!(masks[p]&(1<<d)))continue;
    let i=bl[d],x=digit(p,i),ok=rank(p)<=3&&dim(x)<widths[i]&&(x===0||d===base[i]);
    if(!ok){if(!all)throw Error("invalid selected edge");continue}
    let y=x===0?d-base[i]+1:4,q=p+(y-x)*scale[i];
    out.push([p,q]);
  }return out};
  const span=(bs)=>{let a=[0];for(const b of bs)a=a.concat(a.map(x=>x^b));let s=0;for(const v of a)s|=1<<v;return s>>>0};
  const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;x&=15;return (0x6996>>>x)&1};
  const evaluations=Array.from({length:32},(_,r)=>{let m=0;for(let v=0;v<32;v++)if(parity(r&v))m|=1<<v;return m>>>0});
  const images=(space,K,rows)=>{let m=0,s=(space&K)>>>0;for(let v=0;v<32;v++)if((s>>>v)&1){let out=0;for(let i=0;i<rows.length;i++)out|=parity(v&rows[i])<<i;m|=1<<out}if(rows.length===1)return m===1?0:m===3?1:(()=>{throw Error("not linear")})();return ({1:0,3:1,5:2,9:3,15:4})[m]??(()=>{throw Error("not linear")})();};
  const diagrams=[
    {name:"common-prefix-clears-in-K",lower:[[1,2,4],[1,2,8],[1,2,16]],upper:[[1,2,4,8],[1,2,8,16],[1,2,16,4]]},
    {name:"common-prefix-one-dimension-outside-K",lower:[[1,2,4],[1,2,4],[1,2,4]],upper:[[1,2,4,8],[1,2,4,16],[1,2,4,24]]}
  ];
  const results=[];
  for(const all of [false,true]){
    const edges=edgeList(all),full=(1n<<BigInt(edges.length))-1n;
    const permitted=widths.map((_,i)=>{let a=Array.from({length:5},()=>Array(5).fill(0n));edges.forEach(([p,q],j)=>a[digit(p,i)][digit(q,i)]|=1n<<BigInt(j));return a});
    for(const diag of diagrams){
      const low=diag.lower.map(span),high=diag.upper.map(span), cache=new Map(),stats=widths.map(()=>({states:0,restrictedTuples:0,acceptedTransitions:0,pruned:0})), memo=new Map();
      let witness=null;
      function reps(K){if(cache.has(K))return cache.get(K);let a=new Map();for(let r=0;r<32;r++){let s=(K&evaluations[r])>>>0;if(a.has(s))a.get(s).mult++;else a.set(s,{r,s,mult:1})}let v=[...a.values()];cache.set(K,v);return v}
      function solve(i,K,allowed,rows){
        if(i===5){if(!witness)witness=rows.slice();return 1}
        let key=[i,K,...allowed.map(x=>x.toString(16))].join(":");if(!all&&memo.has(key))return memo.get(key);
        let st=stats[i];st.states++;let total=0,rs=reps(K);
        for(const a of rs)for(const b of (widths[i]===2?rs:[null])){
          st.restrictedTuples++;let rr=b?[a.r,b.r]:[a.r];let next=allowed.map((s,j)=>s&permitted[i][images(low[j],K,rr)][images(high[j],K,rr)]);
          if(next.some(x=>x===0n)){st.pruned++;continue}
          st.acceptedTransitions++;let nk=(K&~a.s&~(b?.s??0))>>>0;
          let v=solve(i+1,nk,next,rows.concat(rr));total+=v*a.mult*(b?.mult??1);
          if(all&&witness)return total;
        }
        if(!all)memo.set(key,total);return total
      }
      const count=solve(0,0xffffffff,[full,full,full],[]);
      let profiles=null;if(witness){let K=0xffffffff,off=0;let l=[0,0,0],u=[0,0,0];for(let i=0;i<5;i++){let rr=witness.slice(off,off+widths[i]);off+=widths[i];for(let j=0;j<3;j++){l[j]+=scale[i]*images(low[j],K,rr);u[j]+=scale[i]*images(high[j],K,rr)}for(const row of rr)K=(K&~evaluations[row])>>>0}profiles=l.map((x,j)=>[x,u[j]]);if(!profiles.every(([p,q])=>edges.some(([a,b])=>p===a&&q===b)))throw Error("witness not in edge list")}
      results.push({mode:all?"all-rank-one-edges-positive-control":"actual-table",diagram:diag.name,edges:edges.length,rawMatrices:2**35,acceptedCount:all?null:count,witness,profiles,stats,memoStates:memo.size});
    }
  }
  if(results.slice(0,2).some(x=>x.acceptedCount!==0)||results.slice(2).some(x=>!x.witness))throw Error("obstruction or control failed");
  return {schema:"compressed-cycle-audit-v1",sourceBlob:"57f231d7846da6195f0bce23b5779efb80757313",results};
}
const fs=require('node:fs'),crypto=require('node:crypto');
const bytes=fs.readFileSync(process.argv[2]);const oid=crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');if(oid!=='57f231d7846da6195f0bce23b5779efb80757313')throw Error('source blob mismatch');
console.log(JSON.stringify(compressedCycleAudit(bytes.toString('utf8')),null,2));
