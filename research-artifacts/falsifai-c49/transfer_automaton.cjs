// Node.js standard library only. Author-side C49 transfer check.
function transferAudit() {
  const assert=(x,m)=>{if(!x)throw Error(m)};
  function graph(arity, seam="opposite", local="strong", boundary="good") {
    const lim=1<<arity, full=lim-1, values=Array.from({length:lim},(_,i)=>i);
    const pop=x=>values.slice(0,arity).reduce((s,i)=>s+((x>>i)&1),0);
    const good=x=>arity===2?!((x&1)&&!(x&2)):pop(x)!==2;
    const constant=x=>x===0||x===full;
    const key=(l,flag)=>`${l}/${Number(flag)}`;
    const reached=new Map(),queue=[];
    const initial=values.filter(good);
    for(const l of initial){let o={l,flag:false,path:[]};reached.set(key(l,false),o);queue.push(o)}
    let candidates=0,transitions=0,acceptance=null;
    for(let cursor=0;cursor<queue.length;cursor++){
      const {l,flag,path}=queue[cursor];
      for(const r of values)for(const different of [false,true]){
        candidates++;
        // A nonconstant port forces different original sets. When both
        // restored ports are good, the block hypothesis forces equality.
        if(!different&&(!constant(l)||!constant(r)))continue;
        if(local==="strong"&&good(l)&&good(r)&&different)continue;
        transitions++;
        const f=flag||different,step={l,r,different};
        if((boundary==="any"||good(r))&&f&&acceptance===null)acceptance=[...path,step];
        const next=seam==="opposite"?r^full:r, k=key(next,f);
        if(!reached.has(k)){let o={l:next,flag:f,path:[...path,step]};reached.set(k,o);queue.push(o)}
      }
    }
    return {arity,seam,local,boundary,initial,states:[...reached.keys()].sort(),candidates,transitions,acceptance};
  }
  const exact=[graph(2),graph(3)],controls=[];
  for(const r of exact)assert(r.acceptance===null,"reachable nonconstant accepting path");
  for(const a of [2,3])for(const [seam,local,boundary] of [["equal","strong","good"],["opposite","weak","good"],["opposite","strong","any"]]){
    const z=graph(a,seam,local,boundary);assert(z.acceptance!==null,"mutation not detected");controls.push(z);
  }
  function direct(N,k) {
    const out=[0n,0n];
    function extend(depth,first,last,weight) {
      if(depth===k){out[first]+=weight;return}
      for(let l=0;l<2;l++)for(let r=0;r<2;r++)if(depth===0||last!==l)
        extend(depth+1,depth===0?l:first,r,weight*N[l][r]);
    }
    extend(0,0,0,1n);return out;
  }
  function viaMatrix(N,k,wrong=false) {
    let v=N.map(row=>row[0]+row[1]);
    const M=N.map(row=>wrong?[...row]:[row[1],row[0]]);
    for(let i=1;i<k;i++)v=M.map(row=>row[0]*v[0]+row[1]*v[1]);
    return v;
  }
  let matrixCases=0,componentChecks=0;
  for(let a=0n;a<=2n;a++)for(let b=0n;b<=2n;b++)for(let c=0n;c<=2n;c++)for(let d=0n;d<=2n;d++)
    for(let k=1;k<=6;k++){const N=[[a,b],[c,d]],x=direct(N,k),y=viaMatrix(N,k);matrixCases++;for(let i=0;i<2;i++){assert(x[i]===y[i],"matrix mismatch");componentChecks++}}
  const N=[[4397947596n,7212127346n],[7211954490n,11504691990n]];
  const frozen=[];
  for(let k=1;k<=5;k++){let x=direct(N,k),y=viaMatrix(N,k);assert(x.every((v,i)=>v===y[i]),"frozen matrix mismatch");frozen.push({k,coordinates:52*k+2,leftCounts:x.map(String),size:String(x[0]+x[1])})}
  const x=direct(N,2),y=viaMatrix(N,2,true);assert(x.some((v,i)=>v!==y[i]),"wrong orientation not detected");
  return {schema:"C49-S082-author-transfer-v1",exact,controls,matrixCases,componentChecks,frozen,wrongMatrixControl:{expected:x.map(String),mutated:y.map(String),rejected:true},scope:"Finite-state exhaustive abstract port-transition closure covers arbitrary open-chain lengths under the stated local hypotheses. Matrix assignment tests are finite corroboration of the general exact recurrence. No finite witness recheck, kernel, native receipt, external review or new bound."};
}
console.log(JSON.stringify(transferAudit(),null,2));
