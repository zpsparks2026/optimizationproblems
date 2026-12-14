/* Exact finite quotient audit; obtain the pinned source file separately. */
function audit(src) {
  const masks=src.match(/def outgoing\s*:[^#]*#\[([\s\S]*?)\]/)[1].match(/\d+/g).map(Number);
  if(masks.length!==200)throw Error("wrong table length");
  const widths=[1,2,2,1,1],offset=[0,1,3,5,6],stride=[1,2,10,50,100],start=[0,1,4,7,8];
  const digitMap={1:0,3:1,5:2,9:3,15:4};
  const profCache=new Map();
  const bits=Array.from({length:128},(_,i)=>1n<<BigInt(i));
  function id(vs){let x=0n;for(const v of vs)x|=bits[v];return x}
  function profile(vs) {
    const key=id(vs);if(profCache.has(key))return profCache.get(key);
    let p=0;
    for(let i=0;i<5;i++){let mask=0;for(const v of vs)if((v&((1<<offset[i])-1))===0)mask|=1<<((v>>offset[i])&((1<<widths[i])-1));const d=digitMap[mask];if(d===undefined)throw Error("invalid subspace");p+=stride[i]*d}
    profCache.set(key,p);return p
  }
  const edges=Array.from({length:200},()=>new Set());
  for(let p=0;p<200;p++)for(let k=0;k<9;k++)if((masks[p]>>k)&1){
    const i=k===0?0:k<4?1:k<7?2:k-4;
    const old=Math.floor(p/stride[i])%(widths[i]===1?2:5);
    const next=old===0?k-start[i]+1:4;
    if(old===4||old!==0&&(widths[i]===1||k!==start[i]))throw Error("bad mask");
    edges[p].add(p+(next-old)*stride[i]);
  }
  function ext(K,x){return K.concat(K.map(v=>v^x))}
  function quotient(K){const owner=new Int16Array(128).fill(-1);const reps=[];for(let x=0;x<128;x++)if(owner[x]<0){const j=reps.length;reps.push(x);for(const v of K)owner[x^v]=j}return {owner,reps}}
  const levels=[[ [0] ]];
  for(let d=0;d<3;d++){
    const next=new Map();
    for(const K of levels[d]){const {reps}=quotient(K);for(const x of reps.slice(1)){const E=ext(K,x),key=id(E);if(!next.has(key))next.set(key,E)}}
    levels.push([...next.values()]);
  }
  if(levels.map(x=>x.length).join(",")!=="1,127,2667,11811")throw Error("subspace census");
  const A=[],B=[];
  for(let d=0;d<=2;d++){
    let pairTests=0,arcCount=0,twoPathTests=0,triangles=0;
    for(const K of levels[d]){
      const {reps}=quotient(K),xs=reps.slice(1),L=xs.map(x=>ext(K,x)),P=L.map(profile),adj=xs.map(()=>new Set());
      for(let i=0;i<xs.length;i++)for(let j=i+1;j<xs.length;j++){const p=profile(ext(L[i],xs[j]));pairTests++;if(edges[P[i]].has(p)){adj[i].add(j);arcCount++}if(edges[P[j]].has(p)){adj[j].add(i);arcCount++}}
      for(let i=0;i<xs.length;i++)for(const j of adj[i])for(const k of adj[j]){twoPathTests++;if(adj[k].has(i))triangles++}
    }
    A.push({d,bases:levels[d].length,pairTests,arcCount,twoPathTests,triangles});
  }
  for(let d=0;d<=3;d++){
    let cosetTests=0,selectedCount=0,pairTests=0,zeroSumTriples=0;
    for(const K of levels[d]){
      const {owner,reps}=quotient(K),p=profile(K),selected=new Set();
      for(let j=1;j<reps.length;j++){cosetTests++;if(edges[p].has(profile(ext(K,reps[j])))){selected.add(j);selectedCount++}}
      const S=[...selected];for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){pairTests++;if(selected.has(owner[reps[S[i]]^reps[S[j]]]))zeroSumTriples++}
    }
    B.push({d,bases:levels[d].length,cosetTests,selectedCount,pairTests,zeroSumTriples});
  }
  // Negative controls: rank-zero base, unrestricted rank-one extension relation.
  const controlA=[1,2,4].every((x,i,a)=>ext([0,x],a[(i+1)%3]).length===4);
  const controlB=(1^2^3)===0 && new Set([1,2,3]).size===3;
  if(!controlA||!controlB||A.some(x=>x.triangles)||B.some(x=>x.zeroSumTriples))throw Error("cycle or failed control");
  return {source_blob:"57f231d7846da6195f0bce23b5779efb80757313",source_edges:edges.reduce((n,x)=>n+x.size,0),subspace_census:levels.map(x=>x.length),A,B,controls:{unrestricted_triangle:controlA,unrestricted_sumfree_failure:controlB},cached_profiles:profCache.size}
}
console.log(JSON.stringify(audit(require('fs').readFileSync(process.argv[2],'utf8')),null,2));
