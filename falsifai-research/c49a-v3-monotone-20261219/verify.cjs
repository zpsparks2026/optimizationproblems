// Independently authored exact verifier; standard Node.js only. No inherited data embedded.
function verify(raw, candidate, oldcert, controls=true){
 const assert=(p,s)=>{if(!p)throw Error(s)};
 const tokens=raw.trim().split(/\s+/);assert(tokens.every(x=>/^\d+$/.test(x)),"input syntax");let t=tokens.map(Number),p=0,n=t[p++],nr=t[p++];assert(n===21&&nr===2838,"dimensions");
 const R=new Set(), key=(a,b,c)=>(a*n+b)*n+c, valid=x=>Number.isInteger(x)&&x>=0&&x<n;
 for(let i=0;i<nr;i++){let a=t[p++],b=t[p++],c=t[p++];assert([a,b,c].every(valid),"relation state");let k=key(a,b,c);assert(!R.has(k),"duplicate relation");R.add(k)}
 const ne=t[p++],E=new Map(),M0=Array.from({length:n},()=>Array(n).fill(0));assert(ne===146,"source edges");
 for(let i=0;i<ne;i++){let a=t[p++],b=t[p++],k=t[p++],w=t.slice(p,p+k);p+=k;assert(valid(a)&&valid(b)&&k>0&&w.length===k&&w.every(x=>Number.isInteger(x)&&x>=0&&x<32768)&&new Set(w).size===k&&!E.has(a*n+b),"source edge");E.set(a*n+b,new Set(w));M0[a][b]=k}
 assert(p===t.length&&M0.flat().reduce((s,x)=>s+x,0)===7292,"source count");
 function graphCheck(rel,ed){
  for(const k of rel){let a=Math.floor(k/(n*n)),b=Math.floor(k/n)%n,c=k%n;for(const [x,y,z] of [[a,c,b],[b,a,c],[b,c,a],[c,a,b],[c,b,a]])assert(rel.has(key(x,y,z)),"relation symmetry")}
  for(let i=0;i<n;i++)assert(rel.has(key(i,i,i)),"relation diagonal");
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++)assert(rel.has(key(a,b,c))===(a+b+c!==2),"boundary relation");
  const nodes=[null,{child:[0,0],lo:0,hi:0}];
  function tree(ws,bit){
    if(!ws.length)return 0;if(bit<0)return 1;
    let l=[],r=[];for(const w of ws)((w>>bit)&1?r:l).push(w);
    let c0=tree(l,bit-1),c1=tree(r,bit-1),id=nodes.length,lo=(c1&&!c0?(1<<bit):0)|(c0&&c1?nodes[c0].lo&nodes[c1].lo:nodes[c0||c1].lo),hi=(c1?1<<bit:0)|(c0&&c1?nodes[c0].hi|nodes[c1].hi:nodes[c0||c1].hi);
    nodes.push({child:[c0,c1],lo,hi});return id;
  }
  const es=[...ed].sort((a,b)=>a[0]-b[0]).map(([k,ws])=>({i:Math.floor(k/n),j:k%n,root:tree([...ws],14),size:ws.size}));
  let visited=0,pruned=0,checks=0,diagonal=0,required=0;const pattern=[[0,0,0],[0,0,1],[0,1,0],[1,0,0],[1,1,1]],cache=new Set();
  const fit=(a,b,c)=>!( (a.lo&b.lo&~c.hi)||(a.lo&c.lo&~b.hi)||(b.lo&c.lo&~a.hi));
  // A Boolean certificate query; all five compatible bit columns are visited unless a witness is found.
  function exists(x,y,z,nonconstant,diverged){
   if(!x||!y||!z)return false;if(x===1)return !nonconstant||diverged;
   let a=nodes[x],b=nodes[y],c=nodes[z];if(!fit(a,b,c)){pruned++;return false}
   // Globally cache only ordinary false queries. For nonconstant queries, use the same cache after divergence.
   let use=!nonconstant||diverged,k=0;
   if(use){k=(x*nodes.length+y)*nodes.length+z;assert(Number.isSafeInteger(k),"cache key");if(cache.has(k))return false}
   visited++;
   for(const [i,j,l] of pattern)if(exists(a.child[i],b.child[j],c.child[l],nonconstant,diverged||i!==j||j!==l))return true;
   if(use&&cache.size<1500000)cache.add(k);return false;
  }
  for(let a=0;a<es.length;a++)for(let b=a;b<es.length;b++)for(let c=b;c<es.length;c++){
   let A=es[a],B=es[b],C=es[c];if(!rel.has(key(A.i,B.i,C.i)))continue;checks++;
   const same=a===c;if(same){diagonal++;assert(!exists(A.root,B.root,C.root,true,false),"nonconstant same-edge triple "+A.i+","+A.j);continue}
   if(rel.has(key(A.j,B.j,C.j))&&!(A.j===B.j&&B.j===C.j))continue;
   required++;assert(!exists(A.root,B.root,C.root,false,false),"forbidden compatible edge triple "+[A.i,A.j,B.i,B.j,C.i,C.j].join(","));
  }
  return {edgeCount:es.length,totalWords:es.reduce((s,e)=>s+e.size,0),checks,diagonal,required,visited,pruned};
 }
 const ed=new Map([...E].map(([k,w])=>[k,new Set(w)]));assert(Array.isArray(candidate.additions)&&candidate.additions.length===120,"delta size");
 for(const row of candidate.additions){assert(row.length===3,"delta arity");let [i,j,w]=row;assert(valid(i)&&valid(j)&&Number.isInteger(w)&&w>=0&&w<32768,"delta range");let k=i*n+j;if(!ed.has(k))ed.set(k,new Set());assert(!ed.get(k).has(w),"duplicate insertion");ed.get(k).add(w)}
 const graph=graphCheck(R,ed);
 const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>ed.get(i*n+j)?.size??0));
 function arith(cert){
  let v=cert.v.map(BigInt),P=BigInt(cert.P),Q=BigInt(cert.Q),U=BigInt(cert.U),q=BigInt(cert.qnum),D=BigInt(cert.qden),K=cert.K,L=BigInt(cert.scale),k=BigInt(cert.finiteExponent);
  assert(v.length===n&&v.every(x=>x>0n)&&P>0n&&Q>0n&&U>=P&&q>0n&&D>0n&&L>0n&&Number.isInteger(K)&&K>=0&&K<100&&k>=0n,"integer fields");
  const mv=(A,x)=>A.map(r=>r.reduce((s,m,i)=>s+BigInt(m)*x[i],0n));let w=mv(M,v);
  for(let i=0;i<n;i++)assert(P*v[i]<=Q*w[i]&&Q*w[i]<=U*v[i],"Perron row "+i);
  let init=Array.from({length:n},(_,i)=>i<2?1n:0n);for(let j=0;j<K;j++)init=mv(M,init);
  for(let i=0;i<n;i++)assert(v[i]<=L*init[i],"initial cover "+i);
  let d=P*D**15n-Q*q**15n,f=Q*q**15n;assert(d>0n,"strict root");
  assert(U*D**15n<(q+1n)**15n*Q,"upper next digit");
  assert((f+k*d)*(v[0]+v[1])*D**BigInt(15*K+2)>f*L*q**BigInt(15*K+2),"finite Bernoulli");
  assert(BigInt(cert.finiteWalkLength)===k+BigInt(K)&&BigInt(cert.finiteCoordinates)===15n*(k+BigInt(K))+2n,"dimension");
  const ov=oldcert.match(/"subEig"\s*:\s*\[([^\]]+)\]/)[1].match(/\d+/g).map(BigInt),ow=mv(M0,ov);
  assert(ov.length===n&&ov.every(x=>x>0n),"old upper vector");
  for(let i=0;i<n;i++)assert(q**15n*ov[i]>D**15n*ow[i],"strictly beats old true rate "+i);
  assert(q*10n**18n>1571689807218387522n*D,"listed comparator");
  return {rows:n,initRows:n,oldUpperRows:n,finite:true,strict:true};
 }
 const arithmetic=arith(candidate.cert),negative=[];
 if(controls){function reject(name,f){let reason=null;try{f()}catch(e){reason=String(e.message)}assert(reason,"control accepted "+name);negative.push({name,reason})}
  reject("missing diagonal",()=>{let r=new Set(R);r.delete(key(20,20,20));graphCheck(r,ed)});
  reject("forbidden endpoint",()=>{let r=new Set(R);r.add(key(0,1,1));r.add(key(1,0,1));r.add(key(1,1,0));graphCheck(r,ed)});
  reject("same-edge comparable masks",()=>{let e=new Map(ed);e.set(0,new Set([...ed.get(0),0,32767]));graphCheck(R,e)});
  reject("inflated Perron lower",()=>arith({...candidate.cert,P:String(BigInt(candidate.cert.U)+1n)}));
  reject("inflated decimal",()=>arith({...candidate.cert,qnum:String(BigInt(candidate.cert.qnum)+1n)}));
  reject("invalid finite depth",()=>arith({...candidate.cert,finiteExponent:"0",finiteWalkLength:String(candidate.cert.K),finiteCoordinates:String(15*candidate.cert.K+2)}));
 }
 return {graph,arithmetic,negative};
}
if(require.main===module){const fs=require('fs'),crypto=require('crypto');const [a,c,b]=process.argv.slice(2);const raw=fs.readFileSync(a),old=fs.readFileSync(b);function git(x){return crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex')}if(git(raw)!=='7d3caca28a86bf673a0fb9f4abc5d0522870a11b'||git(old)!=='5f70ab7cca2fa43c16c5cd8c715493889a3ea47e')throw Error('source pin mismatch');console.log(JSON.stringify(verify(raw.toString(),JSON.parse(fs.readFileSync(c,'utf8')),old.toString()),null,2))}
module.exports={verify};
