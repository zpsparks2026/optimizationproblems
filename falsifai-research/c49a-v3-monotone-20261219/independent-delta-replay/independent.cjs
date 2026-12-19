// Independent exact delta replay. Run with node independent.cjs automaton.txt CANDIDATE.json old-certificate.json.
function replay(raw,candidate,old) {
 const assert=(b,msg)=>{if(!b)throw Error(msg)}, t=raw.trim().split(/\s+/).map(Number);let pos=0;
 const n=t[pos++],nr=t[pos++],R=new Uint8Array(n*n*n),idx=(i,j,k)=>(i*n+j)*n+k;
 assert(n===21&&nr===2838,"dimensions");for(let i=0;i<nr;i++){const a=t[pos++],b=t[pos++],c=t[pos++];assert(!R[idx(a,b,c)],"relation duplicate");R[idx(a,b,c)]=1}
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++){let z=R[idx(a,b,c)];assert(z===R[idx(b,a,c)]&&z===R[idx(a,c,b)],"symmetry");if(a===b&&b===c)assert(z,"diagonal");if(a<2&&b<2&&c<2)assert(z===+(a+b+c!==2),"boundary")}
 let ne=t[pos++], E=new Map(), M0=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<ne;i++){let a=t[pos++],b=t[pos++],k=t[pos++],w=t.slice(pos,pos+k);pos+=k;assert(w.length===k&&new Set(w).size===k&&w.every(x=>x>=0&&x<32768),"base words");assert(!E.has(a*n+b),"base duplicate edge");E.set(a*n+b,w);M0[a][b]=k}assert(pos===t.length&&ne===146&&[...E.values()].reduce((s,w)=>s+w.length,0)===7292,"baseline shape");
 for(let [a,b,x] of candidate.additions){assert([a,b,x].every(Number.isInteger)&&a>=0&&a<n&&b>=0&&b<n&&x>=0&&x<32768,"addition range");let e=a*n+b;if(!E.has(e))E.set(e,[]);assert(!E.get(e).includes(x),"duplicate");E.get(e).push(x)}
 const es=[...E].map(([e,w])=>{const len=Math.ceil(w.length/32),bits=Array.from({length:15},()=>new Uint32Array(len)),full=new Uint32Array(len);w.forEach((x,i)=>{full[i>>>5]|=1<<(i&31);for(let b=0;b<15;b++)if(x&(1<<b))bits[b][i>>>5]|=1<<(i&31)});return {e,a:Math.floor(e/n),b:e%n,w,bits,full,len,index:new Map(w.map((x,i)=>[x,i]))}});
 let triples=0,queries=0,wordChunkQueries=0,diag=0,forbidden=0;
 // For fixed x,y, z must contain x&y and avoid x^y. This computes exact intersections of
 // incidence bitsets over actual z-words; no trie or bounding-box pruning is used.
 function exists(x,y,C,exclude){const must=x&y,not=x^y;for(let k=0;k<C.len;k++){wordChunkQueries++;let mask=C.full[k];if(exclude!==undefined&&(exclude>>>5)===k)mask&=~(1<<(exclude&31));let p=must;while(mask&&p){const l=p&-p,b=31-Math.clz32(l);mask&=C.bits[b][k];p^=l}p=not;while(mask&&p){const l=p&-p,b=31-Math.clz32(l);mask&=~C.bits[b][k];p^=l}if(mask)return C.w[32*k+31-Math.clz32(mask&-mask)]}return null}
 for(const [a,d,x] of candidate.additions){const A=a*n+d;for(let i=0;i<es.length;i++)for(let j=i;j<es.length;j++){let B=es[i],C=es[j];if(!R[idx(a,B.a,C.a)])continue;let same=A===B.e&&A===C.e; if(!same&&R[idx(d,B.b,C.b)]&&!(d===B.b&&d===C.b))continue;triples++;if(same)diag++;else forbidden++;
 if(B.w.length>C.w.length)[B,C]=[C,B];
 for(let y of B.w){queries++;let ex=same&&x===y?C.index.get(x):undefined,z=exists(x,y,C,ex);assert(z===null,JSON.stringify({violation:[A,B.e,C.e],words:[x,y,z]}))}
 }}
 const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>E.get(i*n+j)?.length??0)), c=candidate.cert, v=c.v.map(BigInt),P=BigInt(c.P),Q=BigInt(c.Q),U=BigInt(c.U),a=BigInt(c.qnum),b=BigInt(c.qden),K=c.K,L=BigInt(c.scale),k=BigInt(c.finiteExponent),mv=(M,v)=>M.map(row=>row.reduce((s,m,i)=>s+BigInt(m)*v[i],0n));
 let w=mv(M,v),init=Array.from({length:n},(_,i)=>i<2?1n:0n);for(let j=0;j<K;j++)init=mv(M,init);
 for(let i=0;i<n;i++)assert(v[i]>0n&&P*v[i]<=Q*w[i]&&Q*w[i]<=U*v[i]&&v[i]<=L*init[i],"new vector "+i);
 const f=Q*a**15n,d=P*b**15n-f;assert(d>0n&&U*b**15n<Q*(a+1n)**15n,"root interval");
 assert((f+k*d)*(v[0]+v[1])*b**BigInt(15*K+2)>f*L*a**BigInt(15*K+2),"finite strict");
 assert(BigInt(c.finiteCoordinates)===15n*(BigInt(K)+k)+2n,"coordinates");
 const v0=old.match(/"subEig"\s*:\s*\[([^\]]+)\]/)[1].match(/\d+/g).map(BigInt), w0=mv(M0,v0);for(let i=0;i<n;i++)assert(v0[i]>0n&&w0[i]*b**15n<a**15n*v0[i],"old upper "+i);
 return {status:"PASS",scope:"all triples containing at least one inserted labelled word; pre-existing all-old triples rely on pinned independently replayed baseline",edges:es.length,words:[...E.values()].reduce((s,w)=>s+w.length,0),additions:candidate.additions.length,triples,diag,forbidden,queries,wordChunkQueries,vectorRows:n,oldUpperRows:n,finiteStrict:true,lower:c.qnum+"/"+c.qden,upper:(a+1n).toString()+"/"+c.qden,finiteCoordinates:c.finiteCoordinates};
}
if(require.main===module){const fs=require('fs'),crypto=require('crypto'),[a,b,c]=process.argv.slice(2), files=[a,b,c].map(p=>fs.readFileSync(p));const pins=['7d3caca28a86bf673a0fb9f4abc5d0522870a11b','75d530d128164d6112ebc4a689dbfa24fc0aab8f','5f70ab7cca2fa43c16c5cd8c715493889a3ea47e'];files.forEach((f,i)=>{if(crypto.createHash('sha1').update('blob '+f.length+'\0').update(f).digest('hex')!==pins[i])throw Error('blob mismatch '+i)});console.log(JSON.stringify(replay(files[0].toString(),JSON.parse(files[1].toString()),files[2].toString()),null,2));}
