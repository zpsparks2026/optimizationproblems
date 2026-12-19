// Original source-linked greedy compatible additions and integer certificate generator.
function optimize(raw,screened){
 const t=raw.trim().split(/\s+/).map(Number);let p=0,n=t[p++],nr=t[p++],R=new Uint8Array(n*n*n),key=(a,b,c)=>(a*n+b)*n+c;
 for(let i=0;i<nr;i++)R[key(t[p++],t[p++],t[p++])]=1;
 let ne=t[p++],base=[];const M=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<ne;i++){let s=t[p++],d=t[p++],k=t[p++];M[s][d]=k;for(let j=0;j<k;j++)base.push({i:s,j:d,w:t[p++]})}if(p!==t.length)throw Error("parse");
 const C=screened.rows.flatMap(r=>r.survivors.map(w=>({i:r.edge[0],j:r.edge[1],w,score:r.score})));
 const eq=(a,b)=>a.i===b.i&&a.j===b.j&&a.w===b.w;
 function bad(a,b,c){if(!R[key(a.i,b.i,c.i)])return false;if(R[key(a.j,b.j,c.j)]&&!(a.j===b.j&&b.j===c.j))return false;if(eq(a,b)&&eq(b,c))return false;return (a.w&b.w)===(a.w&c.w)&&(a.w&b.w)===(b.w&c.w)}
 const k=C.length, conflict=Array.from({length:k},()=>new Uint8Array(k));let pairs=0,triples=0,baseChecks=0;
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){let b=bad(C[i],C[i],C[j])||bad(C[i],C[j],C[j]);if(!b)for(const z of base){baseChecks++;if(bad(C[i],C[j],z)){b=true;break}}if(b){conflict[i][j]=conflict[j][i]=1;pairs++}}
 const tri=new Set();const id=(i,j,k2)=>((i*k+j)*k+k2);
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(!conflict[i][j])for(let l=j+1;l<k;l++)if(!conflict[i][l]&&!conflict[j][l]&&bad(C[i],C[j],C[l])){tri.add(id(i,j,l));triples++}
 function good(i,S){for(const j of S)if(conflict[i][j])return false;for(let j=0;j<S.length;j++)for(let l=j+1;l<S.length;l++){let a=[i,S[j],S[l]].sort((x,y)=>x-y);if(tri.has(id(...a)))return false}return true}
 let best=[],bestScore=-1,seed=24681357;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed+1)/4294967297};
 for(let trial=0;trial<1000;trial++){let order=C.map((x,i)=>({i,z:trial===0?x.score:x.score*Math.pow(rnd(),trial%5+1)})).sort((a,b)=>b.z-a.z||a.i-b.i),S=[];for(const {i} of order)if(good(i,S))S.push(i);let score=S.reduce((s,i)=>s+C[i].score,0);if(score>bestScore){best=S;bestScore=score}}
 const additions=best.map(i=>C[i]).sort((a,b)=>a.i-b.i||a.j-b.j||a.w-b.w).map(({i,j,w})=>[i,j,w]);
 for(const [i,j,w] of additions)M[i][j]++;
 const S=10n**70n;
 function mv(v){return M.map(row=>row.reduce((s,m,j)=>s+BigInt(m)*v[j],0n))}
 let v=Array(n).fill(S);
 for(let i=0;i<500;i++){let w=mv(v),max=w.reduce((a,b)=>a>b?a:b);v=w.map(x=>x*S/max);if(v.some(x=>x<=0n))throw Error("zero vector")}
 let w=mv(v),Q=10n**50n,P=w.map((x,i)=>x*Q/v[i]).reduce((a,b)=>a<b?a:b);
 let U=w.map((x,i)=>(x*Q+v[i]-1n)/v[i]).reduce((a,b)=>a>b?a:b);
 let D=10n**18n,lo=1571689807218387522n,hi=2n*D;while(hi-lo>1n){let m=(lo+hi)/2n;if(m**15n*Q<P*D**15n)lo=m;else hi=m}
 let startup=Array.from({length:n},(_,i)=>i<2?1n:0n);let K=0;while(startup.some(x=>x===0n)&&K<100){startup=mv(startup);K++}if(startup.some(x=>x===0n))throw Error("startup");
 let scale=v.map((x,i)=>(x+startup[i]-1n)/startup[i]).reduce((a,b)=>a>b?a:b);
 // finite k satisfying Bernoulli: (1+k*delta) (v0+v1) D^(15K+2) > scale * lo^(15K+2)
 let deltaNum=P*D**15n-Q*lo**15n,deltaDen=Q*lo**15n;
 let left=(v[0]+v[1])*D**BigInt(15*K+2),right=scale*lo**BigInt(15*K+2);
 let kfinite=right>=left?((right-left)*deltaDen)/(left*deltaNum)+1n:0n;
 if(!((deltaDen+kfinite*deltaNum)*left>deltaDen*right))throw Error("finite inequality");
 return {candidates:k,pairConflicts:pairs,tripleConflicts:triples,baseChecks,trials:1000,selected:additions.length,additions,weightDiagnostic:bestScore,cert:{v:v.map(String),P:String(P),Q:String(Q),U:String(U),qnum:String(lo),qden:String(D),K,scale:String(scale),finiteExponent:String(kfinite),finiteWalkLength:String(kfinite+BigInt(K)),finiteCoordinates:String(15n*(kfinite+BigInt(K))+2n)},totalWords:base.length+additions.length};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(optimize(fs.readFileSync(process.argv[2],'utf8'),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2))}
module.exports={optimize};
