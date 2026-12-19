// Source-linked independent fixed-relation insertion screen; Node.js standard library only.
function screen(raw,cert,offset=0,limit=12){
 const t=raw.trim().split(/\s+/).map(Number);let p=0,n=t[p++],nr=t[p++],R=new Uint8Array(n*n*n);
 const key=(a,b,c)=>(a*n+b)*n+c;
 for(let q=0;q<nr;q++){let a=t[p++],b=t[p++],c=t[p++];if(R[key(a,b,c)])throw Error("duplicate relation");R[key(a,b,c)]=1}
 let ne=t[p++],edges=[],M=Array.from({length:n},()=>Array(n).fill(0));
 for(let q=0;q<ne;q++){let i=t[p++],j=t[p++],k=t[p++],ws=t.slice(p,p+k);p+=k;if(new Set(ws).size!==k||ws.some(w=>w<0||w>=32768)||M[i][j])throw Error("invalid edge");M[i][j]=k;edges.push({i,j,ws})}
 if(p!==t.length)throw Error("trailing tokens");
 const vec=cert.match(/"subEig"\s*:\s*\[([^\]]+)\]/)[1].match(/\d+/g).map(BigInt);
 const P=BigInt(cert.match(/"P_num"\s*:\s*(\d+)/)[1]),Q=BigInt(cert.match(/"Q_den"\s*:\s*(\d+)/)[1]),bn=BigInt(cert.match(/"bound_num"\s*:\s*(\d+)/)[1]),bd=BigInt(cert.match(/"bound_den"\s*:\s*(\d+)/)[1]);
 if(!M.every((row,i)=>Q*row.reduce((s,m,j)=>s+BigInt(m)*vec[j],0n)>=P*vec[i])||!(bn**15n*Q<P*bd**15n))throw Error("arithmetic certificate");
 const right=vec.map(Number),z=Math.max(...right);for(let i=0;i<n;i++)right[i]/=z;let left=Array(n).fill(1);
 for(let k=0;k<120;k++){let l=left.map((_,j)=>left.reduce((s,x,i)=>s+x*M[i][j],0)), mx=Math.max(...l);left=l.map(x=>x/mx)}
 const target=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)target.push({i,j,score:left[i]*right[j]});target.sort((a,b)=>b.score-a.score||a.i-b.i||a.j-b.j);
 const all=32767, eq=(a,b)=>a.i===b.i&&a.j===b.j;
 function forbidden(a,b,c){return R[key(a.i,b.i,c.i)]&&(!R[key(a.j,b.j,c.j)]||(a.j===b.j&&b.j===c.j))}
 const rows=[];
 for(const a of target.slice(offset,offset+limit)){
  let live=new Uint8Array(32768);live.fill(1);let count=32768,old=edges.find(e=>eq(a,e))?.ws??[],pairs=0,subs=0,types=0,repeatTypes=0;
  const kill=x=>{if(live[x]){live[x]=0;count--}};
  for(const x of old)kill(x);
  // Two occurrences of the new word, one old word: IE(x,x,z) iff x subset z.
  for(const b of edges)if(forbidden(a,a,b)){repeatTypes++;for(const z of b.ws){for(let s=z;;s=(s-1)&z){kill(s);subs++;if(!s)break}if(!count)break}if(!count)break}
  const todo=[];
  if(count)for(let i=0;i<edges.length;i++)for(let j=i;j<edges.length;j++)if(forbidden(a,edges[i],edges[j]))todo.push([edges[i],edges[j]]);
  todo.sort((u,v)=>v[0].ws.length*v[1].ws.length-u[0].ws.length*u[1].ws.length);
  // Exactly one occurrence of the new word: every compatible completion of old y,z.
  outer:for(const [b,c] of todo){types++;for(let iy=0;iy<b.ws.length;iy++){const y=b.ws[iy];for(let iz=eq(b,c)?iy:0;iz<c.ws.length;iz++){let z=c.ws[iz];pairs++;let base=y&z,free=all^(y|z);for(let s=free;;s=(s-1)&free){kill(base|s);subs++;if(!s)break}if(!count)break outer}}}
  let survivors=[];for(let i=0;i<32768;i++)if(live[i])survivors.push(i);
  // Direct scan on each survivor, independent of subset enumeration.
  for(const x of survivors){for(const b of edges)if(forbidden(a,a,b))for(const z of b.ws)if((x&z)===x)throw Error("repeated new control failed");for(const [b,c] of todo)for(const y of b.ws)for(const z of c.ws)if(((x&y)===(x&z))&&((x&y)===(y&z)))throw Error("one new control failed")}
  rows.push({edge:[a.i,a.j],existing:old.length,rank:offset+rows.length,score:a.score,repeatTypes,typesProcessed:types,totalPairTypes:todo.length,pairs,subsetIterations:subs,survivorCount:survivors.length,survivors});
 }
 return {n,nr,ne,words:edges.reduce((s,e)=>s+e.ws.length,0),offset,limit,rows};
}
if(require.main===module){const fs=require('fs'),crypto=require('crypto');const [a,c,off='0',lim='12']=process.argv.slice(2);const raw=fs.readFileSync(a),cert=fs.readFileSync(c);function git(b){return crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')}if(git(raw)!=='7d3caca28a86bf673a0fb9f4abc5d0522870a11b'||git(cert)!=='5f70ab7cca2fa43c16c5cd8c715493889a3ea47e')throw Error('source pin mismatch');console.log(JSON.stringify(screen(raw.toString(),cert.toString(),Number(off),Number(lim)),null,2))}
module.exports={screen};
