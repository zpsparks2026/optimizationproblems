// Node.js, no dependencies. Optional pinned L48/L49 JSON arguments.
function enumerate(){
 const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
 const edges=n=>{let z=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)z.push([i,j]);return z};
 const template=[[0,4],[0,5],[0,6],[1,2],[1,3],[1,5],[1,6],[2,3],[2,4],[2,6],[3,4],[3,5]];
 const index=new Map(edges(7).map(([i,j],k)=>[`${i},${j}`,k])), orbit=new Set();
 function perm(a,b){if(!b.length){let m=0;for(const [i,j] of template){const x=a[i],y=a[j];m|=1<<index.get(`${Math.min(x,y)},${Math.max(x,y)}`)}orbit.add(m);return}for(const x of b)perm([...a,x],b.filter(y=>y!==x))}
 perm([],Array.from({length:7},(_,i)=>i));
 const result=[];
 for(let n=0;n<=7;n++){
  const E=edges(n),counts=Array(E.length+1).fill(0);let max=-1,matched=0;const g=new Int32Array(n);
  for(let mask=0;mask<2**E.length;mask++){
   g.fill(0);for(let j=0;j<E.length;j++)if(mask&(1<<j)){const [u,v]=E[j];g[u]|=1<<v;g[v]|=1<<u}
   let ok=true;const dm=new Int32Array(n);
   for(let i=0;i<n&&ok;i++){
    if(pc(g[i])>4){ok=false;break}
    for(let j=i+1;j<n;j++){
     const co=g[i]&g[j],k=pc(co);if(k>2){ok=false;break}
     if(k===2){const l=31-Math.clz32(co&-co);if(g[l]&(co&~(1<<l))){if((g[i]&(1<<j))||++dm[i]>1||++dm[j]>1){ok=false;break}}}
    }
    if(!ok)break;
    let left=g[i];while(left){let todo=left&-left,seen=0,sum=0;while(todo){const bit=todo&-todo;todo^=bit;if(seen&bit)continue;seen|=bit;const v=31-Math.clz32(bit),adj=g[v]&g[i];sum+=pc(adj);todo|=adj&~seen}if(sum>=2*pc(seen)){ok=false;break}left&=~seen}
   }
   if(!ok)continue;
   const e=pc(mask);counts[e]++;max=Math.max(max,e);
   if(n===7&&e===12){if(!orbit.has(mask))throw Error("unexpected extremal graph");matched++}
  }
  if(max!==[0,0,1,3,5,7,9,12][n])throw Error("wrong maximum");
  if(n===7&&matched!==orbit.size)throw Error("orbit mismatch");
  for(let k=0;k<=n;k++){const e=[0,0,1,3,5,7,9,12][k],b=k*(k-1)/2;if(42*e>33*k+13*b)throw Error("global cut");if(5*(k===7?11:e)>5*k+b)throw Error("generic cut")}
  result.push({n,graphs:2**E.length,max,extremal_count:counts[max],counts,matched})
 }
 return {result,orbit:orbit.size};
}
function replay(inputs){
 const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], witness=[];
 for(const [name,j] of inputs){
  const bins={};
  for(const atom of j.support){let G=Array.from({length:4},()=>Array(4).fill(j.den));for(let i=0;i<6;i++){const [a,b]=pairs[i];G[a][b]=G[b][a]=atom[i]}
   for(const [u,v] of pairs){const t=G[u][v];if(t<=0)continue;const [z,w]=[0,1,2,3].filter(k=>k!==u&&k!==v);const B=k=>Number(2*G[u][k]===j.den&&2*G[v][k]===j.den),a=B(z),b=B(w),e=Number(2*G[z][w]===j.den);
    const T=BigInt(t),D=BigInt(j.den);const poly=-19n*T**3n-9n*T*T*D+3n*T*D*D+D**3n;if(!poly)continue;
    const k=5*(a+b)+(j.N-3)*(1-5*e)*a*b;bins[t]=(bins[t]||0n)+BigInt(atom[6])*BigInt(k);
   }
  }
  witness.push({name,atoms:j.support.length,negative:Object.entries(bins).filter(([_,v])=>v<0n).map(([k,v])=>[k,v.toString()]),bins:Object.fromEntries(Object.entries(bins).map(([k,v])=>[k,v.toString()]))})
 }
 const roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const a of [-1,1])for(const b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;roots.push(v)}
 const G=roots.map(x=>roots.map(y=>x.reduce((s,v,i)=>s+v*y[i],0)));let checked=0,quartets=0,min=Infinity,occupancy={};const N=roots.length;
 for(let u=0;u<N;u++)for(let v=u+1;v<N;v++){if(G[u][v]>1)throw Error("invalid D5");if(G[u][v]!==1)continue;checked++;const rest=Array.from({length:N},(_,i)=>i).filter(i=>i!==u&&i!==v),B=z=>Number(G[u][z]===1&&G[v][z]===1),k=rest.reduce((s,z)=>s+B(z),0);let e=0,L=0;for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++){const z=rest[i],w=rest[j],a=B(z),b=B(w),edge=Number(G[z][w]===1);e+=a*b*edge;L+=5*(a+b)+(N-3)*(1-5*edge)*a*b;quartets++}const gap=5*k+k*(k-1)/2-5*e;if(gap<0||L!==(N-3)*gap)throw Error("bad lift");min=Math.min(min,gap);const ky=`${k},${e}`;occupancy[ky]=(occupancy[ky]||0)+1}
 return {witness,D5:{checked,quartets,min,occupancy}}
}
const fs=require('fs');console.log(JSON.stringify({enumeration:enumerate(),replay:replay(process.argv.slice(2).map((p,i)=>[['L48','L49'][i],JSON.parse(fs.readFileSync(p,'utf8'))]))},null,2));
