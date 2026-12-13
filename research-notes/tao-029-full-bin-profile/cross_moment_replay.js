'use strict';
function transfer(returnColumns=false){
 const ck=(x,s)=>{if(!x)throw Error(s)}, choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a};
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 const strong=[870,900,950,970,990,995,1000];
 function type(p,D){let r=0;for(const t of strong)if(1000n*p<=-BigInt(t)*D)r++;return r}
 function cols(p,D,N){
  ck(p.length===6&&p.every(x=>typeof x==="bigint"&&x>=-D&&2n*x<=D)&&D>0n&&Number.isSafeInteger(N)&&N>=4,"input");
  const r=p.map(x=>type(x,D)),h=p.map(x=>5000n*x<=-4312n*D),k=h.filter(Boolean).length;
  for(let i=0;i<6;i++)if(r[i])for(let j=0;j<6;j++)if(i!==j&&h[j]&&E[i].some(x=>E[j].includes(x)))throw Error("nonisolated strong edge");
  const w2=2n*choose(N,2),w3=3n*choose(N,3),w4=12n*choose(N,4),nn=BigInt(N),q0=(5n*nn-nn*nn)*D*D;
  const km=Array(7).fill(0n),qm=Array(7).fill(0n);
  for(let i=0;i<6;i++)if(r[i]){
   const b=r[i]-1;km[b]+=w2+w4*BigInt(k-1);
   qm[b]+=q0*w2;
   for(let j=0;j<6;j++){let a=i===j?w2:E[i].some(x=>E[j].includes(x))?w3:w4;qm[b]+=10n*a*p[j]*p[j]}
  }return {km,qm}
 }
 if(returnColumns)return cols;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const lcm=(a,b)=>a/gcd(a,b)*b;
 function verify(G,D,tag){
  const n=G.length;let K=0n,B=0n,qs=0n,m=Array(7).fill(0n);
  let used=new Set();for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const x=G[i][j];ck(x>=-D&&2n*x<=D,"non-code");
   if(5000n*x<=-4312n*D)K++;
   let t=type(x,D);if(t){ck(!used.has(i)&&!used.has(j),"strong matching");used.add(i);used.add(j);m[t-1]++;B++}
   qs+=x*x
  }
  let nn=BigInt(n),Q=(5n*nn-nn*nn)*D*D+10n*qs,scale=12n*choose(n,4),a=Array(7).fill(0n),b=Array(7).fill(0n),quad=0,overlap=[0,0,0];
  ck(Q>=0n,"physical Q");
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++){
   let v=[i,j,k,l],p=E.map(([s,t])=>G[v[s]][v[t]]);let c=cols(p,D,n);quad++;
   for(let r=0;r<7;r++){a[r]+=c.km[r];b[r]+=c.qm[r]}
   for(let s=0;s<6;s++)if(type(p[s],D))for(let t=0;t<6;t++)overlap[s===t?0:E[s].some(x=>E[t].includes(x))?1:2]++;
  }
  for(let r=0;r<7;r++){ck(a[r]===scale*K*m[r],"K*m transfer");ck(b[r]===scale*Q*m[r],"Q*m transfer")}
  ck(a.reduce((x,y)=>x+y,0n)===scale*K*B,"KB complement");ck(b.reduce((x,y)=>x+y,0n)===scale*Q*B,"QB complement");
  return {tag,n,quartets:quad,K:String(K),B:String(B),Qscaled:String(Q),D:String(D),m:m.map(String),overlap,identities:16}
 }
 let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let s of [-1,1])for(let t of [-1,1]){let a=Array(5).fill(0);a[i]=s;a[j]=t;roots.push(a)}
 let g=roots.map(x=>roots.map(y=>BigInt(x.reduce((s,z,i)=>s+z*y[i],0))));let results=[verify(g,2n,"D5")];
 for(let a of [4,5,7,9,15,21,0]){
  const b=1n,A=BigInt(a),den=a===0?1n:A*A+b*b,weakden=241n,L=lcm(den,weakden),u=L/den,w=L/weakden;
  const V=[[L,0n,0n,0n,0n],[a===0?-L:-(A*A-b*b)*u,a===0?0n:2n*A*b*u,0n,0n,0n],[0n,0n,L,0n,0n],[0n,0n,-209n*w,120n*w,0n],[0n,0n,0n,0n,L],[0n,0n,0n,0n,-L]];
  let G=V.map(x=>V.map(y=>x.reduce((s,z,i)=>s+z*y[i],0n)));ck(G.every((r,i)=>r[i]===L*L),"norm");results.push(verify(G,L*L,"bin "+a))
 }
 let rejected=0;for(const [p,D,N] of [[[ -9n,-9n,0n,0n,0n,0n],10n,43],[[0n,0n,0n,0n,0n,2n],1n,43],[[0n],1n,43]]){try{cols(p,D,N)}catch{rejected++}}ck(rejected===3,"negative controls");
 return {results,quartets:results.reduce((s,x)=>s+x.quartets,0),identities:results.reduce((s,x)=>s+x.identities,0),overlap:results.reduce((s,x)=>s.map((a,i)=>a+x.overlap[i]),[0,0,0]),rejected}
}
if(require.main===module)console.log(JSON.stringify(transfer(),null,2));
module.exports={replay:()=>transfer(),columns:transfer(true)};
