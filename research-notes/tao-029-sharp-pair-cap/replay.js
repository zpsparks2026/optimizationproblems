'use strict';
const fs=require('fs');
function run(witnesses){
 const B=BigInt,check=(v,m)=>{if(!v)throw Error(m)};
 function capQ(n,d){
  if(n>d)return 0;if(4n*n>3n*d)return 1;if(3n*n>2n*d)return 2;if(8n*n>5n*d)return 3;if(2n*n>d)return 4;
  if(4n*n<=d)return 9;if(32n*n*n-32n*n*d+7n*d*d>=0n)return 8;
  if(64n*n*n*n-144n*n*n*d+96n*n*d*d-19n*d*d*d<=0n)return 7;return 6;
 }
 function q(t,D,a,b,H){t=B(t);D=B(D);a=B(a);b=B(b);H=B(H);return [D*(D*(a*a+b*b)-2n*t*a*b),H*H*(D*D-t*t)]}
 function cap(t,D,a,b,H){if(t===-D)return 0;return capQ(...q(t,D,a,b,H))}
 function capS(n,d){if(n>d)return 0;if(n===d)return 1;const x=d-2n*n,y=2n*(d-n);
  if(x< -y)return 1;if(2n*x< -y)return 2;if(3n*x< -y)return 3;if(x<0n)return 4;
  if(3n*x>=y)return 9;if((7n*x+y)**2n>=8n*y*y)return 8;
  if(3n*x*x*x-9n*x*x*y-3n*x*y*y+y*y*y<=0n)return 7;return 6;
 }
 let grid=0,strict=0,monotone=0,counts=Array(10).fill(0);
 for(let t=-100;t<=50;t++)for(let a=40;a<=50;a++)for(let b=40;b<=50;b++){
  const M=cap(t,100,a,b,100);grid++;counts[M]++;
  if(t>-100)check(M===capS(...q(t,100,a,b,100)),"independent s threshold");
  check(M===cap(t,100,b,a,100),"symmetry");
  const old=cap(t,100,Math.min(a,b),Math.min(a,b),100);check(M<=old,"asymmetric dominance");if(M<old)strict++;
  if(t<50){check(M<=cap(t+1,100,a,b,100),"t monotonic");monotone++}
  if(a<50){check(M>=cap(t,100,a+1,b,100),"a monotonic");monotone++}
  if(b<50){check(M>=cap(t,100,a,b+1,100),"b monotonic");monotone++}
 }
 const boundaries=[[1,1,1],[3,4,2],[2,3,3],[5,8,4],[1,2,6],[1,4,9],[3232,10000,8],[3233,10000,7],[3669,10000,7],[3670,10000,6]];
 for(const [n,d,m] of boundaries)check(capQ(B(n),B(d))===m,`boundary ${n}/${d}`);
 let derivative=0;
 for(let t=-40;t<=50;t++)for(let h=40;h<=50;h++){
  const T=B(t),H=B(h),d=50n-H;
  check((10000n-8n*H*H)*(100n-T)+3n*d*d*(100n+T)<0n,"derivative margin");
  if(t>=0)check(2n*H*100n-5000n-T*(100n-H)>=0n,"derivative ratio");derivative++;
 }
 const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
 const thresholds=[[40,40],[40,45],[40,50],[45,45],[45,50],[50,50]];
 let hist=[];
 for(const [label,w] of witnesses){
  let rows=[];
  for(const [a,b] of thresholds){
   const bins={};
   for(const row of w.support){
    const G=Array.from({length:4},()=>Array(4).fill(w.den));pairs.forEach(([i,j],k)=>G[i][j]=G[j][i]=row[k]);
    for(const [i,j] of pairs)for(const [u,v] of [[i,j],[j,i]]){
     const t=G[u][v],M=cap(t,w.den,a,b,100),z=[0,1,2,3].filter(k=>k!==u&&k!==v);
     const x=z.map(k=>+(100*G[u][k]>=a*w.den&&100*G[v][k]>=b*w.den));
     const f=2*M-(w.N-2)*(x[0]+x[1]),g=(M-1)*(x[0]+x[1])-2*(w.N-3)*x[0]*x[1];
     const k=String(t);if(!bins[k])bins[k]=[0n,0n];bins[k][0]+=B(f)*B(row[6]);bins[k][1]+=B(g)*B(row[6]);
    }
   }
   rows.push({threshold:[a,b],negative_first:Object.values(bins).filter(v=>v[0]<0n).length,negative_second:Object.values(bins).filter(v=>v[1]<0n).length,negative_bins:Object.fromEntries(Object.entries(bins).filter(([k,v])=>v[0]<0n||v[1]<0n).map(([k,v])=>[k,v.map(String)]))});
  }
  hist.push({label,atoms:w.support.length,den:w.den,weights_den:w.weights_den,rows});
 }
 const roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const a of [-1,1])for(const b of [-1,1]){let v=Array(5).fill(0);v[i]=a;v[j]=b;roots.push(v)}
 const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0),G=roots.map(v=>roots.map(w=>dot(v,w)));
 let ordered=0,quartets=0,equalities=0,sharp=0;
 for(const [a,b] of thresholds)for(let u=0;u<40;u++)for(let v=0;v<40;v++)if(u!==v){
  const t=G[u][v],M=cap(t,2,a,b,100);check(t<=1,"D5 valid");
  const rest=Array.from({length:40},(_,i)=>i).filter(i=>i!==u&&i!==v),ind=rest.map(k=>+(100*G[u][k]>=2*a&&100*G[v][k]>=2*b)),k=ind.reduce((a,b)=>a+b,0);
  check(k<=M,"D5 cap");if(k===M)sharp++;ordered++;
  let A=0,C=0;
  for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++){A+=2*M-38*(ind[i]+ind[j]);C+=(M-1)*(ind[i]+ind[j])-74*ind[i]*ind[j];quartets++}
  check(A===38*37*(M-k),"first transfer");check(C===37*k*(M-k),"second transfer");check(A>=0&&C>=0,"D5 sign");equalities+=2;
 }
 return {grid,strict,monotone,counts,derivative,boundaries:boundaries.length,hist,D5:{roots:40,ordered,quartets,equalities,sharp},examples:[[25,40,40],[25,40,50],[50,40,40],[50,40,50],[50,50,50]].map(([t,a,b])=>({t,a,b,M:cap(t,100,a,b,100)}))};
}
const inputs=process.argv.slice(2).map(p=>[require('path').basename(p),JSON.parse(fs.readFileSync(p,'utf8'))]); if(inputs.length!==2)throw Error('provide pinned L48 and L49 inputs');
console.log(JSON.stringify(run(inputs),null,2));
