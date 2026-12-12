// Reproduce four positive-width counting cuts on the two pinned historical witnesses.
function robustReplay(inputs){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], rows=[[2,1,1],[10,8,3],[5,5,1],[7,8,1]];
 function matrix(atom,den){let G=Array.from({length:4},()=>Array(4).fill(den));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=atom[k]);return G}
 function row(G,den,N,u,v,c,a,b,hn=4999,hd=10000){if(5*G[u][v]<2*den)return 0;const [z,w]=[0,1,2,3].filter(i=>i!==u&&i!==v);const H=i=>Number(hd*G[u][i]>=hn*den&&hd*G[v][i]>=hn*den);const A=H(z),B=H(w),I=Number(hd*G[z][w]>=hn*den);return a*(A+B)+(N-3)*(b-c*I)*A*B}
 const results=inputs.map(([name,j])=>({name,den:j.den,N:j.N,atoms:j.support.length,rows:rows.map(([c,a,b])=>{const bins={};for(const atom of j.support){const G=matrix(atom,j.den);for(const [u,v] of E){const t=G[u][v];if(5*t<2*j.den)continue;const k=row(G,j.den,j.N,u,v,c,a,b);bins[t]=(bins[t]||0n)+BigInt(atom[6])*BigInt(k)}}return {coeff:[c,a,b],bins:Object.fromEntries(Object.entries(bins).map(([k,v])=>[k,v.toString()])),negative:Object.entries(bins).filter(([k,v])=>v<0n).map(([k,v])=>[k,v.toString()])}})}));
 const roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const a of [-1,1])for(const b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;roots.push(v)}
 const G=roots.map(x=>roots.map(y=>x.reduce((s,v,i)=>s+v*y[i],0))),N=40;let pairs=0,quartets=0;const min=rows.map(()=>Infinity);
 for(let u=0;u<N;u++)for(let v=u+1;v<N;v++)if(G[u][v]===1){pairs++;const rest=Array.from({length:N},(_,i)=>i).filter(i=>i!==u&&i!==v),H=z=>Number(G[u][z]===1&&G[v][z]===1),k=rest.reduce((s,z)=>s+H(z),0);let e=0;const sums=rows.map(()=>0);for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++){const z=rest[i],w=rest[j],A=H(z),B=H(w),I=Number(G[z][w]===1);e+=A*B*I;rows.forEach(([c,a,b],idx)=>sums[idx]+=a*(A+B)+(N-3)*(b-c*I)*A*B);quartets++}rows.forEach(([c,a,b],idx)=>{const gap=a*k+b*k*(k-1)/2-c*e;if(gap<0||sums[idx]!==gap*(N-3))throw Error("lift");min[idx]=Math.min(min[idx],gap)})}
 // Boundary sign controls for the exact h and t thresholds, not physical Gram assertions.
 const den=10000;const boundary=[3999,4000,5000].map(t=>[4998,4999,5000].map(h=>{const G=matrix([t,h,h,h,h,h],den);return {t,h,rows:rows.map(([c,a,b])=>row(G,den,43,0,1,c,a,b))}})).flat();if(boundary[0].rows.some(x=>x!==0)||boundary.find(x=>x.t===4000&&x.h===4998).rows.some(x=>x!==0))throw Error("boundary");
 return {results,D5:{pairs,quartets,kernelEvaluations:quartets*rows.length,pairEqualities:pairs*rows.length,min},boundary};
}
const fs=require('fs');console.log(JSON.stringify(robustReplay(process.argv.slice(2).map((p,i)=>[['L48','L49'][i],JSON.parse(fs.readFileSync(p,'utf8'))])),null,2));
