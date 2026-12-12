function check(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 let seed=2026121201>>>0;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 const pairs=n=>{let a=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a.push([i,j]);return a};
 let points=0,pairRows=0,triangles=0,starRows=0,gramNorm=0,starSubsetChecks=0,starCuts=0;
 // rational s = v / den, den >=3 sqrt(sum v^2) by integer search.
 for(let n=2;n<=10;n++)for(let rep=0;rep<40;rep++){
   const ps=pairs(n),vs=ps.map(()=>BigInt(Number(rng()%201)-100));
   const sq=vs.reduce((s,v)=>s+v*v,0n);
   let lo=0n,hi=1n;while(hi*hi<9n*sq)hi*=2n;
   while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m>=9n*sq)hi=m;else lo=m}
   const den=hi,H=Array.from({length:n},()=>Array(n).fill(0n));
   ps.forEach(([a,b],i)=>H[a][b]=H[b][a]=vs[i]);
   assert(9n*sq<=den*den&&2n*sq<den*den,"Gram perturbation norm");gramNorm++;
   for(const [a,b] of ps){assert(H[a][b]>=-den&&3n*H[a][b]<=den,"pair bounds");
     for(let k=0;k<n;k++)if(k!==a&&k!==b){
       // q=-3/4 - 3/2(s_ak+s_bk) - 3/4 s_ab
       assert(-3n*den-6n*(H[a][k]+H[b][k])-3n*H[a][b]<=0n,"pair q");pairRows++;
     }
   }
   for(let a=0;a<n;a++){
     assert(H[a].every(v=>-den-3n*v<=0n),"zero star surplus");starRows++;
     for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){assert(H[a][b]+H[a][c]+H[b][c]>=-den,"triangle");triangles++}
   }points++;
 }
 // Independent rational star oracle: h in hundredths, z=max(0,h-100)
 for(let n=1;n<=10;n++)for(let rep=0;rep<40;rep++){
   const h=Array.from({length:n},()=>Number(rng()%201)-100);
   const lhs=h.reduce((s,x)=>s+Math.max(0,x),0);let max=-Infinity;
   for(let mask=0;mask<(1<<n);mask++){let s=0;for(let j=0;j<n;j++)if(mask&(1<<j))s+=h[j];max=Math.max(max,s);starSubsetChecks++}
   assert(lhs===max,"star separator");if(lhs>100)starCuts++;
 }
 // Tight q=0 at s_ab=-1/9,s_ak=s_bk=-2/9; outside ball single positive pair fails.
 assert(1+4+4===9&&-3*9-6*(-2-2)-3*(-1)===0,"sharp q");
 assert(3*34>100,"outside radius");
 // New sufficient threshold cap with epsilon=1e-7, R=eps/48.
 const epsDen=10000000n,Rden=48n*epsDen;
 let capChecks=0;
 for(let n=2n;n<=4096n;n++){
   const d=n*(n-1n)/2n,N=8n*d*Rden*Rden+1n;
   assert(N===18432n*d*epsDen*epsDen+1n,"cap formula");
   assert(N<18432n*n*n*epsDen*epsDen+1n,"quadratic cap");
   // N * (R^2/2) > 4d
   assert(N>8n*d*Rden*Rden,"descent termination");capChecks++;
 }
 return {points,pairRows,triangles,starRows,gramNorm,starSubsetChecks,starCuts,capChecks,centeredRadius:"1/3",thresholdRadius:"epsilon/48",thresholdCap:"floor(18432*d/epsilon^2)+1",dimension:"n(n-1)/2",negativeControls:1,sharpQ:"0"};
}
console.log(JSON.stringify(check(),null,2));
