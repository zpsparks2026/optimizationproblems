"use strict";
// Exact integer endpoints, common denominator D; edge order 01 02 03 12 13 23.
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const D=100n;
const idx=(i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
const requireOK=(b,m)=>{if(!b)throw Error(m)};
const det=A=>{if(A.length===0)return 1n;let d=0n;for(let j=0;j<A.length;j++)if(A[0][j]!==0n)d+=(j%2?-1n:1n)*A[0][j]*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j)));return d};
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const fraction=(a,b)=>{if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
function rankOne(B){
 let best=[1n,1n],count=0,positive=0,singular=0,nonpositive=0;
 for(let mask=1;mask<16;mask++){
  const I=[0,1,2,3].filter(i=>mask&(1<<i)),k=I.length;
  for(let bits=0;bits<(1<<(k-1));bits++){
   const s=I.map((_,i)=>i===0?1:(bits&(1<<(i-1))?-1:1));
   let A=I.map((i,a)=>I.map((j,b)=>i===j?D:(s[a]===s[b]?B[idx(i,j)][1]:-B[idx(i,j)][0])));
   A=A.map(row=>[...row,-1n]);A.push([...I.map(()=>1n),0n]);
   let den=det(A);count++;if(!den){singular++;continue}
   const nums=Array.from({length:k+1},(_,j)=>det(A.map((row,i)=>row.map((x,z)=>z===j?(i===k?1n:0n):x))));
   if(den<0n){den=-den;for(let j=0;j<nums.length;j++)nums[j]=-nums[j]}
   if(nums.slice(0,k).some(x=>x<=0n)){nonpositive++;continue}
   positive++;
   if(nums[k]*best[1]<best[0]*den*D)best=fraction(nums[k],den*D);
  }
 }
 requireOK(count===40,"support count");return {best,positive,singular,nonpositive};
}
const parts=[[0,1,2,3],[0,2,1,3],[0,3,1,2]];
const cap=(s,p)=>s===1?p[1]:-p[0];
function rankTwo(B){
 let best=null;
 for(const [p,q,u,v] of parts)for(const s of [-1,1])for(const t of [-1,1])for(const w of [-1,1]){
  const z=-s*t*w;
  const A0=-cap(s,B[idx(p,u)])-cap(z,B[idx(q,v)]);
  const B0=-cap(t,B[idx(p,v)])-cap(w,B[idx(q,u)]);
  const a=A0>0n?A0:0n,b=B0>0n?B0:0n;
  const gap=4n*D*D-a*a-b*b;
  if(best===null||gap<best.gap)best={gap,a,b,p,q,u,v,s,t,w,z};
 }
 return best;
}
function checkVertices(B,c){
 const {p,q,u,v,s,t,w,z,a,b,gap}=c;
 const f=[0n,0n,0n,0n],g=f.slice();
 f[p]=g[q]=2n*D;f[u]=BigInt(s)*a;f[v]=BigInt(t)*b;g[u]=BigInt(w)*b;g[v]=BigInt(z)*a;
 let max=null;
 for(let mask=0;mask<64;mask++){
  let n=D*[...f,...g].reduce((x,y)=>x+y*y,0n);
  E.forEach(([i,j],k)=>{n+=2n*(f[i]*f[j]+g[i]*g[j])*B[k][(mask>>k)&1]});
  if(max===null||n>max)max=n;
 }
 requireOK(max===2n*D*gap,"exact endpoint mismatch");
 return 64;
}
function run(){
 const narrow=[[-80,-80],[-100,50],[50,50],[-80,-80],[-100,50],[-80,-80]].map(p=>p.map(BigInt));
 const wide=[[-81,-80],[-100,50],[49,50],[-81,-80],[-100,50],[-81,-80]].map(p=>p.map(BigInt));
 const one=rankOne(narrow),two=rankTwo(wide);
 requireOK(one.best[0]>0n&&two.gap<0n,"strict separation counterexample");
 let vertexChecks=checkVertices(wide,two),seed=29;
 const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 let counts={rankOne:0,rankTwo:0,both:0,rankTwoOnly:0};
 for(let i=0;i<400;i++){
  const B=E.map(()=>{let a=rnd(151)-100,b=rnd(36);return [BigInt(Math.max(-100,a-b)),BigInt(Math.min(50,a+b))]});
  const x=rankOne(B).best[0]<0n,y=rankTwo(B);
  if(x)counts.rankOne++;
  if(y.gap<0n){counts.rankTwo++;vertexChecks+=checkVertices(B,y);if(x)counts.both++;else counts.rankTwoOnly++}
 }
 // D5 roots: integer vectors of length sqrt(2); normalized dot is integer / 2.
 const roots=[];
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let s of [-1,1])for(let t of [-1,1]){
  let x=[0,0,0,0,0];x[i]=s;x[j]=t;roots.push(x)
 }
 requireOK(roots.length===40,"D5 size");
 let d5Pairs=0;
 for(let i=0;i<40;i++)for(let j=i+1;j<40;j++){
  requireOK(roots[i].reduce((s,x,k)=>s+x*roots[j][k],0)<=1,"D5 dot");d5Pairs++;
 }
 for(let m=0;m<500;m++){
  const I=[];while(I.length<4){let i=rnd(40);if(!I.includes(i))I.push(i)}
  const B=E.map(([i,j])=>{const a=50*roots[I[i]].reduce((s,x,k)=>s+x*roots[I[j]][k],0);return [BigInt(Math.max(-100,a-rnd(30))),BigInt(Math.min(50,a+rnd(30)))]});
  requireOK(rankTwo(B).gap>=0n,"physical false exclusion");
 }
 const boundary=E.map(()=>[-100n,50n]);requireOK(rankTwo(boundary).gap>=0n,"full box control");
 return {narrowRankOne:one,wideRankTwo:two,wideUpper:fraction(two.gap,2n*D*D),counts,vertexChecks,d5Pairs,physicalBoxes:500,fullBoxControl:true};
}
if(typeof module!=="undefined")module.exports={rankOne,rankTwo,checkVertices,run};
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(run(),(_,v)=>typeof v==="bigint"?v.toString():v,2));
