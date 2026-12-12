// Exact integer replay; node cut_replay.js L48_WITNESS.json L49_WITNESS.json
const fs=require('fs');
function run(inputs){
 const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], thresholds=[[1,3],[3,8],[2,5],[1,2]];
 const eligible=(t,den,hn,hd)=>t*(hd+3*hn)>den*(hd-3*hn);
 const witness=inputs.map(([name,j])=>({name,atoms:j.support.length,rows:thresholds.map(([hn,hd])=>{let by={};for(const atom of j.support){let G=Array.from({length:4},()=>Array(4).fill(j.den));for(let i=0;i<6;i++){const [a,b]=pairs[i];G[a][b]=G[b][a]=atom[i]}for(const [u,v] of pairs){const t=G[u][v];if(!eligible(t,j.den,hn,hd))continue;const [z,w]=[0,1,2,3].filter(a=>a!==u&&a!==v);const B=k=>Number(G[u][k]*hd>=hn*j.den&&G[v][k]*hd>=hn*j.den);const a=B(z),b=B(w),e=Number(G[z][w]*hd>=hn*j.den);const k=a+b+(j.N-3)*(2-3*e)*a*b;by[t]=(by[t]||0n)+BigInt(atom[6])*BigInt(k)}}return {h:`${hn}/${hd}`,bins:Object.fromEntries(Object.entries(by).map(([k,v])=>[k,v.toString()])),negative:Object.entries(by).filter(([k,v])=>v<0n).map(([k,v])=>[k,v.toString()])}})}));
 const roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const a of [-1,1])for(const b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;roots.push(v)}
 const G=roots.map(x=>roots.map(y=>x.reduce((s,v,i)=>s+v*y[i],0)));const N=roots.length;let pairCount=0;for(let u=0;u<N;u++)for(let v=u+1;v<N;v++){if(G[u][v]>1)throw Error("invalid D5");pairCount++}
 const d5=thresholds.map(([hn,hd])=>{let checked=0,minGap=Infinity,maxCommon=0,quartets=0;for(let u=0;u<N;u++)for(let v=u+1;v<N;v++){if(!eligible(G[u][v],2,hn,hd))continue;checked++;const others=Array.from({length:N},(_,i)=>i).filter(i=>i!==u&&i!==v);const B=z=>Number(G[u][z]*hd>=2*hn&&G[v][z]*hd>=2*hn);const k=others.reduce((s,z)=>s+B(z),0);let e=0,sum=0;for(let i=0;i<others.length;i++)for(let j=i+1;j<others.length;j++){const z=others[i],w=others[j],a=B(z),b=B(w),edge=Number(G[z][w]*hd>=2*hn);e+=a*b*edge;sum+=a+b+(N-3)*(2-3*edge)*a*b;quartets++}const gap=k*k-3*e;if(gap<0||sum!==(N-3)*gap)throw Error("failed D5 control");minGap=Math.min(minGap,gap);maxCommon=Math.max(maxCommon,k)}return {h:`${hn}/${hd}`,eligiblePairs:checked,quartetChecks:quartets,minGap,maxCommon}});
 return {pairCount,witness,d5};
}
console.log(JSON.stringify(run(process.argv.slice(2).map((p,i)=>[["L48","L49"][i],JSON.parse(fs.readFileSync(p,"utf8"))])),null,2));
