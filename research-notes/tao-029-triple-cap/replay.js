function replay(ws){
const H=2000n,h=859n,h0=858n,levels=[859n,900n,950n,1000n],A=[859n,930n,1000n],pts=[];for(const a of A)for(const b of A)for(const c of A)pts.push([a,b,c]);
const assert=(v,m)=>{if(!v)throw Error(m)};
let checked=0,equal=0;
for(const u of levels)for(const v of levels)for(const w of levels){
const adj=[[H*H-w*w,v*w-H*u,u*w-H*v],[v*w-H*u,H*H-v*v,u*v-H*w],[u*w-H*v,u*v-H*w,H*H-u*u]];
const det=H*adj[0][0]+u*adj[0][1]+v*adj[0][2],D=H*det;
const p=(a,b)=>a.reduce((s,x,i)=>s+b.reduce((t,y,j)=>t+x*adj[i][j]*y,0n),0n);
let x=p([h,h,h],[h,h,h]),sn=D/2n-x,sd=D-x;assert(sn>0n&&sd>0n,"s positive");let vls=pts.map(a=>[a,D-p(a,a)]);
for(const [a,da] of vls)for(const [b,db] of vls){let n=D/2n-p(a,b);assert(da>0n&&db>0n,"residual");assert(n<0n||n*n*sd*sd<=sn*sn*da*db,"monotonicity");if(n>=0n&&n*n*sd*sd===sn*sn*da*db)equal++;checked++;}
}
const endpoint=t=>{const sn=H*H-3n*t*t,sd=2n*H*H-3n*t*t;return {num:sn.toString(),den:sd.toString(),circle:(5n*sd*sd-(4n*sn+sd)**2n).toString()}};
const ep=endpoint(h),bad=endpoint(h0);assert(BigInt(ep.circle)>0n&&BigInt(bad.circle)<0n,"endpoint controls");
assert(113041n*1108000000n>416077733n*285500n,"derivative margin");assert(429n*929n>375000n,"edge acute");
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],out=[];
for(const w of ws){let T=0n,K=0n;for(const row of w.support){let a=Array.from({length:4},()=>Array(4).fill(false));for(let i=0;i<6;i++){let [u,v]=E[i];a[u][v]=a[v][u]=BigInt(row[i])*H>=h*BigInt(w.den);}let n=0;for(let i=0;i<4;i++){let q=[0,1,2,3].filter(j=>i!==j);if(a[q[0]][q[1]]&&a[q[0]][q[2]]&&a[q[1]][q[2]])n++}T+=BigInt(n)*BigInt(row[6]);if(n===4)K+=BigInt(row[6]);}
let gap=4n*T-4n*BigInt(w.N-3)*K;assert(gap<0n,"historical rejection");out.push({atoms:w.support.length,T:T.toString(),K:K.toString(),gap:gap.toString(),den:w.weights_den});}
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const a of [-1,1])for(const b of [-1,1]){let v=Array(5).fill(0);v[i]=a;v[j]=b;V.push(v)}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),e=V.map(a=>V.map(b=>dot(a,b)===1));let triangles=0,k4x4=0,freq={},pairs=0;
for(let a=0;a<40;a++)for(let b=a+1;b<40;b++){assert(dot(V[a],V[b])<=1,"D5 code");pairs++;for(let c=b+1;c<40;c++){if(!(e[a][b]&&e[a][c]&&e[b][c]))continue;triangles++;let ns=V.map((_,i)=>i).filter(i=>e[a][i]&&e[b][i]&&e[c][i]);assert(ns.length<=4,"cap");let m=0;for(let i=0;i<ns.length;i++)for(let j=i+1;j<ns.length;j++)if(e[ns[i]][ns[j]])m++;assert(m<=Math.max(0,ns.length-1),"path edge cap");freq[ns.length]=(freq[ns.length]||0)+1;k4x4+=ns.length;}}
return {checked,equal,endpoint:ep,negativeControl:bad,witnesses:out,D5:{pairs,triangles,freq,K4:k4x4/4}};
}
const fs=require('fs');
console.log(JSON.stringify(replay(process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2));
