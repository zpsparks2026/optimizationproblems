function verify(){
const assert=(x,m)=>{if(!x)throw Error(m)}, dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0);
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let r=Array(5).fill(0);r[i]=a;r[j]=b;R.push(r)}
assert(R.length===40,"root count");let hist={};for(let i=0;i<40;i++)for(let j=i+1;j<40;j++){let t=dot(R[i],R[j]);hist[t]=(hist[t]||0)+1;assert(t<=1,"root pair")}
function rank(rows){let a=rows.map(r=>r.map(BigInt));let k=0;for(let i=0;i<5;i++){let j=a.findIndex((r,j)=>j>=k&&r[i]!==0n);if(j<0)continue;[a[k],a[j]]=[a[j],a[k]];for(let h=k+1;h<a.length;h++){let u=a[h][i],v=a[k][i];if(u!==0n)a[h]=a[h].map((x,l)=>v*x-u*a[k][l])}k++}return k}
function fullGraph(rows){let adj=Array.from({length:5},()=>[]);for(let r of rows){let [i,j]=r.map((x,i)=>x?i:-1).filter(i=>i>=0),s=-r[i]*r[j];adj[i].push([j,s]);adj[j].push([i,s])}let signs=Array(5).fill(0);for(let i=0;i<5;i++)if(!signs[i]){let q=[i],bad=false;signs[i]=1;for(let h=0;h<q.length;h++)for(let [j,s] of adj[q[h]]){let val=signs[q[h]]*s;if(!signs[j]){signs[j]=val;q.push(j)}else if(signs[j]!==val)bad=true}if(!bad)return false}return true}
function* comb(n,k,start=0,p=[]){if(k===0){yield p;return}for(let i=start;i<=n-k;i++)yield*comb(n,k-1,i+1,[...p,i])}
function* sorted(n,k,start=0,p=[]){if(k===0){yield p;return}for(let i=start;i<n;i++)yield*sorted(n,k-1,i,[...p,i])}
let high=[],roots=[],n=0,checks=0;
for(let v of sorted(9,5)){n++;let d=R.map(r=>dot(r,v)),active=R.filter((r,i)=>d[i]===2),bad=d.filter(t=>t>2).length;let a=rank(active)===5,b=fullGraph(active);assert(a===b,"rank disagreement");checks++;if(!a||bad>6||dot(v,v)<8)continue;let rec={v,squared4:dot(v,v),missing:bad};if(dot(v,v)===8)roots.push(rec);else high.push(rec)}
assert(JSON.stringify(roots)===JSON.stringify([{v:[0,0,0,2,2],squared4:8,missing:1}]),"root-only equality");
assert(JSON.stringify(high)===JSON.stringify([{v:[0,0,2,2,2],squared4:12,missing:3},{v:[0,2,2,2,2],squared4:16,missing:6},{v:[1,1,1,1,3],squared4:13,missing:4}]),"high types");
const mask=v=>R.reduce((s,r,i)=>dot(r,v)>2?s|(1n<<BigInt(i)):s,0n);
const T=[],S=[],K=[];
for(let inds of comb(5,3))for(let k=0;k<8;k++){let v=Array(5).fill(0);inds.forEach((i,j)=>v[i]=k>>j&1?2:-2);T.push(mask(v))}
for(let i=0;i<5;i++)for(let k=0;k<32;k++){let v=Array.from({length:5},(_,j)=>(k>>j&1?1:-1)*(j===i?3:1));S.push(mask(v))}
for(let inds of comb(5,4))for(let k=0;k<16;k++){let v=Array(5).fill(0);inds.forEach((i,j)=>v[i]=k>>j&1?2:-2);K.push(mask(v))}
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};for(let [a,k] of [[T,3],[S,4],[K,6]]){assert(new Set(a).size===a.length,"duplicate mask");assert(a.every(x=>pop(x)===k),"mask size")}
const dist={};let total=0,scopes={};for(let m=3;m<=5;m++){
let M=new Map();for(let [L,typ] of [[T,0],[S,1]])for(let x of L){let free=Array.from({length:40},(_,i)=>i).filter(i=>!(x&(1n<<BigInt(i))));let need=m-pop(x);if(need<0)continue;for(let q of comb(free.length,need)){let y=x;for(let j of q)y|=1n<<BigInt(free[j]);let a=M.get(y)||[0,0];a[typ]++;M.set(y,a)}}
let D={};for(let [x,[t,s]] of M){let key=t+","+s;D[key]=(D[key]||0)+1;assert(t<=2&&s<=2,"too many caps");if(s===2){assert(t===0&&m===5,"two stars case");let common=[];for(let i=0;i<5;i++)for(let sign of [-1,1]){let p=0n;R.forEach((r,j)=>{if(r[i]===sign)p|=1n<<BigInt(j)});if((x&p)===x)common.push([i,sign])}assert(common.length===1,"two stars not common signed center")}else assert(3*t+4*s<=(m<=4?m:7),"capacity")}
dist[m]=D;total+=M.size;scopes[m]=M.size
}
return {rootPairs:780,hist,sortedHalfGrid:n,independentRankAgreements:checks,roots,high,triangleMasks:T.length,starMasks:S.length,fourCliqueMasks:K.length,nonemptyHighDeletionMasks:scopes,maskPatternHistogram:dist,maskChecks:total,controls:{rankDeficient:!fullGraph([[1,1,0,0,0],[1,-1,0,0,0]]),wrongNorm:dot([0,0,2,2,2],[0,0,2,2,2])!==8,oversizedStarMask:pop(S[0]|S[31])>5}}
}
if(typeof module!=='undefined' && require.main===module) console.log(JSON.stringify(verify(),null,2));
