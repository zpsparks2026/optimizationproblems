function verify6(){
const assert=(x,m)=>{if(!x)throw Error(m)},dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0),r=(i,j,a=1,b=1)=>{let x=Array(5).fill(0);x[i]=a;x[j]=b;return x},key=x=>x.join(",");
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1])R.push(r(i,j,a,b));
function rank(rows){let a=rows.map(x=>x.map(BigInt)),k=0;for(let i=0;i<5;i++){let j=a.findIndex((x,j)=>j>=k&&x[i]!==0n);if(j<0)continue;[a[k],a[j]]=[a[j],a[k]];for(let h=k+1;h<a.length;h++){let u=a[h][i],v=a[k][i];if(u!==0n)a[h]=a[h].map((x,l)=>v*x-u*a[k][l])}k++}return k}
function anchoredGraph(rows){let adj=Array.from({length:5},()=>[]);for(let r of rows){let [i,j]=r.map((x,i)=>x?i:-1).filter(i=>i>=0),s=-r[i]*r[j];adj[i].push([j,s]);adj[j].push([i,s])}let signs=Array(5).fill(0);for(let i=0;i<5;i++)if(!signs[i]){let q=[i],bad=false;signs[i]=1;for(let h=0;h<q.length;h++)for(let [j,s] of adj[q[h]]){let val=signs[q[h]]*s;if(!signs[j]){signs[j]=val;q.push(j)}else if(signs[j]!==val)bad=true}if(!bad&&!q.includes(0))return false}return true}
function* comb(n,k,start=0,p=[]){if(!k){yield p;return}for(let i=start;i<=n-k;i++)yield*comb(n,k-1,i+1,[...p,i])}
const S0=[1,2,3,4].map(i=>r(0,i));
const patterns=[
["two_triangles_adjacent",[...S0,r(1,2),r(1,3)],[[2,2,0,2,0],[2,2,2,0,0]]],
["two_triangles_disjoint",[...S0,r(1,2),r(3,4)],[[2,0,0,2,2],[2,2,2,0,0]]],
["double_star_triangle_incident",[...S0,r(0,1,1,-1),r(1,2)],[[2,2,2,0,0]]],
["double_star_triangle_nonincident",[...S0,r(0,1,1,-1),r(2,3)],[[2,0,2,2,0]]]];
let clip=[],checked=0,rankChecks=0;
for(let [name,missing,want] of patterns){const M=new Set(missing.map(key)),A=R.filter(r=>!M.has(key(r))),hi=[],eq=[];let feasible=0;
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)for(let c=-4;c<=4;c++)for(let d=-4;d<=4;d++){checked++;let v=[2,a,b,c,d];if(!A.every(r=>dot(r,v)<=2))continue;feasible++;let active=A.filter(r=>dot(r,v)===2),u=rank([...active,[1,0,0,0,0]])===5,w=anchoredGraph(active);assert(u===w,"anchored rank discrepancy");rankChecks++;if(!u)continue;let n=dot(v,v);if(n>8)hi.push(v);if(n===8)eq.push(v)}
assert(JSON.stringify(hi)===JSON.stringify(want),"unexpected clipped high vertex: "+name);clip.push({name,feasibleHalfGrid:feasible,equalNormVertices:eq,highVertices:hi});
}
const mask=v=>R.reduce((s,r,i)=>dot(r,v)>2?s|(1n<<BigInt(i)):s,0n);
const T=[],S=[],K=[];
for(let inds of comb(5,3))for(let k=0;k<8;k++){let v=Array(5).fill(0);inds.forEach((i,j)=>v[i]=k>>j&1?2:-2);T.push(mask(v))}
for(let i=0;i<5;i++)for(let k=0;k<32;k++){let v=Array.from({length:5},(_,j)=>(k>>j&1?1:-1)*(j===i?3:1));S.push({m:mask(v),i,sign:k>>i&1?1:-1})}
for(let inds of comb(5,4))for(let k=0;k<16;k++){let v=Array(5).fill(0);inds.forEach((i,j)=>v[i]=k>>j&1?2:-2);K.push(mask(v))}
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n},ks=new Set(K);
let triTriples=0,triTripleClose=0,starPairs=0,starPairClose=0;
for(let [i,j,k] of comb(T.length,3)){triTriples++;let x=T[i]|T[j]|T[k];if(pop(x)<=6){triTripleClose++;assert(ks.has(x),"three triangles not K4")}}
for(let [i,j] of comb(S.length,2)){starPairs++;let x=S[i].m|S[j].m;if(pop(x)<=6){starPairClose++;assert(S[i].i===S[j].i&&S[i].sign===S[j].sign,"distinct signed star centers")}}
let multi=new Map();for(let {m} of S){let free=Array.from({length:40},(_,i)=>i).filter(i=>!(m&(1n<<BigInt(i))));for(let [a,b] of comb(free.length,2)){let x=m|(1n<<BigInt(free[a]))|(1n<<BigInt(free[b]));multi.set(x,(multi.get(x)||0)+1)}}
let hard={};for(let [x,s] of multi){let t=T.filter(z=>(x&z)===z).length;if(s===1&&t>=2){assert(t===2,"unexpected single-star triangle count");hard["one_star_two_triangles"]=(hard["one_star_two_triangles"]||0)+1}else if(s>=2&&t>=1){assert(s===2&&t===1,"unexpected double-star triangle count");hard["two_stars_one_triangle"]=(hard["two_stars_one_triangle"]||0)+1}}
return {clippedHalfGridChecks:checked,independentAnchoredRankChecks:rankChecks,clip,triTriples,triTripleClose,starPairs,starPairClose,starContainingSixMasks:multi.size,hard,controls:{rankDeficient:!anchoredGraph([[1,1,0,0,0]]),falseHighVertex:dot([2,1,1,1,1],[2,1,1,1,1])===8}}
}
if(typeof module!=='undefined' && require.main===module) console.log(JSON.stringify(verify6(),null,2));
