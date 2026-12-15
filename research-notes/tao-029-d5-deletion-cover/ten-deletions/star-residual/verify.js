// Zach Sparks, falsIF.ai. GPT-6.2 adaptation of pinned nine-deletion star_reconcile.js and multi_clip_probe.js (05bb5dddc0f2bc4316123bc3a22e0f18ff644375). Exact finite enumeration; not native execution.
function run(){
const star=(function(){
// Exact K+2 deletion mask enumeration. Node.js, integer arithmetic.
const assert=(x,m)=>{if(!x)throw Error(m)};
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [-1,1])for(const t of [-1,1]){let v=Array(5).fill(0);v[i]=s;v[j]=t;R.push(v)}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const K=R.filter(v=>v[0]===1&&v.every(x=>x>=0)), A=R.filter(v=>!K.includes(v)), p=[1,0,0,0,0];
assert(K.length===4&&A.length===36,"root counts");
function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];assert(z%prev===0,"Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}
const V=new Map(),stats={bases:0,singular:0,lowNonrootBases:0};
for(const cut of [false,true])for(const I of comb(36,cut?4:5)){
 stats.bases++;const rows=I.map(i=>A[i]);if(cut)rows.push(p);let d=det(rows);if(!d){stats.singular++;continue}
 const b=I.map(()=>1);if(cut)b.push(1);
 const n=Array.from({length:5},(_,j)=>det(rows.map((r,i)=>r.map((x,k)=>k===j?b[i]:x))));
 if(d<0){d=-d;for(let j=0;j<5;j++)n[j]=-n[j]}
 let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;for(let j=0;j<5;j++)n[j]/=g;
 assert(rows.every((r,i)=>dot(r,n)===b[i]*d),"Cramer");
 if(dot(p,n)>d||dot(n,n)<2*d*d||(dot(n,n)===2*d*d&&dot(p,n)===d)||R.some(r=>r.every((x,i)=>x*d===n[i])))continue;
 let bad=[];for(let i=0;i<36;i++)if(dot(A[i],n)>d)bad.push(i);
 if(bad.length>6)continue;
 stats.lowNonrootBases++;
 const key=[...n,d].join(",");
 V.set(key,{n,d,bad,q:dot(n,n)});
}

const idx=new Map(), bit=i=>1n<<BigInt(i), badMask=v=>v.bad.reduce((m,i)=>m|bit(i),0n);for(const v of V.values()){let m=badMask(v);if(!idx.has(m))idx.set(m,[]);idx.get(m).push(v)}
const RM=R.map((r,i)=>1n<<BigInt(i)), rootMask=rs=>R.reduce((m,r,i)=>rs.some(v=>v===r)?m|RM[i]:m,0n);
const rootStar=[];for(let i=0;i<5;i++)for(let a of [-1,1]){const masks=[];for(let j=0;j<5;j++)if(i!==j)masks.push(R.reduce((m,r,k)=>r[i]===a&&Math.abs(r[j])===1?m|RM[k]:m,0n));rootStar.push({i,a,masks})}
const KM=[];for(let I of comb(5,4))for(let b=0;b<16;b++){let v=Array(5).fill(0);I.forEach((i,j)=>v[i]=(b>>j&1)?1:-1);KM.push(R.reduce((m,r,i)=>dot(v,r)>1?m|RM[i]:m,0n))}
let hist={},qHist={},badTypes={},bad=0,checked=0,skip=0,max=0;const ex=[],badMasks=[];
for(const I of comb(36,6)){const q=I.filter(i=>A[i][0]===1).length;if(q===4){skip++;continue}checked++;const em=I.reduce((m,i)=>m|bit(i),0n);let vs=[];for(let m=em;;m=(m-1n)&em){if(idx.has(m))vs.push(...idx.get(m));if(!m)break}
 const del=[...K,...I.map(i=>A[i])];let cap=0;
 for(const v of vs){if(v.q===2*v.d*v.d&&vs.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;if(v.q>=4*v.d*v.d){cap+=100;continue}let z=Math.floor(v.q/(4*v.d*v.d-v.q));if(v.q===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){const outs=[0,1,2,3,4].filter(i=>v.n[i]===0);let unsafe=outs.map(i=>[-1,1].filter(s=>del.some(r=>r[i]===s&&r.some((x,j)=>j!==i&&!(j===0&&v.n[0]===v.d)&&x!==0&&x*v.n[j]===v.d))));if(unsafe.every(x=>x.length<2))z=2;}cap+=z}
 let h=[2,3,5,5][q];if(q>=2){const free=I.map(i=>A[i]).filter(r=>r[0]===1).map(r=>r.findIndex((x,j)=>j!==0&&x===-1));const leaf=I.map(i=>A[i]).filter(r=>r[0]===0&&r.every((x,j)=>!x||free.includes(j)));if(leaf.length<2||(leaf.length===2&&!leaf[0].every((x,j)=>x===-leaf[1][j])))h=4;}
 let total=cap+h;hist[total]=(hist[total]||0)+1;let k=q+":"+total;qHist[k]=(qHist[k]||0)+1;max=Math.max(max,total);if(total>12){bad++;badMasks.push({extra:I.map(i=>A[i]),total});const m=rootMask(del),stars=rootStar.filter(s=>s.masks.every(k=>(k&m)!==0n)).length,hasK=KM.some(k=>(k&m)===k);let key=q+":"+stars+":"+hasK+":"+total;badTypes[key]=(badTypes[key]||0)+1;if(ex.length<12)ex.push({q,stars,hasK,total,cap,h,extra:I.map(i=>A[i]),vs:vs.map(v=>({n:v.n,d:v.d,q:v.q}))})}}
assert(checked+skip===1947792,"mask count");
const result={stats,vertices:V.size,checked,skip,bad,max,hist,qHist,badTypes,examples:ex,badMasks};return result;
})();
const k3=(function(){
// Exact K+2 deletion mask enumeration. Node.js, integer arithmetic.
const assert=(x,m)=>{if(!x)throw Error(m)};
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [-1,1])for(const t of [-1,1]){let v=Array(5).fill(0);v[i]=s;v[j]=t;R.push(v)}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const K=R.filter(v=>v[4]===0&&v.every(x=>x>=0)), A=R.filter(v=>!K.includes(v)), p=[1,1,1,1,0];
assert(K.length===6&&A.length===34,"root counts");
function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];assert(z%prev===0,"Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}
const V=new Map(),stats={bases:0,singular:0,lowNonrootBases:0};
for(const cut of [false,true])for(const I of comb(34,cut?4:5)){
 stats.bases++;const rows=I.map(i=>A[i]);if(cut)rows.push(p);let d=det(rows);if(!d){stats.singular++;continue}
 const b=I.map(()=>1);if(cut)b.push(2);
 const n=Array.from({length:5},(_,j)=>det(rows.map((r,i)=>r.map((x,k)=>k===j?b[i]:x))));
 if(d<0){d=-d;for(let j=0;j<5;j++)n[j]=-n[j]}
 let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;for(let j=0;j<5;j++)n[j]/=g;
 assert(rows.every((r,i)=>dot(r,n)===b[i]*d),"Cramer");
 if(dot(p,n)>2*d||dot(n,n)<2*d*d||R.some(r=>r.every((x,i)=>x*d===n[i])))continue;
 let bad=[];for(let i=0;i<34;i++)if(dot(A[i],n)>d)bad.push(i);
 if(bad.length>4)continue;
 stats.lowNonrootBases++;
 const key=[...n,d].join(",");
 V.set(key,{n,d,bad,q:dot(n,n)});
}
const hist={},witnesses=[];let badMasks=[];let max=0;for(const I of comb(34,4)){
 const vs=[...V.values()].filter(v=>v.bad.every(i=>I.includes(i)));
 let cap=0;for(const v of vs){if(v.q===2*v.d*v.d&&vs.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;cap+=v.q>=4*v.d*v.d?1000:Math.floor(v.q/(4*v.d*v.d-v.q))}
 if(cap>7)badMasks.push({cap,extra:I.map(i=>A[i]),vs});hist[cap]=(hist[cap]||0)+1;if(cap>max){max=cap;witnesses.length=0}if(cap===max)witnesses.push({extra:I.map(i=>A[i]),vertices:vs});
}
assert(Object.values(hist).reduce((a,b)=>a+b,0)===46376,'K+3 mask count');
const result={stats,vertices:V.size,hist,max,witnesses:witnesses.slice(0,2),badMasks,badCount:badMasks.length};

return result;
})();
function reconcile(star,k3){
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
const S=R.filter(v=>v[0]===1&&v.every(x=>x>=0)),K=R.filter(v=>v[4]===0&&v.every(x=>x>=0)),key=rs=>rs.map(v=>v.join(",")).sort().join(";"),skeys=new Set(S.map(v=>v.join())),kkeys=new Set(K.map(v=>v.join())),sb=new Set(star.badMasks.map(b=>key(b.extra))),kb=new Set(k3.badMasks.map(b=>key(b.extra)));
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const perms=perm([1,2,3,4]),ks=[];for(let z=0;z<5;z++)for(let t=0;t<16;t++){let I=[0,1,2,3,4].filter(i=>i!==z),sign=I.map((_,j)=>t&(1<<j)?1:-1);let roots=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let v=[0,0,0,0,0];v[I[i]]=sign[i];v[I[j]]=sign[j];roots.push(v.join())}ks.push({I,sign,z,roots})}
function normalStars(D){let out=[];for(let i=0;i<5;i++)for(let a of [-1,1]){let I=[0,1,2,3,4].filter(j=>j!==i),opts=I.map(j=>[-1,1].filter(t=>D.some(v=>v[i]===a&&v[j]===t)));if(opts.some(x=>!x.length))continue;function add(T){if(T.length===4){let N=D.map(v=>[a*v[i],...I.map((j,k)=>T[k]*v[j])]);out.push(N);return}for(let t of opts[T.length])add([...T,t])}add([])}return out}
function normalKs(D){let keys=new Set(D.map(v=>v.join())),out=[];for(let k of ks)if(k.roots.every(x=>keys.has(x)))out.push(D.map(v=>[...k.I.map((i,j)=>k.sign[j]*v[i]),v[k.z]]));return out}
let recoveredStar=0,recoveredK=0,remain=0,orbits=new Map(),controls=0;
for(let b of star.badMasks){let D=[...S,...b.extra],norms=normalStars(D);if(!norms.length)throw Error("no normal star");let extra=n=>n.filter(v=>!skeys.has(v.join()));if(!norms.some(n=>key(extra(n))===key(b.extra)))throw Error("identity absent");controls++;
 if(norms.some(n=>!sb.has(key(extra(n))))){recoveredStar++;continue}
 if(normalKs(D).some(n=>!kb.has(key(n.filter(v=>!kkeys.has(v.join())))))){recoveredK++;continue}
 remain++;let canon=null,rep=null;for(let n of norms)for(let p of perms){let m=n.map(v=>[v[0],...p.map(i=>v[i])]);let e=extra(m),k=key(e);if(canon===null||k<canon){canon=k;rep=e}}
 let q=orbits.get(canon);if(!q){q={count:0,extra:rep,rawTotals:new Set(),stars:normalStars(D).length,kCount:normalKs(D).length};orbits.set(canon,q)}q.count++;q.rawTotals.add(b.total);
}
if(recoveredStar+recoveredK+remain!==star.badMasks.length)throw Error("partition");
return {starRawBad:star.badMasks.length,kRawBad:k3.badMasks.length,controls,recoveredStar,recoveredK,remain,orbitCount:orbits.size,orbits:[...orbits.values()].map(x=>({...x,rawTotals:[...x.rawTotals].sort((a,b)=>a-b)})).sort((a,b)=>b.count-a.count)}
}
const stage1=reconcile(star,k3);

function multi(reps){
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
const S=R.filter(v=>v[0]===1&&v.every(x=>x>=0)),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),key=v=>v.join(),assert=(x,m)=>{if(!x)throw Error(m)};
function rank(rows){rows=rows.map(x=>x.slice());let k=0;for(let j=0;j<5;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];for(let l=k+1;l<rows.length;l++)if(rows[l][j]){let a=rows[k][j],b=rows[l][j];rows[l]=rows[l].map((x,z)=>a*x-b*rows[k][z])}k++}return k}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function norm(n,d){if(d<0){d=-d;n=n.map(x=>-x)}let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;n=n.map(x=>x/g);return {n,d,q:dot(n,n)}}
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const P=perm([0,1,2,3,4]),types=[],V=new Map();
function tup(v,lo){if(v.length===5){let bad=R.filter(r=>dot(r,v)>2),active=R.filter(r=>dot(r,v)===2);if(bad.length<=10&&rank(active)===5)types.push(v);return}for(let i=lo;i<=8;i++)tup([...v,i],i)}tup([],0);
for(let v of types)for(let p of P)for(let b=0;b<32;b++){let n=p.map((i,j)=>v[i]*(b&(1<<j)?1:-1));let w=norm(n,2),k=[...w.n,w.d].join();if(!V.has(k)){w.bad=R.filter(r=>dot(r,w.n)>w.d).map(key);w.act=R.filter(r=>dot(r,w.n)===w.d);V.set(k,w)}}
function centers(D){let a=[];for(let i=0;i<5;i++)for(let s of [-1,1]){let I=[0,1,2,3,4].filter(j=>j!==i),opts=I.map(j=>[-1,1].filter(t=>D.some(v=>v[i]===s&&v[j]===t)));if(opts.some(x=>!x.length))continue;let free=I.filter((_,k)=>opts[k].length===2),q=free.length,h=[2,3,5,5,8][q];if(q===2||q===3){let leaf=D.filter(v=>v[i]===0&&v.every((x,j)=>!x||free.includes(j)));if(leaf.length<2||(leaf.length===2&&!leaf[0].every((x,j)=>x===-leaf[1][j])))h=4}let row=Array(5).fill(0);row[i]=s;a.push({row,rhs:1,strict:true,h,i,s,q})}return a}
function kcuts(D){let a=[],keys=new Set(D.map(key));for(let z=0;z<5;z++)for(let b=0;b<16;b++){let I=[0,1,2,3,4].filter(i=>i!==z),p=Array(5).fill(0);I.forEach((i,j)=>p[i]=b&(1<<j)?1:-1);let good=true;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let v=Array(5).fill(0);v[I[i]]=p[I[i]];v[I[j]]=p[I[j]];if(!keys.has(key(v)))good=false}if(good)a.push({row:p,rhs:2,strict:false,h:5})}return a}
function clip(vs,rows,c){let m=new Map(),add=v=>m.set([...v.n,v.d].join(),v);
const side=vs.map(v=>c.rhs*v.d-dot(c.row,v.n));for(let i=0;i<vs.length;i++)if(side[i]>=0)add(vs[i]);
let act=vs.map(v=>rows.map((r,i)=>dot(r.row,v.n)===r.rhs*v.d?i:-1).filter(i=>i>=0));
for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++){if(side[i]*side[j]>=0)continue;let common=act[i].filter(k=>act[j].includes(k));if(common.length<4||rank(common.map(k=>rows[k].row))<4)continue;
let v=vs[i],w=vs[j],a=Math.abs(side[i]),b=Math.abs(side[j]);add(norm(v.n.map((x,k)=>b*x+a*w.n[k]),b*v.d+a*w.d));}
let out=[...m.values()];assert(out.every(v=>dot(c.row,v.n)<=c.rhs*v.d&&rows.every(r=>dot(r.row,v.n)<=r.rhs*v.d)),"clipped feasibility");return out}
function cap(vs,D,cuts){let low=vs.filter(v=>v.q>=2*v.d*v.d&&!R.some(r=>r.every((x,i)=>x*v.d===v.n[i]))&&!(v.q===2*v.d*v.d&&cuts.some(c=>c.strict&&dot(c.row,v.n)===c.rhs*v.d)));
let sum=0;for(let v of low){if(v.q===2*v.d*v.d&&low.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;if(v.q>=4*v.d*v.d){sum+=100;continue}let z=Math.floor(v.q/(4*v.d*v.d-v.q));if(v.q===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){const tri=[0,1,2,3,4].filter(i=>v.n[i]),outs=[0,1,2,3,4].filter(i=>!v.n[i]);let safe=outs.every(i=>[-1,1].filter(s=>{let missing=tri.filter(j=>D.some(r=>r[i]===s&&r[j]*v.n[j]===v.d));return missing.length>1||(missing.length===1&&!cuts.some(c=>c.strict&&c.row[missing[0]]*v.n[missing[0]]===v.d))}).length<=1);if(safe)z=2}sum+=z}
return {sum,low:low.length}}
let out=[],nclosed=0,normalizedClosed=0,tests=0;
for(let rep of reps){let D=[...S,...rep.extra],dk=new Set(D.map(key)),rows=R.filter(r=>!dk.has(key(r))).map(r=>({row:r,rhs:1})),vs=[...V.values()].filter(v=>v.bad.every(k=>dk.has(k))&&rank(v.act.filter(r=>!dk.has(key(r))))===5),C=centers(D),K=kcuts(D),best=null;
let all=[...C,...K];for(let m=1;m<(1<<all.length);m++){let cuts=all.filter((_,i)=>m&(1<<i));if(cuts.length<2||cuts.filter(c=>!c.strict).length>1)continue;let h=cuts.reduce((s,c)=>s+c.h,0);if(h>12)continue;let w=vs,rs=rows.slice();for(let c of cuts){w=clip(w,rs,c);rs.push(c)}let q=cap(w,D,cuts),total=h+q.sum;tests++;if(!best||total<best.total)best={total,high:h,low:q.sum,vertices:q.low,cuts:cuts.map(c=>({row:c.row,rhs:c.rhs,h:c.h,strict:c.strict}))};}
let closed=best&&best.total<=12;if(closed){nclosed++;normalizedClosed+=rep.count}out.push({count:rep.count,extra:rep.extra,centers:C.length,k:K.length,originalVertices:vs.length,best,closed:!!closed})}
return {types,globalVertices:V.size,tests,nclosed,normalizedClosed,remainingOrbits:out.length-nclosed,remainingNormalized:reps.reduce((s,x)=>s+x.count,0)-normalizedClosed,orbits:out}
}

const reps=stage1.orbits.filter(v=>!v.extra.every(r=>r.every(x=>x>=0)));
const stage2=multi(reps);
const summary={starBases:star.stats.bases,starVertices:star.vertices,checked:star.checked,skip:star.skip,rawBad:star.bad,kBases:k3.stats.bases,kVertices:k3.vertices,kBad:k3.badCount,alternateStar:stage1.recoveredStar,alternateK:stage1.recoveredK,firstOrbits:stage1.orbitCount,firstMasks:stage1.remain,diagonalSkipped:stage1.orbits.length-reps.length,types:stage2.types,globalVertices:stage2.globalVertices,tests:stage2.tests,multiClosed:stage2.nclosed,multiMasks:stage2.normalizedClosed,residualOrbits:stage2.remainingOrbits,residualMasks:stage2.remainingNormalized};
const residual=stage2.orbits.filter(v=>!v.closed);
if(residual.length!==543||residual.reduce((s,v)=>s+v.count,0)!==31908||summary.rawBad!==99531||summary.firstOrbits!==1098||summary.multiClosed!==554||summary.diagonalSkipped!==1)throw Error("unexpected replay result");
return {summary,residual};
}
console.log(JSON.stringify(run()));
