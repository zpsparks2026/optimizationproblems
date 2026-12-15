(function(){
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
 if(bad.length>4)continue;
 stats.lowNonrootBases++;
 const key=[...n,d].join(",");
 V.set(key,{n,d,bad,q:dot(n,n)});
}
const mask=v=>R.reduce((m,r,i)=>dot(v,r)>1?m|(1n<<BigInt(i)):m,0n),rm=rs=>R.reduce((m,r,i)=>rs.includes(r)?m|(1n<<BigInt(i)):m,0n);const KM=[],SM=[];for(let k of [4])for(let I of comb(5,k))for(let b=0;b<2**k;b++){let v=Array(5).fill(0);I.forEach((i,j)=>v[i]=(b>>j&1)?1:-1);KM.push(mask(v))}for(let i=0;i<5;i++)for(let b=0;b<32;b++){let v=Array.from({length:5},(_,j)=>((b>>j&1)?1:-1)*(i===j?1.5:.5));SM.push({m:mask(v),center:2*i+(b>>i&1)})} const hist={},witnesses=[],types={};let max=0,skip=0,checked=0;for(const I of comb(36,4)){const m=rm([...K,...I.map(i=>A[i])]);if(KM.some(k=>(k&m)===k)||SM.some(k=>k.center!==1&&(k.m&m)===k.m)){skip++;continue}checked++;const q=I.filter(i=>A[i][0]===1).length;
 const vs=[...V.values()].filter(v=>v.bad.every(i=>I.includes(i)));
 let cap=0;for(const v of vs){if(v.q===2*v.d*v.d&&vs.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;if(v.q>=4*v.d*v.d){cap+=100;continue}let z=Math.floor(v.q/(4*v.d*v.d-v.q));if(v.q===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){const del=[...K,...I.map(i=>A[i])],outs=[0,1,2,3,4].filter(i=>v.n[i]===0);let unsafe=outs.map(i=>[-1,1].filter(s=>del.some(r=>r[i]===s&&r.some((x,j)=>j!==i&&!(j===0&&v.n[0]===v.d)&&x!==0&&x*v.n[j]===v.d))));if(unsafe.every(x=>x.length<2))z=2;}cap+=z}
 let h=[2,3,6,7,8][q];if(q===2){const free=I.map(i=>A[i]).filter(r=>r[0]===1).map(r=>r.findIndex((x,j)=>j!==0&&x===-1));const leaf=I.map(i=>A[i]).filter(r=>r[0]===0&&free.every(j=>r[j]!==0));if(leaf.length!==2||!leaf[0].every((x,j)=>x===-leaf[1][j]))h=4;}cap+=h;hist[cap]=(hist[cap]||0)+1;if(cap>10){let key=q+':'+vs.map(v=>v.q+'/'+(v.d*v.d)).sort().join(',');if(!types[key])types[key]={count:0,example:{extra:I.map(i=>A[i]),vertices:vs}};types[key].count++}if(cap>max){max=cap;witnesses.length=0}if(cap===max)witnesses.push({extra:I.map(i=>A[i]),vertices:vs});
}
assert(max<=10&&skip+checked===58905&&Object.keys(types).length===0,'single-center bound and mask count');
const result={stats,vertices:V.size,hist,max,skip,checked,types,witnesses:witnesses.slice(0,4)};
if(typeof console!=="undefined")console.log(JSON.stringify(result));
return result;
})();
