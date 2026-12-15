(function(){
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
 if(bad.length>2)continue;
 stats.lowNonrootBases++;
 const key=[...n,d].join(",");
 V.set(key,{n,d,bad,q:dot(n,n)});
}
const hist={},witnesses=[];let max=0;for(const I of comb(34,2)){
 const vs=[...V.values()].filter(v=>v.bad.every(i=>I.includes(i)));
 let cap=0;for(const v of vs){if(v.q===2*v.d*v.d&&vs.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;assert(v.q<4*v.d*v.d,"unbounded cap");cap+=Math.floor(v.q/(4*v.d*v.d-v.q))}
 hist[cap]=(hist[cap]||0)+1;if(cap>max){max=cap;witnesses.length=0}if(cap===max)witnesses.push({extra:I.map(i=>A[i]),vertices:vs});
}
assert(max===5&&Object.values(hist).reduce((a,b)=>a+b,0)===561,'K+2 bound and mask count');
const result={stats,vertices:V.size,hist,max,witnesses:witnesses.slice(0,4)};
if(typeof console!=="undefined")console.log(JSON.stringify(result));
return result;
})();
