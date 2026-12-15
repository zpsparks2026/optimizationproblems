function k4scan(){
const assert=(x,m)=>{if(!x)throw Error(m)},R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let s of [-1,1])for(let t of [-1,1]){let v=Array(5).fill(0);v[i]=s;v[j]=t;R.push(v)}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),K=R.filter(v=>v[4]===0&&v.every(x=>x>=0)),A=R.filter(v=>!K.includes(v)),p=[1,1,1,1,0],bit=i=>1n<<BigInt(i),B=R.map((_,i)=>bit(i)),AB=A.map(v=>B[R.indexOf(v)]),KM=K.reduce((m,v)=>m|B[R.indexOf(v)],0n);
const stars=[];for(let i=0;i<5;i++)for(let a of [-1,1])stars.push([0,1,2,3,4].filter(j=>j!==i).map(j=>R.reduce((m,r,k)=>r[i]===a&&r[j]!==0?m|B[k]:m,0n)));
const ok=m=>!stars.some(s=>s.every(b=>b&m));
function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];assert(z%prev===0,"Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}
let V=new Map(),stats={bases:0,singular:0};for(let cut of [false,true])for(let I of comb(34,cut?4:5)){stats.bases++;let rows=I.map(i=>A[i]);if(cut)rows.push(p);let d=det(rows);if(!d){stats.singular++;continue}const rhs=I.map(()=>1);if(cut)rhs.push(2);const n=Array.from({length:5},(_,j)=>det(rows.map((r,i)=>r.map((x,k)=>k===j?rhs[i]:x))));if(d<0){d=-d;for(let j=0;j<5;j++)n[j]=-n[j]}let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;for(let j=0;j<5;j++)n[j]/=g;assert(rows.every((r,i)=>dot(r,n)===rhs[i]*d),"Cramer");let norm=dot(n,n);if(dot(p,n)>2*d||norm<2*d*d||R.some(r=>r.every((x,i)=>x*d===n[i])))continue;let bad=0n,nb=0;for(let i=0;i<34;i++)if(dot(A[i],n)>d){bad|=AB[i];nb++}if(nb>4||!ok(bad|KM))continue;V.set([...n,d].join(","),{n,d,norm,bad})}
let idx=new Map();for(let v of V.values()){if(!idx.has(v.bad))idx.set(v.bad,[]);idx.get(v.bad).push(v)}
let hist={},checked=0,skip=0,badMasks=[];for(let I of comb(34,4)){let m=I.reduce((m,i)=>m|AB[i],0n),D=m|KM;if(!ok(D)){skip++;continue}checked++;let vs=[];for(let s=m;;s=(s-1n)&m){if(idx.has(s))vs.push(...idx.get(s));if(!s)break}let cap=0;for(let v of vs){if(v.norm===2*v.d*v.d&&vs.some(w=>w.norm>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;let c=v.norm>=4*v.d*v.d?1000:Math.floor(v.norm/(4*v.d*v.d-v.norm));if(v.norm===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){let good=true;for(let i=0;i<5;i++)if(!v.n[i]){let unsafe=0;for(let s of [-1,1])if(R.some((r,j)=>r[i]===s&&dot(r,v.n)===v.d&&(D&B[j])))unsafe++;if(unsafe===2)good=false}if(good)c=2}cap+=c}hist[cap]=(hist[cap]||0)+1;if(cap>7)badMasks.push({extra:I.map(i=>A[i]),cap,vs:vs.map(({n,d,norm})=>({n,d,norm}))})}
assert(checked+skip===46376,"mask count");
return {stats,vertices:V.size,checked,skip,hist,bad:badMasks.length,badMasks}
}
console.log(JSON.stringify(k4scan(),null,2));
