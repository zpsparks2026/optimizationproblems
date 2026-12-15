console.log(JSON.stringify((function(){const assert=(x,m)=>{if(!x)throw Error(m)};const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [-1,1])for(const t of [-1,1]){let v=Array(5).fill(0);v[i]=s;v[j]=t;R.push(v)}const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);const p=[1,0,0,0,0];const A=R.filter(v=>v[0]!==1&&!(v[0]===0&&v[1]===1&&v[2]===1));assert(A.length===31,"rows");
function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];assert(z%prev===0,"Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}
const V=new Map();let bases=0;
for(const cut of [false,true])for(const I of comb(31,cut?4:5)){
 bases++;const rows=I.map(i=>A[i]);if(cut)rows.push(p);let d=det(rows);if(!d)continue;
 const b=I.map(()=>1);if(cut)b.push(1);
 const n=Array.from({length:5},(_,j)=>det(rows.map((r,i)=>r.map((x,k)=>k===j?b[i]:x))));
 if(d<0){d=-d;for(let j=0;j<5;j++)n[j]=-n[j]}
 let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;for(let j=0;j<5;j++)n[j]/=g;
 assert(rows.every((r,i)=>dot(r,n)===b[i]*d),"Cramer");
 if(dot(p,n)>d||dot(n,n)<2*d*d||R.some(r=>r.every((x,i)=>x*d===n[i]))||A.some(r=>dot(r,n)>d))continue;
 if(dot(n,n)===2*d*d&&n[0]===d)continue;
 V.set([...n,d].join(","),{n,d,q:dot(n,n)});
}
const result={bases,vertices:[...V.values()]};assert(bases===201376&&JSON.stringify(result.vertices)===JSON.stringify([{n:[1,1,1,0,0],d:1,q:3}]),"recession clipped classification");return result;})(),null,2));
