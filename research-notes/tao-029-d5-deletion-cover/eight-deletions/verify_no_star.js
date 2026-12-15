(function(){
// Exact K+2 deletion mask enumeration. Node.js, integer arithmetic.
const assert=(x,m)=>{if(!x)throw Error(m)};
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [-1,1])for(const t of [-1,1]){let v=Array(5).fill(0);v[i]=s;v[j]=t;R.push(v)}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];assert(z%prev===0,"Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}

const mask=v=>R.reduce((m,r,i)=>dot(v,r)>1?m|(1n<<BigInt(i)):m,0n),pc=m=>{let n=0;while(m){m&=m-1n;n++}return n},has=(m,k)=>(m&k)===k;
const T=[],K=[],S=[];for(let k of [3,4])for(let I of comb(5,k))for(let b=0;b<2**k;b++){let v=Array(5).fill(0);I.forEach((i,j)=>v[i]=(b>>j&1)?1:-1);(k===3?T:K).push({v,m:mask(v)})}
for(let i=0;i<5;i++)for(let b=0;b<32;b++){let v=Array.from({length:5},(_,j)=>((b>>j&1)?1:-1)*(i===j?1.5:.5));S.push(mask(v))}
let tuples=0,rankChecks=0,vertices=[];for(let I of comb(13,5)){tuples++;let n=I.map((x,i)=>x-i);if(dot(n,n)<8)continue;let m=mask(n.map(x=>x/2));if(pc(m)>8||K.some(k=>has(m,k.m))||S.some(k=>has(m,k)))continue;let A=R.filter(r=>dot(r,n)===2),full=false;for(let J of comb(A.length,5)){rankChecks++;if(det(J.map(i=>A[i]))){full=true;break}}if(full)vertices.push(n)}
assert(JSON.stringify(vertices)===JSON.stringify([[0,0,0,2,2],[0,0,2,2,2]]),"root/triangle only");
function* perms(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(let p of perms(a.filter((_,j)=>j!==i)))yield[a[i],...p]}
const templates=[[[1,1,1,0,0],[-1,1,1,0,0],[1,-1,1,0,0],[-1,-1,1,0,0]],[[1,1,1,0,0],[-1,1,1,0,0],[1,1,0,1,0],[-1,1,0,1,0]]];
const orbit=templates.map(ts=>{let out=new Set();for(let p of perms([0,1,2,3,4]))for(let s=0;s<32;s++){let m=0n;for(let v of ts)m|=mask(p.map((i,j)=>v[i]*((s>>j&1)?1:-1)));out.add(m)}return out});
let checked=0,seen=new Set(),counts=[0,0];for(let I of comb(T.length,4)){checked++;let m=I.reduce((m,i)=>m|T[i].m,0n);if(pc(m)>8||K.some(k=>has(m,k.m))||S.some(k=>has(m,k)))continue;if(seen.has(m))continue;seen.add(m);assert(pc(m)===8,"full deletion mask");assert(T.filter(t=>has(m,t.m)).length===4,"exactly four triangles");let a=orbit.map(x=>x.has(m));assert(a.filter(Boolean).length===1,"two orbit classification");counts[a.indexOf(true)]++}
const result={tuples,rankChecks,vertices,checked,counts,orbits:orbit.map(s=>s.size)};if(typeof console!=="undefined")console.log(JSON.stringify(result));return result;
})();
