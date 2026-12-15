// Exact supplemental tests, Node.js BigInt; no floating point.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
const Z=(a,b)=>[a,b], za=(a,b)=>Z(add(a[0],b[0]),add(a[1],b[1])),zm=(a,b)=>Z(sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))),zc=a=>Z(a[0],neg(a[1])),zabs=a=>add(mul(a[0],a[0]),mul(a[1],a[1])),zi=a=>{const s=zabs(a);return Z(div(a[0],s),div(neg(a[1]),s))},z0=Z(Q(0),Q(0)),z1=Z(Q(1),Q(0));
const pow=(a,k)=>{let x=Q(1);for(let j=0;j<k;j++)x=mul(x,a);return x};
function assert(b){if(!b)throw Error("failed control")}
const zn=a=>Z(neg(a[0]),neg(a[1])),zs=(a,b)=>za(a,zn(b)),ze=(a,b)=>zabs(zs(a,b))[0]===0n,zd=(a,b)=>zm(a,zi(b)),scale=(a,b)=>zm(a,Z(b,Q(0)));
function coeff(K,M,x){let h=Array(M+1).fill(z0);h[0]=z1;
 for(let j=1;j<=K;j++){const t=add(x,Q(j,2*K*(M+1))),c=Z(Q(1,2),div(t,Q(2))),nc=zn(c);let k=Array(M+1).fill(z0);k[0]=h[0];for(let q=1;q<=M;q++)k[q]=za(h[q],zm(nc,k[q-1]));h=k}return h}
function solve(A,b){const n=b.length,T=A.map((r,i)=>r.concat([b[i]]));for(let k=0;k<n;k++){let p=k;while(p<n&&ze(T[p][k],z0))p++;assert(p<n);[T[k],T[p]]=[T[p],T[k]];const d=T[k][k];for(let j=k;j<=n;j++)T[k][j]=zd(T[k][j],d);for(let i=0;i<n;i++)if(i!==k){const v=T[i][k];for(let j=k;j<=n;j++)T[i][j]=zs(T[i][j],zm(v,T[k][j]))}}return T.map(r=>r[n])}
let examples=0,jet=0,mutation=0,label=0,degree=0,scalar=0;
for(let K=1;K<=9;K++)for(let M=1;M<=K;M++){
 const H=Array.from({length:M+1},(_,l)=>coeff(K,M,Q(l,M+1)));
 const A=Array.from({length:M+1},(_,m)=>H.map(h=>h[m]));
 const w=solve(A,[z1,...Array(M).fill(z0)]);
 let used=new Set();
 for(let l=0;l<=M;l++)for(let j=1;j<=K;j++){const x=add(Q(l,M+1),Q(j,2*K*(M+1)));assert(le(Q(0),x)&&le(x,Q(1)));const s=x.join("/");assert(!used.has(s));used.add(s);label++}
 for(let m=0;m<=M;m++){let h=z0;for(let l=0;l<=M;l++)h=za(h,zm(w[l],A[m][l]));assert(ze(h,m===0?z1:z0));jet++}
 const d=zs(A[1][0],A[1][1]);assert(!ze(d,z0));mutation++; // add 1 to w0, subtract 1 from w1
 for(let m=1;m<=M;m++){
  let vals=Array.from({length:m+1},(_,l)=>coeff(K,M,Q(l))[m]);for(let j=0;j<m;j++)vals=vals.slice(1).map((v,i)=>zs(v,vals[i]));
  let factor=1n;for(let j=0;j<m;j++)factor*=BigInt(K+j);
  let target=z1;for(let j=0;j<m;j++)target=zm(target,Z(Q(0),Q(-1,2)));
  assert(ze(vals[0],scale(target,Q(factor))));degree++;
 }
 examples++;
}
for(let A=1;A<=8;A++)for(let L=1;L<=100;L++)for(let K=1;K<=L;K+=Math.max(1,Math.floor(L/9)))for(let M=1;M<=L;M+=Math.max(1,Math.floor(L/9))){
 const R=Q(M,4*A*L),t=div(R,Q(4)),c=Q(M*K,64*A*L);assert(le(mul(Q(A),R),Q(1,4)));assert(le(t,Q(1,16)));assert(le(c,Q(M,64)));assert(le(c,Q(M,2)));assert(le(div(mul(Q(K),t),Q(4)),c));scalar++;
}
console.log(JSON.stringify({examples,jet,mutation,label,degree,scalar},null,2));
