// Node.js standard library only. Exact BigInt/Fraction replay, no floating point.
const H=[5864752n,133844041n,923810912n,1437065124n,-3785716368n,-10427454354n,0n,11663058420n,0n,-6155503055n];
const G=[
[11724466722n,145568496077n,310416782692n,-7924731748n,-245495980625n],
[145568496077n,1809062048533n,3874885160307n,-41970436059n,-3006309748143n],
[310416782692n,3874885160307n,8471341179892n,475263943152n,-5993218031592n],
[-7924731748n,-41970436059n,475263943152n,1862253653154n,1538875886860n],
[-245495980625n,-3006309748143n,-5993218031592n,1538875886860n,6155503055000n]];
const T=25000000000n,R=12500001n,S=25000000n,D=1280000000n;
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const F=(a,b=1n)=>{if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
const sub=(a,b)=>add(a,[-b[0],b[1]]);
const eq=(a,b)=>a[0]*b[1]===b[0]*a[1];
const fmt=a=>a[0]+"/"+a[1];
function check(ok,msg){if(!ok)throw Error(msg)}
// Independent cofactor expansion (not the discovery LDL algorithm).
function det(a){if(!a.length)return 1n;return a[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n)}
const minors=g=>g.map((_,i)=>det(g.slice(0,i+1).map(r=>r.slice(0,i+1))));
function cert(g,h){
 check(g.every((r,i)=>r.every((a,j)=>a===g[j][i])),"symmetry");
 const m=minors(g);check(m.every(x=>x>0n),"positive leading minors");
 const q=Array(9).fill(0n);g.forEach((r,i)=>r.forEach((v,j)=>q[i+j]+=v));
 const e=h.map((v,k)=>T*v-R*(q[k]||0n)+S*(q[k-1]||0n));
 const margin=e[0]-e.slice(1).reduce((s,v)=>s+abs(v),0n);
 check(margin>2518n*T,"strict 2518 margin");return {m,q,e,margin};
}
const {m,q,e,margin}=cert(G,H);
// Exact fraction-free completing squares, with independent coefficient check.
let A=G.map(r=>r.slice()),prev=1n,rows=[];
for(let i=0;i<5;i++){
 const pivot=A[i][i];check(pivot===m[i],"Bareiss pivot");
 const row=Array.from({length:5},(_,j)=>j<i?0n:A[i][j]);
 rows.push({row,den:prev*pivot});
 for(let j=i+1;j<5;j++)for(let k=i+1;k<5;k++){
   const num=pivot*A[j][k]-A[j][i]*A[i][k];check(num%prev===0n,"Bareiss exact division");A[j][k]=num/prev;
 }
 prev=pivot;
}
let rec=Array.from({length:9},()=>F(0n));
for(const {row,den} of rows)for(let i=0;i<5;i++)for(let j=0;j<5;j++)rec[i+j]=add(rec[i+j],F(row[i]*row[j],den));
check(rec.every((v,i)=>eq(v,F(q[i]))),"SOS coefficient identity");
// Reconstruct original normalized Gegenbauer polynomial, including its scale.
const P=[[F(1n)],[F(0n),F(1n)]];
for(let k=1;k<9;k++){const z=Array.from({length:k+2},()=>F(0n));for(let i=0;i<P[k].length;i++)z[i+1]=add(z[i+1],mul(P[k][i],F(BigInt(2*k+3),BigInt(k+3))));for(let i=0;i<P[k-1].length;i++)z[i]=sub(z[i],mul(P[k-1][i],F(BigInt(k),BigInt(k+3))));P.push(z)}
const c=[[1,F(597217n,1250000n)],[3,F(13814619n,10000000n)],[4,F(11267013n,10000000n)],[5,F(6105683n,10000000n)],[9,F(293189n,2000000n)]],c0=F(-209161n,2000000n);
const h=Array.from({length:10},(_,i)=>i?F(0n):c0);
for(const [k,v] of [...c,[2,F(1n)]])for(let i=0;i<P[k].length;i++)h[i]=sub(h[i],mul(v,P[k][i]));
check(h.every((v,i)=>eq(mul(v,F(D)),F(H[i]))),"Gegenbauer coefficient transfer");
const old=mul(F(4n,5n),add(add(F(43n),mul(F(1806n),c0)),mul(F(43n),c.reduce((s,x)=>add(s,x[1]),F(0n)))));
const improvement=mul(F(4n*1806n,5n),F(2518n,D)),cap=sub(old,improvement);
check(eq(old,F(75404499n,6250000n))&&eq(cap,F(4824751059n,400000000n)),"cap");
let rejected=0;for(const [g,h] of [[G.map((r,i)=>r.map((v,j)=>i===0&&j===0?-1n:v)),H],[G,H.map((v,i)=>i===0?v-2519n:v)]]){try{cert(g,h)}catch{rejected++}}check(rejected===2,"negative controls");
check(margin<2519n*T,"2519 not certified by this witness");
const result={minors:m,q,e,margin,uniform_bound:fmt(F(margin,T)),old_cap:fmt(old),new_cap:fmt(cap),improvement:fmt(improvement),sos_rows:rows,negative_controls:rejected,unproved_higher_floor_rejected:true};
console.log(JSON.stringify(result,(_,v)=>typeof v==="bigint"?v.toString():v,2));
