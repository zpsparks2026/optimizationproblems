'use strict';
const D=1280000000n*512n,H=[5864752n,133844041n,923810912n,1437065124n,-3785716368n,-10427454354n,0n,11663058420n,0n,-6155503055n];
const A=47430996n*128n*512n, a=(209161n*640n+135n)*512n, L=2n*(A+a);
function assert(p,m){if(!p)throw Error(m);}
function h(x){let out=0n;for(let k=0;k<H.length;k++)out+=H[k]*x**BigInt(k)*2n**BigInt(9-k);return out;}
function dot(x,y){return x.reduce((s,v,k)=>s+v*y[k],0n);}
function matrices(X){return X.map((u,i)=>X.map((v,j)=>{let x=dot(u,v);assert(dot(u,u)===2n&&dot(v,v)===2n,'unit roots');if(i!==j)assert(x<=1n&&x>=-2n&&h(x)>=135n*512n,'physical code & margin');return i===j?A-D:-(a-135n*512n)-h(x)-D*(5n*x*x-4n)/16n;}));}
function scalar(R,v){let n=R.length, b=L-BigInt(n)*a;assert(b>0n,'positive comparator');let r=R.map(row=>dot(row,v)),s=dot(v,r),t=r.reduce((p,x)=>p+x,0n),q=dot(r,r);return {uniform:2n*A*s-q,corrected:b*(L*s-q)-a*t*t};}
function C(n,k){if(k<0||n<k)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
function subsets(n,k){let z=[];function f(start,a){if(a.length===k){z.push(a);return;}for(let j=start;j<n;j++)f(j+1,[...a,j]);}f(0,[]);return z;}
function lift(R){const n=R.length,b=L-BigInt(n)*a;let s=0n,q=0n,f=0n;for(let i=0;i<n;i++)for(let j=0;j<n;j++){s+=R[i][j];for(let k=0;k<n;k++){q+=R[i][j]*R[i][k];for(let l=0;l<n;l++)f+=R[i][j]*R[k][l];}}let expected=b*(L*s-q)-a*f;let scale=12n,total=0n;for(let T of subsets(n,4)){let inner=0n;const weight=(...labels)=>{let m=new Set(labels).size;let den=C(4,m);assert(scale%den===0n,'lift denominator');return scale/den*C(n,m);};for(let i of T)for(let j of T){inner+=b*L*weight(i,j)*R[i][j];for(let k of T){inner-=b*weight(i,j,k)*R[i][j]*R[i][k];for(let l of T)inner-=a*weight(i,j,k,l)*R[i][j]*R[k][l];}}total+=inner;}assert(total===expected*scale*C(n,4),'exact quartet lift');return Number(C(n,4));}
function check(){let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let x of [-1n,1n])for(let y of [-1n,1n]){let z=Array(5).fill(0n);z[i]=x;z[j]=y;roots.push(z);}
let matrixChecks=0, physicalChecks=0, quartetChecks=0, controls=0;
for(let n=1;n<=40;n++){let R=matrices(roots.slice(0,n));for(let p=0;p<32;p++){let v=Array.from({length:n},(_,i)=>p===0?1n:BigInt((i*i+17*p*i+5*p*p+11*i)%19-9));let z=scalar(R,v);assert(z.uniform>=0n&&z.corrected>=0n,'physical row inequality');physicalChecks+=2;}}
for(let n=4;n<=9;n++){quartetChecks+=lift(matrices(roots.slice(0,n)));}
let abstractSizes=0;
for(let n=2;n<=43;n++){// Abstract PSD Z-matrix: baseline a, additional symmetric weights; add row slack, then subtract a PSD diagonal.
let W=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0n:a+BigInt((i+j+3*i*j)%11)*1000000n*512n));let sums=W.map(row=>row.reduce((s,x)=>s+x,0n));if(sums.some(x=>x>A))continue;
let R=W.map((row,i)=>row.map((w,j)=>i===j?A-(A-sums[i])/2n:-w));abstractSizes++;
for(let p=0;p<16;p++){let v=Array.from({length:n},(_,i)=>BigInt((i*i+3*p*i+p*p)%13-6));let z=scalar(R,v);assert(z.uniform>=0n&&z.corrected>=0n,'abstract PSD Z');matrixChecks+=2;}}
let n=43n,b=L-n*a;assert(b>0n,'positive inverse');let S=15n*D;assert(a*S>2n*a*b,'strict improvement over uniform at S=15');controls++;
// A row vector with sum 15 and sum of squares between both upper envelopes (not a physical code).
let rs=[4998n,...Array(42).fill(31n)];let sr=rs.reduce((s,x)=>s+x,0n),sq=dot(rs,rs);
assert(sr===6300n,'row sum 15');
assert(sq*D<=2n*A*sr*420n,'uniform abstract pass');
assert(b*(L*sr*420n-D*sq)<a*sr*sr*D,'corrected abstract reject');controls++;
// Invalid smaller spectral upper bound rejected by 2x2 Laplacian K with eigenvalue 2A.
let rr=[[A,-A],[-A,A]],vv=[1n,-1n],rv=rr.map(x=>dot(x,vv));
assert((2n*A-1n)*dot(vv,rv)<dot(rv,rv),'wrong spectral ceiling');controls++;
return {D:String(D),A:String(A),a:String(a),L:String(L),h43:String(b),physical_scalar_checks:physicalChecks,abstract_matrix_checks:matrixChecks,abstract_sizes:abstractSizes,quartet_subsets_checked:quartetChecks,negative_and_strict_controls:controls,known_D5_points:40,strict_threshold:S>2n*b,uniform_at_S15:String(2n*A*15n),row_vector_sq:String(sq)};
}
console.log(JSON.stringify(check(),null,2));
