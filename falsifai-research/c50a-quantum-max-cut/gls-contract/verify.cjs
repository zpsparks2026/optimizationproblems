'use strict';
function verify(){
const abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
const F=(a,b=1n)=>{if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]), zero=()=>F(0n);
const dot=(a,b)=>a.reduce((s,v,i)=>add(s,mul(v,b[i])),zero());
const quadratic=(A,v)=>dot(v,A.map(row=>dot(row,v)));
let counts={matrices:0,psd:0,negative:0,negativeDiagonal:0,zeroPivotCross:0,positivePivot:0,zeroResidual:0,principalMinorChecks:0,normalizedSeparators:0,negativeControls:0};
function witness(A){
let n=A.length;
if(!n)return null;
for(let i=0;i<n;i++)if(A[i][i][0]<0n){counts.negativeDiagonal++;return Array.from({length:n},(_,j)=>F(i===j?1n:0n))}
for(let i=0;i<n;i++)if(A[i][i][0]===0n)for(let j=0;j<n;j++)if(A[i][j][0]!==0n){
counts.zeroPivotCross++;let v=Array.from({length:n},zero);v[i]=F(1n);let c=A[j][j];v[j]=neg(div(A[i][j],add(F(abs(c[0]),c[1]),F(1n))));return v
}
let i=A.findIndex((row,k)=>row[k][0]>0n);
if(i<0){counts.zeroResidual++;return null}
counts.positivePivot++;let J=Array.from({length:n},(_,k)=>k).filter(k=>k!==i);
let B=J.map(j=>J.map(k=>sub(A[j][k],div(mul(A[j][i],A[i][k]),A[i][i]))));
let u=witness(B);if(u===null)return null;
let v=Array.from({length:n},zero);J.forEach((j,k)=>v[j]=u[k]);v[i]=neg(div(dot(J.map(j=>A[i][j]),u),A[i][i]));return v
}
function det(A){if(A.length===0)return 1n;if(A.length===1)return A[0][0];return A[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(A.slice(1).map(row=>row.filter((_,k)=>k!==j))),0n)}
function test(A){
let n=A.length, psd=true;
for(let mask=1;mask<1<<n;mask++){let J=Array.from({length:n},(_,i)=>i).filter(i=>mask>>i&1);if(det(J.map(i=>J.map(j=>A[i][j])))<0n)psd=false;counts.principalMinorChecks++}
let B=A.map(r=>r.map(v=>F(v))),v=witness(B);counts.matrices++;
if(psd!==(v===null))throw Error("principal-minor disagreement");
if(v===null){counts.psd++;return}
counts.negative++;if(quadratic(B,v)[0]>=0n)throw Error("invalid witness");
// For fixed-diagonal matrices, a nonzero off-diagonal normal is necessary
// only when diagonal entries are all 1; test exact separator normalization then.
if(A.every((r,i)=>r[i]===1n)){
let d=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)d.push(neg(mul(F(2n),mul(v[i],v[j]))));
let m=d.reduce((m,a)=>abs(a[0])*m[1]>m[0]*a[1]?F(abs(a[0]),a[1]):m,F(0n));
if(m[0]===0n)throw Error("zero normal on fixed-diagonal domain");
let dn=d.map(x=>div(x,m));if(!dn.some(a=>abs(a[0])===a[1]))throw Error("normalization");
let s=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)s.push(F(A[i][j]));
let rhs=div(dot(v,v),m);if(sub(dot(dn,s),rhs)[0]<=0n)throw Error("nonseparating normal");counts.normalizedSeparators++;
}
}
for(let n of [2,3]){let I=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)I.push([i,j]);let total=5**I.length;for(let k=0;k<total;k++){let a=Array.from({length:n},()=>Array(n).fill(0n)),l=k;for(let [i,j] of I){a[i][j]=a[j][i]=BigInt(l%5-2);l=Math.floor(l/5)}test(a)}}
for(let k=0;k<729;k++){let A=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));let l=k;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){A[i][j]=A[j][i]=BigInt(l%3-1);l=Math.floor(l/3)}test(A)}
let A=[[0n,2n],[2n,1n]].map(r=>r.map(x=>F(x)));if(quadratic(A,[F(1n),F(1n)])[0]<=0n)throw Error("wrong-sign control failed");counts.negativeControls++;
let B=[[1n,2n],[2n,1n]].map(r=>r.map(x=>F(x)));if(quadratic(B,[F(1n),F(1n)])[0]<=0n)throw Error("unlifted-sign control failed");counts.negativeControls++;
let C=[[1n,1n],[1n,1n]].map(r=>r.map(x=>F(x)));if(witness(C)!==null)throw Error("singular PSD control failed");counts.negativeControls++;
return counts
}
console.log(JSON.stringify(verify(),null,2));
