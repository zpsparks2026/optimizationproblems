"use strict";
// Exact integer/rational diagnostic for the universal rational exp enclosure.
// No Math.exp or floating-point comparison. Series is an independent test oracle.
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<=0n)throw Error("den");let g=gcd(a,b);return [a/g,b/g]}
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const sub=(a,b)=>F(a[0]*b[1]-b[0]*a[1],a[1]*b[1]);
const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
const eq=(a,b)=>le(a,b)&&le(b,a);
const pow=(a,n)=>F(a[0]**n,a[1]**n);
const one=F(1),zero=F(0);
function floorDyadic(x,Q){if(x[0]<0n)throw Error("negative");return x[0]*Q/x[1]}
function approx(t,k){
  let N=1n<<BigInt(k), Q=1n<<BigInt(2*k+2);
  if(t[0]<0n)throw Error("negative t");
  if(le(F(N),t))return zero;
  let a=floorDyadic(sub(one,div(t,F(N))),Q);
  for(let j=0;j<k;j++)a=a*a/Q;
  return F(a,Q);
}
function oracle(t,terms=32){
  // exp(-t) via alternating sums at t/m<=1, then exact integer power.
  let m=(t[0]+t[1]-1n)/t[1];if(m<1n)m=1n;
  let x=div(t,F(m)), term=one,s=one, lower,upper;
  for(let j=1;j<=terms;j++){
    term=div(mul(term,x),F(j));
    s=j%2?sub(s,term):add(s,term);
    if(j===terms-1)lower=s;
    if(j===terms)upper=s;
  }
  if(!le(zero,lower)||!le(lower,upper))throw Error("oracle");
  return [pow(lower,m),pow(upper,m)];
}
function check(c,msg){if(!c)throw Error(msg)}
let result={smallGrid:0,exactPowerEnclosures:0,roundedPowerErrors:0,largeK:0,tailCases:0,zeroCases:0,negativeControls:0};
const grid=Array.from({length:129},(_,i)=>F(i,8));
const bounds=grid.map(t=>oracle(t));
for(let k=1;k<=6;k++){
  const N=1n<<BigInt(k);
  for(let i=0;i<grid.length;i++){
    let t=grid[i],[lo,hi]=bounds[i],a=approx(t,k);
    let q=le(F(N),t)?zero:pow(sub(one,div(t,F(N))),N);
    check(le(q,lo)&&le(sub(hi,q),F(1,N)),"exact power enclosure");result.exactPowerEnclosures++;
    check(le(a,q)&&le(sub(q,a),F(1,2n*N)),"rounding loss");result.roundedPowerErrors++;
    check(le(a,lo)&&le(sub(hi,a),F(2,N)),"full enclosure");result.smallGrid++;
  }
}
for(let k of [10,20,40,64,128]){
  let N=1n<<BigInt(k);
  for(let t of [zero,F(1,8),F(1),F(2),F(5),F(8),F(16),F(1,N)]){
    let [lo,hi]=oracle(t,Math.max(32,k));
    let a=approx(t,k);
    check(le(a,lo)&&le(sub(hi,a),F(2,N)),"large k enclosure");result.largeK++;
  }
  for(let t of [F(N,2),sub(F(N),F(1,8)),F(N),F(2n*N)]){
    let a=approx(t,k);
    // Large tail: exact rational upper via e^t >= 2t.
    check(eq(a,zero)&&le(div(one,mul(F(2),t)),F(1,N)),"tail enclosure");result.tailCases++;
  }
  check(eq(approx(zero,k),one),"zero exact");result.zeroCases++;
}
// Negative controls: omitted clipping, exponent off by one, and too-small N.
let [lo,hi]=oracle(F(4));
check(!le(pow(F(-1),2n),hi),"unclipped even exponent");result.negativeControls++;
[lo,hi]=oracle(F(1));
check(!le(F(1,2),hi),"wrong exponent");result.negativeControls++;
[lo,hi]=oracle(F(2));
check(!le(lo,F(1,100)),"insufficient precision");result.negativeControls++;
console.log(JSON.stringify(result,null,2));
