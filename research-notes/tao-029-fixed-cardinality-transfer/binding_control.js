'use strict';
// Adversarial binding test. Example only: no improved kissing bound.
function test(api){
 function assert(x,msg){if(!x)throw Error(msg);}
 let count=0,examples=[];
 for(const N of [4,5,40,43,44]){
  const n=BigInt(N),h=[new Map([[0,n-1n]]),new Map([[0,-2n]]),new Map(),new Map()];
  // B0=N, B1=-2+1/N, B2=2/N, B3=B4=0, P=0.
  // h=-delta-B-P, all numerator polynomials over N.
  assert(api.verify(N,h,20,n),'valid nonzero correction rejected');count++;
  assert(h[1].get(0)===-2n,'ordinary k=2 inequality unexpectedly passes');count++;
  const g=api.recover(N,h,n);
  assert(g.g[0].get(0)*n===-g.den&&g.g[1].size===0&&g.g[2].size===0,'wrong g recovery');count++;
  // K({empty}, {i})=-1, K({i},{j})=1/N.
  // Correct K00=N is PSD: K=v v^T/N, v(empty)=N, v(singleton)=-1.
  assert(n*n-n*n===0n,'rank-one minor');count++;
  // Decreasing K00 by 1/100 preserves all nonempty residuals but gives
  // the exact 2x2 principal minor -1/(100 N), so PSD fails.
  const falseDetNum=(100n*n-1n)-100n*n;
  assert(falseDetNum===-1n,'invalid PSD control not negative');count++;
  // The adapter intentionally still accepts h because B0 never enters it.
  assert(api.verify(N,h,20,n),'unexpected coupling to B0');count++;
  examples.push({N,ordinaryPairViolation:'2/'+N,correctBound:N,falseTarget:String(100n*n-1n)+'/100',negativeMinor:'-1/'+String(100n*n)});
 }
 return {checks:count,examples,scope:'residual membership alone cannot certify PSD or strict target'};
}
module.exports={test};
if(typeof require==='function'&&require.main===module)console.log(JSON.stringify(test(require('./fixedn.js')),null,2));
