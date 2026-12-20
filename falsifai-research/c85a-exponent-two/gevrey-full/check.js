"use strict";
const assert=require("node:assert/strict");
const out={weights:{prefix:0,supermultiplicative:0,derivative:0,integration:0,factorial:0,flatNegative:0},formal:{cases:0,leftRightInverseEntries:0,inverseDerivativeEntries:0,reverseResidualEntries:0,forwardRecurrenceEntries:0,reverseRecurrenceEntries:0,wrongSignRejected:0}};
for(let n=3;n<=64;n++){
 const N=BigInt(n), M=4*n+4, W=[1n], fac=[1n];
 for(let m=1;m<=M;m++){W.push(W[m-1]*BigInt(Math.max(n,m)));fac.push(fac[m-1]*BigInt(m));}
 for(let m=0;m<=n;m++){assert.equal(W[m],N**BigInt(m));out.weights.prefix++;}
 for(let m=n;m<=M;m++){assert.equal(W[m]*fac[n],N**N*fac[m]);out.weights.factorial++;}
 for(let i=0;i<=M;i++)for(let j=0;i+j<=M;j++){assert(W[i]*W[j]<=W[i+j]);out.weights.supermultiplicative++;}
 for(let m=0;m<=M-2;m++){
  const x=BigInt(m), A=BigInt(Math.max(n,m+1)), B=BigInt(Math.max(n,m+2));
  assert(x*x<=A*B);out.weights.derivative++;
  if(m>0){assert(A*B<=BigInt(Math.max(n,3*m))**2n);out.weights.integration++;}
  if(m>n){assert(x*x>N*N);out.weights.flatNegative++;}
 }
}
for(const p of [1009,1093]){
 const mod=x=>((x%p)+p)%p;
 const inv=x=>{let y=1;for(let i=0;i<p-2;i++)y=mod(y*x);return y;};
 const Z=()=>[0,0,0,0], I=[1,0,0,1];
 const add=(a,b)=>a.map((x,i)=>mod(x+b[i]));
 const sub=(a,b)=>a.map((x,i)=>mod(x-b[i]));
 const scale=(a,s)=>a.map(x=>mod(x*s));
 const mul=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])];
 let seed=917;
 const rand=()=>{seed=(seed*48271)%2147483647;return seed%p;};
 const mat=()=>[rand(),rand(),rand(),rand()];
 for(let n=3;n<=18;n++)for(let rep=0;rep<4;rep++){
  const m=2*n+5, tau=inv(n);
  const zero=()=>Array.from({length:m+1},Z);
  const pa=(a,b)=>a.map((x,i)=>add(x,b[i]));
  const ps=(a,b)=>a.map((x,i)=>sub(x,b[i]));
  const pm=(a,b)=>{const c=zero();for(let k=0;k<=m;k++)for(let j=0;j<=k;j++)c[k]=add(c[k],mul(a[j],b[k-j]));return c;};
  const der=a=>{const c=zero();for(let k=0;k+2<=m;k++)c[k+2]=scale(a[k],mod(tau*k));return c;};
  const U=mat(), V=mat(), W=mat(), F=[I,...Array.from({length:m},mat)], H=zero();H[0]=I;
  for(let k=1;k<=m;k++)for(let j=1;j<=k;j++)H[k]=sub(H[k],mul(F[j],H[k-j]));
  const e=zero();e[0]=I;
  for(const P of [pm(F,H),pm(H,F)]){assert.deepEqual(P,e);out.formal.leftRightInverseEntries+=4*(m+1);}
  assert.deepEqual(der(H),ps(zero(),pm(pm(H,der(F)),H)));out.formal.inverseDerivativeEntries+=4*(m+1);
  const L=zero(), R=zero();L[0]=R[0]=U;L[1]=V;R[1]=W;L[2]=I;
  const E=ps(ps(pm(L,F),der(F)),pm(F,R));
  const J=ps(ps(pm(R,H),der(H)),pm(H,L));
  assert.deepEqual(J,ps(zero(),pm(pm(H,E),H)));out.formal.reverseResidualEntries+=4*(m+1);
  for(let k=0;k+2<=m;k++){
   const f=add(add(sub(mul(U,F[k+2]),mul(F[k+2],U)),sub(mul(V,F[k+1]),mul(F[k+1],W))),scale(F[k],mod(1-tau*k)));
   const h=add(add(sub(mul(U,H[k+2]),mul(H[k+2],U)),sub(mul(W,H[k+1]),mul(H[k+1],V))),scale(H[k],mod(-1-tau*k)));
   assert.deepEqual(f,E[k+2]);assert.deepEqual(h,J[k+2]);
   out.formal.forwardRecurrenceEntries+=4;out.formal.reverseRecurrenceEntries+=4;
  }
  const wrong=ps(pa(pm(R,H),der(H)),pm(H,L));
  assert.notDeepEqual(wrong,J);out.formal.wrongSignRejected++;out.formal.cases++;
 }
}
console.log(JSON.stringify(out,null,2));
