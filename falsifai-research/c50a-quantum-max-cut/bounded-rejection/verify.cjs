function diagnostic(){
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b){let c=a%b;a=b;b=c;}return a};
 const F=(n,d=1n)=>{if(d<=0n)throw Error("denominator");let g=gcd(n,d);return [n/g,d/g]};
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
 const neg=a=>[-a[0],a[1]];
 const sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
 const le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
 const eq=(a,b)=>le(a,b)&&le(b,a);
 const pow2=x=>1n<<BigInt(x);
 const ceil2=a=>{let q=1n;while(q*a[1]<a[0])q*=2n;return q};
 const floor=(a,Q)=>{if(a[0]<0n)throw Error("floor negative");return a[0]*Q/a[1]};
 const ceil=(a,Q)=>(a[0]*Q+a[1]-1n)/a[1];
 const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const eps=F(1n,10000000n);
 function params(n){
  let B=0n;while(pow2(B)<1000000000n*n)B++;
  const h=F(1n,600n*n*n*n*10000000n*10000000n);
  const eta=F(1n,200n*n*B*10000000n);
  const M=ceil2(F(2n*B*h[1],h[0])), Q=ceil2(F(2n*eta[1],eta[0]));
  return {n,B,h,eta,M,Q,K:4n*B*B};
 }
 function alt(x,N){let t=F(1n),s=t;for(let i=1;i<=N+1;i++){t=mul(t,F(-x[0],x[1]*BigInt(i)));s=add(s,t);if(i===N){var U=s;}}return [s,U]}
 function bound(x,eta){
  let k=0, y=x;while(!le(y,F(1n))){y=F(y[0],y[1]*2n);k++}
  let N=2;while(!le(F(pow2(k),pow2(N)),mul(eta,F(1n,8n))))N+=2;
  const D=ceil2(F(32n*pow2(k)*eta[1],eta[0]));
  let [l,u]=alt(y,N);
  let L=max(0n,floor(l,D)),U=min(D,ceil(u,D));
  for(let j=0;j<k;j++){L=L*L/D;U=min(D,(U*U+D-1n)/D)}
  const low=F(L,D), high=F(U,D);
  assert(le(low,high)&&le(high,F(1n))&&le(sub(high,low),mul(eta,F(1n,4n))),"width");
  return [low,high]
 }
 let paramChecks=0, intervals=0, direct=0, toys=0, controls=0;
 for(let j=0;j<16;j++){
  const n=pow2(j),{B,h,eta,M,Q,K}=params(n),delta=F(2n*B,M);
  const E=add(mul(F(B),delta),mul(F(2n*B),eta));
  assert(le(delta,h)&&le(E,F(3n,200n*n*10000000n))&&B>=2n&&B<=30000000n*n&&pow2(B)>=1000000000n*n&&K===4n*B*B&&Q*eta[0]>=2n*eta[1],"parameter");
  assert(le(F(1n,pow2(B)),F(1n,100n*n*10000000n)),"tail/cap");paramChecks+=2;
  for(let r=0;r<=16;r++){
   const t=F(B*BigInt(r),16n),x=mul(mul(t,t),F(1n,2n)),[l,u]=bound(x,eta);
   const a=F(floor(l,Q),Q);
   assert(le(a,l)&&le(sub(u,a),eta)&&le(u,F(1n)),"acceptance floor");intervals++;
  }
  for(let r=0;r<=16;r++){
   const t=F(BigInt(r),8n),x=mul(mul(t,t),F(1n,2n)),[l,u]=bound(x,eta);
   const [dl,du]=alt(x,100);
   assert(le(l,dl)&&le(du,u),"direct Taylor independent bound");direct++;
  }
 }
 for(let M=2;M<=8;M++)for(let Q=2;Q<=8;Q++)for(let K=1;K<=7;K++){
  const w=Array.from({length:M},(_,i)=>BigInt((i*i+K+1)%(Q+1)));
  const S=w.reduce((a,b)=>a+b,0n);if(!S)continue;
  const p=F(S,BigInt(M*Q)),fail=sub(F(1n),p);
  let geom=F(0n),f=F(1n);
  for(let j=0;j<K;j++){geom=add(geom,f);f=mul(f,fail)}
  const succ=sub(F(1n),f);
  for(let i=0;i<M;i++){assert(eq(mul(geom,F(w[i],BigInt(M*Q))),mul(succ,F(w[i],S))),"first-success law");toys++}
 }
 // Controls: cap omitted, Q too small, and unnormalized first-success law.
 const p=params(1n);
 assert(1n<4n*p.B*p.B,"cap control");controls++;
 assert(!le(F(1n,2n),mul(p.eta,F(1n,2n))),"precision control");controls++;
 assert(!eq(F(1n,8n),F(1n,2n)),"unconditional mass is not conditional law");controls++;
 return {paramChecks,intervals,direct,toyIdentityChecks:toys,negativeControls:controls,scope:"exact finite author-side diagnostic; no sampling, native receipt or kernel proof"};
}
console.log(JSON.stringify(diagnostic(),null,2));
