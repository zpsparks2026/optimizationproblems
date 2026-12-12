'use strict';
function verify(){
 const add=(...vs)=>{const out=new Map;for(const v of vs)for(const [k,x] of v){const t=(out.get(k)||0n)+x;if(t)out.set(k,t);else out.delete(k)}return out};
 const sc=(a,v)=>new Map([...v].map(([k,x])=>[k,BigInt(a)*x]).filter(([,x])=>x!==0n));
 const sub=(a,b)=>add(a,sc(-1,b));
 const eq=(a,b)=>sub(a,b).size===0;
 const basis=k=>new Map([[k,1n]]);
 const swap=(i,j,k)=>((k>>i&1)===(k>>j&1))?k:k^(1<<i)^(1<<j);
 const S=(i,j,v)=>new Map([...v].map(([k,x])=>[swap(i,j,k),x]));
 const H=(i,j,v)=>sub(v,S(i,j,v));
 const dot=(a,b)=>[...a].reduce((s,[k,x])=>s+x*(b.get(k)||0n),0n);
 const check=(condition,label)=>{if(!condition)throw Error(label)};
 const counts={localColumns:0,starColumns:0,pairColumns:0,tripletSandwichColumns:0,starSharpness:0,negativeControls:0};
 for(let c=0;c<8;c++){
  const v=basis(c);
  check(eq(H(0,1,H(0,2,v)),sub(add(H(0,1,v),H(0,2,v)),add(H(1,2,v),H(0,2,H(0,1,v))))),"anticommutator");
  check(eq(H(0,1,H(0,1,v)),sc(2,H(0,1,v))),"projector");
  const T=w=>add(S(0,1,w),S(0,2,w),S(1,2,w));
  check(eq(T(T(v)),sc(3,T(v))),"triangle");
  counts.localColumns++;
 }
 const rows=[];
 for(let m=1;m<=7;m++){
  const a=m+1,N=1<<(m+2),K=Array.from({length:m},(_,i)=>i+2),pairs=K.flatMap((i,k)=>K.slice(k+1).map(j=>[i,j]));
  const Q=(i,v)=>add(...K.map(k=>H(i,k,v))), A=(i,v)=>sub(sc(a,v),Q(i,v)), R=v=>sub(sc(2,v),H(0,1,v));
  const C=v=>add(A(0,v),A(1,v)), M=v=>sub(sc(2,C(v)),sc(m+2,H(0,1,v)));
  const leaves=v=>add(...pairs.map(([i,j])=>H(i,j,v)));
  const rhs=v=>{const rv=R(v);return R(add(A(0,A(0,rv)),A(1,A(1,rv)),...pairs.map(([i,j])=>H(i,j,H(i,j,rv)))))};
  for(let c=0;c<N;c++){
   const v=basis(c);
   for(let i=0;i<2;i++){check(eq(add(A(i,A(i,v)),leaves(v)),sc(a,A(i,v))),"star SOS");counts.starColumns++}
   check(eq(R(C(R(v))),sc(2,M(v))),"triplet sandwich");counts.tripletSandwichColumns++;
   check(eq(rhs(v),sc(2*a,M(v))),"pair SOS");counts.pairColumns++;
  }
  const sharp=add(sc(m,basis(1)),...K.map(k=>sc(-1,basis(1<<k))));
  check(eq(Q(0,sharp),sc(a,sharp)),"sharp star");
  check(dot(sharp,sub(sc(a-1,sharp),Q(0,sharp)))<0n,"stronger star fails");
  counts.starSharpness++;counts.negativeControls++;
  const singlet=sub(basis(1),basis(2));
  check(eq(M(singlet),new Map),"singlet null");
  check(dot(singlet,sub(M(singlet),H(0,1,singlet)))<0n,"stronger pair fails");
  counts.negativeControls++;
  check(Array.from({length:N},(_,i)=>i).some(c=>!eq(rhs(basis(c)),sc(2*a-1,M(basis(c))))),"tampered scale");
  counts.negativeControls++;
  rows.push({m,dimension:N,starColumns:2*N,pairColumns:N,scale:2*a});
 }
 return {status:"PASS",arithmetic:"exact BigInt sparse computational basis",counts,rows,scope:"finite diagnostics only; arbitrary m follows from symbolic operator identities"};
}
console.log(JSON.stringify(verify(),null,2));
