function check(){
  const key=(r,s)=>`${r},${s}`, unpack=k=>k.split(",").map(Number), zero=()=>new Map();
  function put(A,r,s,v){const k=key(r,s), x=(A.get(k)||0n)+v;if(x)A.set(k,x);else A.delete(k);}
  function lin(...terms){let C=zero();for(const [A,c] of terms)for(const [k,v] of A){let [r,s]=unpack(k);put(C,r,s,v*c);}return C}
  function mul(A,B){let C=zero();for(const [ka,a] of A)for(const [kb,b] of B){const [r,k]=unpack(ka),[l,s]=unpack(kb);if(k===l)put(C,r,s,a*b)}return C}
  function comm(A,d){let C=zero();for(const [k,v] of A){const [r,s]=unpack(k);put(C,r+d,s,v);put(C,r,s-d,-v)}return C}
  function groups(A,d){const G=new Map();for(const [k,v] of A){const [r,s]=unpack(k),res=((s%d)+d)%d,id=key(r-s,res);if(!G.has(id))G.set(id,[]);G.get(id).push([s,v]);}return G}
  function flux(A,d){return [...groups(A,d).values()].map(g=>g.reduce((a,[s,v])=>a+v,0n))}
  function inv(A,d){if(flux(A,d).some(v=>v!==0n))return null;const J=zero();for(const [id,g] of groups(A,d)){const [off]=unpack(id);let lo=Math.min(...g.map(x=>x[0])),hi=Math.max(...g.map(x=>x[0]));for(let s=lo;s<=hi;s+=d){let v=g.reduce((a,[q,x])=>a+(q>=s?x:0n),0n);put(J,s+off-d,s,v)}}return J}
  function step(A,d,r,s){let v=0n;for(const [k,x] of A){const [a,b]=unpack(k);if(a-b===r-s+d&&(b-s)%d===0&&b>=s)v+=x}return v}
  const eq=(A,B)=>lin([A,1n],[B,-1n]).size===0;
  let seed=85;function rand(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m}
  function sparse(d){let A=zero();for(let i=0;i<5;i++)put(A,rand(7*d)-3*d,rand(7*d)-3*d,BigInt(rand(7)-3));return A}
  let recovered=0,commChecks=0,fluxReject=0,lastStepChecks=0,zeroTControl=0,nonzeroFluxAtLast=0;
  function ok(b){if(!b)throw Error("check failed")}
  function rhs(A,B,J,k,t){let C=lin([B[k],1n],[A[k],-1n]);for(let i=1;i<k;i++)C=lin([C,1n],[mul(J[k-i],B[i]),1n],[mul(A[i],J[k-i]),-1n]);if(k>1)C=lin([C,1n],[J[k-1],2n*t*BigInt(k-1)]);return C}
  for(let d=1;d<=3;d++)for(let N=2;N<=6;N++)for(let iter=0;iter<8;iter++){
    const t=BigInt(iter%3+1),A=[null],B=[null],J=[null],R=[null];
    for(let k=1;k<=N;k++){A[k]=sparse(d);J[k]=sparse(d);B[k]=zero();B[k]=lin([comm(J[k],d),1n],[rhs(A,B,J,k,t),-1n]);}
    for(let k=1;k<N;k++){let C=rhs(A,B,R,k,t);R[k]=inv(C,d);ok(R[k]!==null&&eq(R[k],J[k]));recovered++;ok(eq(comm(R[k],d),C));commChecks++;}
    for(let k=1;k<N;k++){let bad=B.slice(),E=zero();put(E,0,0,1n);bad[k]=lin([bad[k],1n],[E,1n]);ok(inv(rhs(A,bad,R,k,t),d)===null);fluxReject++;}
    // Last coefficient may have nonzero flux: choose an explicit mutation, and check telescoping on an enclosing window including tails.
    const E=zero();put(E,0,0,1n);B[N]=lin([B[N],1n],[E,1n]);let C=rhs(A,B,R,N,t);
    ok(flux(C,d).some(v=>v!==0n));nonzeroFluxAtLast++;
    for(let r=-9*d;r<=9*d;r++)for(let s=-9*d;s<=9*d;s++){ok(step(C,d,r-d,s)-step(C,d,r,s+d)===(C.get(key(r,s))||0n));lastStepChecks++;}
  }
  // t=0 control: with A1=0 and B1=E00, take the step J1=U*P_{<=0}.
  // Then J1 B1=E_{-1,0}, so another bounded step solves degree 4.
  for(let d=1;d<=3;d++){let C=zero();put(C,0,0,1n);ok(inv(C,d)===null);let C2=zero();put(C2,-d,0,1n);for(let r=-4*d;r<=4*d;r++)for(let s=-4*d;s<=4*d;s++){ok(step(C2,d,r-d,s)-step(C2,d,r,s+d)===(C2.get(key(r,s))||0n));zeroTControl++;}}
  return {fixtures:120,recovered,commChecks,fluxReject,nonzeroFluxAtLast,lastStepChecks,zeroTControl};
}
console.log(JSON.stringify(check(),null,2));
