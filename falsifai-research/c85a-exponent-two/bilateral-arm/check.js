const check = function(){
 let positive=0,negative=0;const counts={differential_columns:0,ordinary_columns:0,sharp_residual:0,weighted_bounds:0,negative:0};
 function assert(x,msg){if(!x)throw Error(msg);}
 const C="c";const term=(m,i,d,v,N)=>{if(!v||d>N)return;const k=String(i)+":"+d;let w=(m.get(k)||0n)+v;if(w)m.set(k,w);else m.delete(k);};
 const add=(a,b,s=1n)=>{for(const [k,v] of b){let w=(a.get(k)||0n)+s*v;if(w)a.set(k,w);else a.delete(k);}return a;};
 const eq=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
 function shift(m,d,v,N){let out=new Map();for(const[k,w]of m){let [i,p]=k.split(":");term(out,i,+p+d,v*w,N);}return out;}
 function test(n,q,h,mode){
  let N=n,Q=BigInt(q),H=BigInt(h),lam=Q*Q,a=new Map(),b=new Map();let av=-Q,bv=Q;
  for(let j=1;2*j-1<=N;j++){a.set(j,av);av*=lam+(mode==="omit-a-delta"?0n:H)*BigInt(2*j-1);}
  for(let k=0;2*k+1<=N;k++){b.set(k,bv);bv*=lam+(mode==="flip-b-delta"?H:-H)*BigInt(2*k+1);}
  if(mode==="wrong-sign")a.set(1,Q);
  function G(i){let m=new Map();term(m,i,0,1n,N);if(i===C){for(const[j,v]of a)term(m,-j,2*j-1,v,N);}else if(i>=0&&b.has(i))term(m,C,2*i+1,-b.get(i),N);return m;}
  function Aminus(m){let out=new Map();for(const[k,v]of m){let [i,p]=k.split(":");p=+p;if(i===C)term(out,0,p+1,Q*v,N);else{let j=+i;term(out,j+1,p,v,N);if(j===-1)term(out,C,p+1,-Q*v,N);}term(out,i,p+2,-H*BigInt(p)*v,N);}return out;}
  let failures=0,checked=0;
  for(const i of [C,...Array.from({length:2*N+7},(_,j)=>j-N-3)]){
   let lhs=Aminus(G(i)),rhs=i===C?shift(G(C),2,lam,N):G(i+1);
   if(i!==C&&i>=0&&b.has(i)&&mode!=="omit-T")add(rhs,shift(G(0),2*i+2,-Q*b.get(i),N));
   if(!eq(lhs,rhs))failures++;else checked++;
  }
  return {failures,checked};
 }
 for(let n=4;n<=64;n++){
  let r=test(n,n,n,"correct");assert(!r.failures,"differential "+n);counts.differential_columns+=r.checked;
  // Coefficients at z^m are bounded by 2^(j-1) or 1: scale back exactly using n^(j-1).
  let a=1n,b=1n,N=BigInt(n),den=1n;
  for(let j=1;2*j-1<=n;j++){assert(a<=2n**BigInt(j-1)*den,"a envelope");counts.weighted_bounds++;a*=N+BigInt(2*j-1);den*=N;}
  den=1n;for(let k=0;2*k+1<=n;k++){assert(b>=0n&&b<=den,"b envelope");counts.weighted_bounds++;b*=N-BigInt(2*k+1);den*=N;}
  for(const mode of ["omit-a-delta","flip-b-delta","wrong-sign","omit-T"]){assert(test(n,n,n,mode).failures>0,mode);negative++;counts.negative++;}
  // Scale G2 entries by 2 and the fourth-order equation by 2*n.
  const Nn=BigInt(n),g=j=>j<=0?1n:-1n, hh=j=>j>=2?-(Nn-2n):0n;
  for(let j=-n;j<=n;j++){assert(g(j)-g(j+1)===(j===0?2n:0n),"degree2");let lhs=hh(j)-hh(j+1),rhs=(j===1?Nn*g(j)+2n*(Nn-1n):0n)+2n*g(j);assert(lhs-rhs===-2n*g(j),"sharp residual");counts.sharp_residual+=2;}
  // A falsely zero fourth-order residual must fail at every non-boundary index.
  assert(hh(-1)-hh(0)!==2n*g(-1),"false exact fourth order");negative++;counts.negative++;
 }
 for(let N=4;N<=50;N++){
  let r=test(N,1,0,"correct");assert(!r.failures,"ordinary split");counts.ordinary_columns+=r.checked;
  // T U gauge: T e_j = e_{j+1} - z^(2j+2)e0 for j>=0, U otherwise.
  function T(i){let m=new Map();term(m,i+1,0,1n,N);if(i>=0)term(m,0,2*i+2,-1n,N);return m;}
  function J(i){let m=new Map();term(m,i,0,1n,N);if(i>=1)term(m,i-1,2,-1n,N);return m;}
  for(let j=-N-1;j<=N+1;j++){let lhs=T(j);if(j>=1)add(lhs,shift(T(j-1),2,-1n,N));assert(eq(lhs,J(j+1)),"ordinary complement");counts.ordinary_columns++;}
 }
 positive=counts.differential_columns+counts.ordinary_columns+counts.sharp_residual+counts.weighted_bounds;
 return {positive,negative,...counts,scope:"exact BigInt finite column polynomial tests and scalar residual identities; universal argument in NOTE.md, not native or Lean"};
};
console.log(JSON.stringify(check(),null,2));
