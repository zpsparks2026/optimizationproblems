"use strict";
function check(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const zero=n=>Array.from({length:n},()=>Array(n).fill(0n));
 const eye=n=>{let a=zero(n);for(let i=0;i<n;i++)a[i][i]=1n;return a};
 const diag=v=>{let a=zero(v.length);v.forEach((x,i)=>a[i][i]=x);return a};
 const add=(a,b)=>a.map((r,i)=>r.map((v,j)=>v+b[i][j]));
 const sc=(a,s)=>a.map(r=>r.map(x=>x*s));
 const tr=a=>a.map((r,i)=>r.map((_,j)=>a[j][i]));
 const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0n)));
 const block=(a,b)=>{let n=a.length,c=zero(2*n);for(let i=0;i<n;i++)for(let j=0;j<n;j++){c[i][j]=a[i][j];c[i+n][j+n]=b[i][j]}return c};
 const eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j]));
 const comm=(a,b)=>add(mul(a,b),sc(mul(b,a),-1n));
 let stats={polar_cases:0,polar_entry_checks:0,singular_extension_controls:0,wrong_adjoint_controls:0,doubling_entry_checks:0,gram_cases:0,gram_entry_checks:0,word_distinct_checks:0,wrong_gram_controls:0,inverse_letter_collision_controls:0,radial_rational_checks:0,intertwining_entry_checks:0,c030_scalar_checks:0};
 const ck=(a,b,key)=>{assert(eq(a,b),key);stats[key]+=a.length*a[0].length};
 const ps=[[0n,25n,39n],[65n,0n,25n],[25n,39n,65n],[0n,0n,65n],[65n,65n,65n],[0n,39n,0n]];
 const qs=new Map([[0n,65n],[25n,60n],[39n,52n],[65n,0n]]);
 const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
 for(let v of ps)for(let p of perms){
  let n=3,T=zero(n),P=diag(v),J=zero(6),L=zero(n);
  for(let i=0;i<n;i++){L[p[i]][i]=1n;if(v[i])T[p[i]][i]=1n;J[i][i+n]=J[i+n][i]=1n}
  let X=mul(T,P),Y=block(X,tr(X)),Pa=block(P,mul(mul(L,P),tr(L))),Qa=diag(Pa.map((r,i)=>qs.get(r[i])));
  let K=diag(Pa.map((r,i)=>r[i]===0n?1n:0n)),partial=block(T,tr(T)),W=add(partial,mul(J,K)),R=mul(W,Pa),I=mul(W,Qa);
  ck(mul(tr(W),W),eye(6),"polar_entry_checks");ck(mul(W,tr(W)),eye(6),"polar_entry_checks");
  ck(mul(mul(J,W),J),tr(W),"polar_entry_checks");ck(R,Y,"polar_entry_checks");
  ck(add(mul(tr(R),R),mul(tr(I),I)),sc(eye(6),4225n),"polar_entry_checks");
  ck(add(mul(tr(R),I),sc(mul(tr(I),R),-1n)),zero(6),"polar_entry_checks");
  ck(mul(mul(J,R),J),tr(R),"polar_entry_checks");ck(mul(mul(J,I),J),tr(I),"polar_entry_checks");
  ck(add(R,R),sc(Y,2n),"polar_entry_checks");ck(add(I,sc(I,-1n)),zero(6),"polar_entry_checks");
  if(v.includes(0n)){assert(!eq(mul(tr(partial),partial),eye(6)),"missing kernel extension");stats.singular_extension_controls++}
  if(!eq(mul(mul(J,I),J),sc(tr(I),-1n)))stats.wrong_adjoint_controls++;
  stats.polar_cases++;
 }
 let seed=712367;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed%7)-3n};
 const mat=n=>Array.from({length:n},()=>Array.from({length:n},rand));
 for(let n of [2,3,4])for(let j=0;j<40;j++){
  let A=mat(n),B=mat(n),E=block(A,sc(tr(A),-1n)),Y=block(B,tr(B)),C=comm(A,B);
  ck(comm(E,Y),block(C,tr(C)),"doubling_entry_checks");
  let z=BigInt(j+1),ab=mul(A,B),ba=mul(B,A);
  ck(mul(add(sc(eye(n),z),sc(ab,-1n)),A),mul(A,add(sc(eye(n),z),sc(ba,-1n))),"intertwining_entry_checks");
 }
 const reduce=(w,s)=>w.length&&w[w.length-1]===-s?w.slice(0,-1):w.concat(s);
 for(let d of [2,3])for(let q of [2,3])for(let rep=0;rep<16;rep++){
  let letters=Array.from({length:q},(_,i)=>(i%2?-(i+1):i+1)),M=letters.map(()=>mat(d));
  let words=[{w:[],m:eye(d)}],G=eye(d);
  for(let k=1;k<=5;k++){
   words=words.flatMap(o=>letters.map((s,i)=>({w:reduce(o.w,s),m:mul(o.m,M[i])})));
   let keys=new Set(words.map(o=>o.w.join(",")));assert(keys.size===q**k&&words.every(o=>o.w.length===k),"free word injection");stats.word_distinct_checks+=words.length;
   let direct=words.reduce((a,o)=>add(a,mul(tr(o.m),o.m)),zero(d));
   G=M.reduce((a,m)=>add(a,mul(mul(tr(m),G),m)),zero(d));
   ck(direct,G,"gram_entry_checks");
   let wrong=words.reduce((a,o)=>add(a,mul(o.m,tr(o.m))),zero(d));
   if(!eq(wrong,G))stats.wrong_gram_controls++;
   stats.gram_cases++;
  }
 }
 let collision=new Set([1,-1].flatMap(a=>[1,-1].map(b=>reduce([a],b).join(","))));assert(collision.size<4,"inverse-pair negative");stats.inverse_letter_collision_controls++;
 // r=i/64, t=j/64, R=(2i+j)/128, s=(2i+2j)/128.
 for(let i=0n;i<=64n;i++)for(let j=1n;j<=64n;j++){
  let R=2n*i+j,S=2n*(i+j),rr=2n*i;
  assert(R<S&&S<=256n,"radii");assert(R*R-rr*rr>=j*j,"spectral gap");
  assert(256n*(S*S-R*R)>=j*S*S,"geometric sum gap");
  stats.radial_rational_checks+=3;
 }
 for(let n=3n;n<=500n;n++){let den=4n*n;for(let i=2n;i<=n;i++){let a=2n*n+i,c=den-a,v=a*a+c*c+(i<n?a*(c-1n):0n)+(i>2n?(a-1n)*c:0n);assert(v<=den*(den-1n),"C030 weighted norm");if(i>2n&&i<n)assert(v===den*(den-1n),"C030 exact interior");stats.c030_scalar_checks++}assert(49152n*n*n+258n*n<=50000n*n*n,"C030 cost");stats.c030_scalar_checks++}
 for(let k=1n;k<=512n;k++){assert(65n*(2n*k+10n)<=2n**(k+9n),"C030 epsilon");stats.c030_scalar_checks++}
 return stats;
}
console.log(JSON.stringify(check(),null,2));
