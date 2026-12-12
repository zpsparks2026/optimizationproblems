// C071j exact supporting checks, Zach Sparks (falsIF.ai), GPT-6.2, 2026-12-12.
const result=(function checks(){
 const A=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let t=a%b;a=b;b=t}return a};
 const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),sub=(x,y)=>add(x,F(-y[0],y[1])),lt=(x,y)=>x[0]*y[1]<y[0]*x[1],le=(x,y)=>x[0]*y[1]<=y[0]*x[1];
 const str=x=>x[0]+"/"+x[1],sq=x=>mul(x,x);
 const atanh=(x,N)=>{let s=F(0),p=x;for(let k=0;k<N;k++){s=add(s,div(p,F(2*k+1)));p=mul(p,sq(x))}return [s,add(s,div(p,mul(F(2*N+1),sub(F(1),sq(x)))))]};
 const log2=mul(F(2),atanh(F(1,3),3)[0]);A(lt(F(69,100),log2),"log2");
 const beta=atanh(F(383,481),40);A(lt(F(136,125),beta[0]),"beta lower");A(lt(beta[1],F(108831,100000)),"beta upper");
 A(lt(F(305),sq(F(17465,1000))),"sqrt upper");A(lt(sq(F(17464,1000)),F(305)),"sqrt lower");
 const Cupper=div(mul(F(192,7),F(17465,1000)),sq(F(136,125))),Clower=div(mul(F(192,7),F(17464,1000)),sq(F(108831,100000)));
 A(lt(Cupper,F(405)),"asymptotic cap");A(lt(F(404),Clower),"negative asymptotic cap");
 A(le(mul(F(392),sq(F(800,69))),F(52695)),"H epsilon constant");
 A(le(mul(F(392),sq(F(900,69))),F(66692)),"A epsilon constant");
 A(lt(F(52694),mul(F(392),sq(F(800,69)))),"negative H rounding");
 A(lt(F(66691),mul(F(392),sq(F(900,69)))),"negative A rounding");
 A(lt(F(517,672),F(11,8)),"invariant");A(lt(F(351,32),F(11)),"terminal invariant");A(sub(F(1,8),F(10,84))[0]===1n&&sub(F(1,8),F(10,84))[1]===168n,"rho");
 let weights=0,rows=0,transfer=0,dyadic=0,negative=3;
 for(let nn=3;nn<=512;nn++){const n=BigInt(nn),h=4n*n;
  let P=1n,Q=1n;
  for(let i=2n;i<n;i++){const a=2n*n+i,c=2n*n-i-1n;P*=a;Q*=c;
   A(P>0n&&Q>0n,"weight positivity");
   A(a<=3n*c,"adjacent ratio");A(4n*a*c<=h*h,"c ratio");
   A(a*a+a*c<=h*h,"lift bound");weights+=3;
  }
  A(P*4n**(2n*(n-2n))>=Q*5n**(2n*(n-2n)),"d2 exponential lower");weights++;
  if(nn===128){A(P*3n**(2n*(n-2n))<Q*4n**(2n*(n-2n)),"negative d2 bound");negative++}
  for(let i=2n;i<=n;i++){const a=2n*n+i,b=2n*n-i,c=i<n?b-1n:0n,ap=i>2n?a-1n:0n;
   const s=a*a+b*b+a*c+ap*b;
   A(s<=h*h-h,"row Frobenius");rows++;
   if(i===n){A(s*1024n<841n*h*h,"terminal row");rows++}
  }
  const row1=add(add(F(11n*n),F(11n,84n*n)),F(363,672));A(le(row1,F(12n*n)),"weighted residual");transfer++;
  const old=add(add(F(378n*n*n),F(189n*n,2)),F(495,84));A(le(old,F(411n*n*n)),"old norm cap");transfer++;
  if(nn>=7){A(le(old,F(392n*n*n)),"sharp norm cap");transfer++;
   const k=n-6n;A(15n*n*2n**(n-1n+k)<=5n**(n-1n),"dyadic residual");
   A(4n*(n+1n)<5n*n,"dyadic induction");dyadic+=2;
   if(nn===7){A(lt(F(391n*n*n),old),"negative 391 majorant");negative++}
  }
 }
 // Independent noncommuting word arithmetic. Uu=Vv=1; Uv=Vu=0. No exhaustive-range identity.
 const reduce=w=>{const s=[];for(const t of w){const a=s[s.length-1];if((a==="U"||a==="V")&&(t==="u"||t==="v")){if(a.toLowerCase()!==t)return null;s.pop()}else s.push(t)}return s.join(" ")};
 const P0=()=>new Map(),mon=(c,...w)=>{const k=reduce(w);return k===null||c===0n?P0():new Map([[k,c]])};
 const plus=(...ps)=>{let r=P0();for(const p of ps)for(const [k,v]of p){let c=(r.get(k)||0n)+v;if(c)r.set(k,c);else r.delete(k)}return r};
 const scale=(p,c)=>new Map([...p].map(([k,v])=>[k,v*c]).filter(x=>x[1]!==0n));
 const words=k=>k===""?[]:k.split(" ");
 const times=(p,q)=>{let r=P0();for(const [a,c] of p)for(const [b,d]of q)r=plus(r,mon(c*d,...words(a),...words(b)));return r};
 const comm=(p,q)=>plus(times(p,q),scale(times(q,p),-1n));
 const eq=(p,q)=>plus(p,scale(q,-1n)).size===0;
 const u=mon(1n,"u"),v=mon(1n,"v"),U=mon(1n,"U"),V=mon(1n,"V");
 let lift=0,matrix=0,cancel=0;
 for(let n=3;n<=12;n++){const N=BigInt(n),H=4n*N,K=84n*N*N;
  const z=i=>i<=1||i>n?P0():mon(1n,"z"+i);
  const aa=i=>2n*N+BigInt(i),cc=i=>i>=n?0n:2n*N-BigInt(i)-1n;
  const pp=i=>i<=0||i>n?P0():plus(scale(times(z(i),V),-aa(i)),scale(times(z(i+1),U),-cc(i)));
  A(eq(times(pp(n),u),P0()),"terminal cancellation");cancel++;
  for(let i=1;i<=n;i++){
   A(eq(times(pp(i),u),scale(z(i+1),-cc(i))),"right-u formula");
   A(eq(times(pp(i),comm(u,pp(n))),times(times(pp(i),u),pp(n))),"nonlinear ordered cancellation");cancel+=2;
   if(i>=2){const e=plus(scale(times(times(v,z(i)),V),aa(i)),scale(times(times(v,z(i+1)),U),cc(i)),scale(times(times(u,z(i-1)),V),aa(i-1)),scale(times(times(u,z(i)),U),cc(i-1)));
    A(eq(plus(comm(v,pp(i)),comm(u,pp(i-1))),plus(scale(z(i),H),scale(e,-1n))),"TL exact");lift++}
  }
  const b=i=>i<1||i>n?P0():mon(1n,"b"+i);
  const I=mon(1n);
  const mat=()=>Array.from({length:n},()=>Array.from({length:n},P0));
  let D=mat(),X=mat(),R=mat();
  for(let i=0;i<n;i++){
   D[i][i]=plus(D[i][i],scale(v,K));
   if(i+1<n){D[i+1][i]=plus(D[i+1][i],scale(u,K));D[i][i+1]=plus(D[i][i+1],scale(I,BigInt(i+1)));X[i+1][i]=plus(X[i+1][i],scale(I,K))}
   D[i][n-1]=plus(D[i][n-1],times(b(i+1),u));X[i][n-1]=plus(X[i][n-1],b(i+1));
   R[i][i]=scale(I,K);
   let r=plus(scale(comm(v,b(i+1)),K),scale(comm(u,b(i)),K),scale(b(i+2),BigInt(i+1)),times(b(i+1),comm(u,b(n))),i===n-1?scale(I,-K*N):P0());
   R[i][n-1]=plus(R[i][n-1],r);
  }
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){let p=P0();for(let k=0;k<n;k++)p=plus(p,times(D[i][k],X[k][j]),scale(times(X[i][k],D[k][j]),-1n));A(eq(p,R[i][j]),"matrix commutator template");matrix++}
 }
 // Negative controls are wrong sufficient comparison claims, not counterexamples to the theorem.
 A(lt(beta[1],F(1089,1000)),"negative log lower");negative++;
 A(!eq(times(U,u),times(u,U)),"negative exhaustive relation");negative++;
 return {exact_weight_checks:weights,exact_row_checks:rows,exact_transfer_checks:transfer,exact_dyadic_checks:dyadic,noncommutative_lift_identities:lift,noncommutative_cancellation_identities:cancel,noncommutative_matrix_entries:matrix,negative_controls:negative,log2_lower:str(log2),beta_lower_bound:"136/125",beta_upper_bound:"108831/100000",asymptotic_upper_rational:str(Cupper),asymptotic_lower_for_this_majorant:str(Clower),scope:"Exact rational arithmetic and free-word identities; no finite-dimensional Cuntz witness, external independent review, native execution, or kernel certification."};
})();
console.log(JSON.stringify(result,null,2));
