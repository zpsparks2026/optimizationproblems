// Original exact finite-field controls; not native or universal proof.
function check(){
 const p=1009, mod=x=>((x%p)+p)%p,z=()=>[0,0,0,0],I=[1,0,0,1],add=(a,b)=>a.map((x,i)=>mod(x+b[i])),sc=(a,k)=>a.map(x=>mod(x*k)),mul=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])],eq=(a,b)=>a.every((x,i)=>x===b[i]),zero=a=>eq(a,z());
 const invs=x=>{x=mod(x);if(!x)throw Error("zero");let a=1,b=x,e=p-2;while(e){if(e&1)a=mod(a*b);b=mod(b*b);e>>=1}return a},inv=a=>sc([a[3],-a[1],-a[2],a[0]],invs(a[0]*a[3]-a[1]*a[2]));
 const trim=a=>{while(a.length>1&&zero(a[a.length-1]))a.pop();return a},pa=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]||z(),b[i]||z()))),ps=(a,k)=>trim(a.map(x=>sc(x,k))),sh=(a,k)=>Array.from({length:k},z).concat(a),pm=(a,b)=>{let c=Array.from({length:a.length+b.length-1},z);a.forEach((x,i)=>b.forEach((y,j)=>{c[i+j]=add(c[i+j],mul(x,y))}));return trim(c)},der=a=>a.length<=1?[z()]:a.slice(1).map((x,i)=>sc(x,i+1)),pe=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>eq(a[i]||z(),b[i]||z())).every(Boolean);
 let state=915;const rand=()=>{state=(state*48271)%2147483647;return state%p},mat=()=>Array.from({length:4},rand),req=(x,m)=>{if(!x)throw Error(m)};
 const out={cases:0,singular_padding_cases:0,padding_identities:0,quotient_scalar_entries:0,wrong_order_rejected:0,derivative_omission_rejected:0,noncommuting_padding_rejected:0,spectral_cubic_checks:0,resolvent_checks:0,matched_eigenvector_checks:0,wrong_sign_control_rejected:0,tradeoff_checks:0};
 for(let n=4;n<=14;n++)for(let rep=0;rep<30;rep++){
  const F=[I,...Array.from({length:n},mat)], A=[1,0,0,2], P=[A,...Array.from({length:n-1},mat)],W=[A,...Array.from({length:n-1},mat)],q2=invs(mod(200*200)),tau=invs(n);
  let T=[rep%2?0:rand(),0,0,rand()||1],Fp=F.slice(),L;
  while(true){L=add(F[n],T);try{inv(L);break}catch{T[3]=mod(T[3]+1)}}
  Fp[n]=L;const Li=inv(L), Flo=F.slice(0,n);
  if(mod(T[0]*T[3])===0)out.singular_padding_cases++;
  const H=pa(pm(P,[T]),ps(pm([T],W),-1));req(zero(H[0]),"commuting constant");
  const rem=a=>{let b=trim(a.slice());while(b.length>n){let k=b.length-1-n,c=mul(Li,b[b.length-1]);b=pa(b,ps(sh(pm(Fp,[c]),k),-1))}return b};
  const minus1=a=>{let b=rem(a),c=pa(b,ps(pm(Fp,[b[0]||z()]),-1));req(zero(c[0]),"inverse constant");return trim(c.slice(1).length?c.slice(1):[z()])},minus2=a=>minus1(minus1(a));
  const E=f=>pa(pa(pm(P,f),ps(sh(f,2),q2)),pa(ps(sh(der(f),3),-mod(tau*q2)),ps(pm(f,W),-1)));
  const e=E(F),ep=E(Fp);req(pe(ep,pa(e,sh(H,n))),"padding identity");out.padding_identities++;
  const H1=H[1]||z(), Hp=pa(H,ps([z(),H1],-1)),G=pm(pm(Flo,[Li]),Hp).slice(2);
  const lhs=minus2(ep),rhs=pa(pa(minus2(e),sh([H1],n-1)),ps(rem(G),-1));
  req(pe(lhs,rhs),"quotient");out.quotient_scalar_entries+=4*n;
  const wrong=pa(pa(minus2(e),sh([H1],n-1)),ps(rem(pm(pm([Li],Flo),Hp).slice(2)),-1));
  if(!pe(lhs,wrong))out.wrong_order_rejected++;
  const omitted=pa(pm(P,Fp),pa(ps(sh(Fp,2),q2),ps(pm(Fp,W),-1)));if(!pe(lhs,minus2(omitted)))out.derivative_omission_rejected++;
  const Tbad=[0,1,0,0];if(!zero(add(mul(A,Tbad),sc(mul(Tbad,A),-1))))out.noncommuting_padding_rejected++;
  out.cases++;
 }
 const id3=[1,0,0,0,1,0,0,0,1],a3=(a,b)=>a.map((x,i)=>mod(x+b[i])),s3=(a,k)=>a.map(x=>mod(x*k)),m3=(a,b)=>Array.from({length:9},(_,i)=>{const r=Math.floor(i/3),c=i%3;return mod(a[3*r]*b[c]+a[3*r+1]*b[c+3]+a[3*r+2]*b[c+6])}),e3=(a,b)=>a.every((x,i)=>x===b[i]),mvec=(a,v)=>Array.from({length:3},(_,i)=>mod(a[3*i]*v[0]+a[3*i+1]*v[1]+a[3*i+2]*v[2]));
 const w=Array.from({length:p-2},(_,i)=>i+2).find(x=>mod(x*x*x)===1),beta=Array.from({length:p-1},(_,i)=>i+1).find(x=>mod(x*x)===3);
 req(w&&beta,"roots");const star=(a,sigma)=>[0,mod(-sigma*(a-mod(a*w))),mod(-sigma*(a-mod(a*w*w))),1,0,0,1,0,0];
 for(const a of [1,w,mod(w*w)])for(const sig of [1,-1]){const M=star(a,sig),M2=m3(M,M);req(e3(m3(M2,M),s3(M,-3*sig*a)),"cubic");out.spectral_cubic_checks++;if(sig===1){const B=a3(M,s3(id3,-beta)),Q=a3(a3(M2,s3(M,beta)),s3(id3,mod(3+3*a))),scale=mod(-beta*mod(3+3*a));req(scale!==0&&e3(m3(B,Q),s3(id3,scale))&&e3(m3(Q,B),s3(id3,scale)),"inverse identity");out.resolvent_checks+=2}}
 const W=star(1,-1),v=[beta,1,1];req(e3(mvec(W,v),s3(v,beta)),"W eigenvector");out.matched_eigenvector_checks++;
 if(e3(mvec(a3(W,s3(id3,-beta)),v),[0,0,0]))out.wrong_sign_control_rejected++;
 for(let M=0;M<=32;M++)for(let L=1;L<=128;L++){const m=BigInt(M),l=BigInt(L);req(3n*l+(240n*m+2800n)*l*l+120n*m*l*l*l<=(2803n+360n*m)*l*l*l,"cubic gate");out.tradeoff_checks++}
 req(out.wrong_order_rejected===out.cases&&out.derivative_omission_rejected===out.cases&&out.noncommuting_padding_rejected===out.cases&&out.wrong_sign_control_rejected===1,"negative controls");return out;
}
console.log(JSON.stringify(check(),null,2));
