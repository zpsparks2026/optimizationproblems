// Original exact finite-field controls; not native or universal proof.
function check(){
 const p=1009, mod=x=>((x%p)+p)%p, z=()=>[0,0,0,0], I=[1,0,0,1], add=(a,b)=>a.map((x,i)=>mod(x+b[i])), sc=(a,k)=>a.map(x=>mod(x*k)), mul=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])], eq=(a,b)=>a.every((x,i)=>x===b[i]), zero=a=>eq(a,z());
 const invs=x=>{x=mod(x);if(!x)throw Error("zero");let a=1,b=x,e=p-2;while(e){if(e&1)a=mod(a*b);b=mod(b*b);e>>=1}return a};
 const inv=a=>sc([a[3],-a[1],-a[2],a[0]],invs(a[0]*a[3]-a[1]*a[2]));
 const trim=a=>{while(a.length>1&&zero(a[a.length-1]))a.pop();return a}, pa=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]||z(),b[i]||z()))), ps=(a,k)=>trim(a.map(x=>sc(x,k))), sh=(a,k)=>Array.from({length:k},z).concat(a), pm=(a,b)=>{let c=Array.from({length:a.length+b.length-1},z);a.forEach((x,i)=>b.forEach((y,j)=>{c[i+j]=add(c[i+j],mul(x,y))}));return trim(c)}, der=a=>a.length<=1?[z()]:a.slice(1).map((x,i)=>sc(x,i+1)), pe=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>eq(a[i]||z(),b[i]||z())).every(Boolean);
 let state=517;const rand=()=>{state=(state*48271)%2147483647;return state%p}, mat=()=>Array.from({length:4},rand);
 const out={cases:0,padding_identities:0,quotient_entries:0,wrong_order_rejected:0,derivative_omission_rejected:0,scalar_thresholds:0,tradeoff_checks:0};
 const req=(x,msg)=>{if(!x)throw Error(msg)};
 for(let n=4;n<=14;n++)for(let rep=0;rep<30;rep++){
  const F=[I,...Array.from({length:n},mat)], A=mat(), P=[A,...Array.from({length:n-1},mat)], W=[A,...Array.from({length:n-1},mat)], K=pa(P,ps(W,-1)), q=200, q2=invs(mod(q*q)), tau=invs(n);
  let lambda=8,Fp=F.slice();while(true){Fp[n]=add(F[n],sc(I,lambda));try{inv(Fp[n]);break}catch{lambda++}}
  const rem=a=>{let b=trim(a.slice()), fi=inv(Fp[n]);while(b.length>n){let k=b.length-1-n, c=mul(fi,b[b.length-1]);b=pa(b,ps(sh(pm(Fp,[c]),k),-1))}return b};
  const minus1=a=>{let b=rem(a),c=pa(b,ps(pm(Fp,[b[0]||z()]),-1));req(zero(c[0]),"inverse constant");return trim(c.slice(1).length?c.slice(1):[z()])};
  const minus2=a=>minus1(minus1(a));
  const E=f=>pa(pa(pm(P,f),ps(sh(f,2),q2)),pa(ps(sh(der(f),3),-mod(tau*q2)),ps(pm(f,W),-1)));
  const e=E(F), ep=E(Fp);req(pe(ep,pa(e,ps(sh(K,n),lambda))),"padding");out.padding_identities++;
  const K1=K[1]||z(), Kplus=pa(K,ps([z(),K1],-1)), G=pm(F,Kplus).slice(2);const lhs=minus2(ep), rhs=pa(pa(minus2(e),sh([sc(K1,lambda)],n-1)),ps(rem(G),-1));
  req(pe(lhs,rhs),"quotient");out.quotient_entries+=4*n;
  const wrong=pa(pa(minus2(e),sh([sc(K1,lambda)],n-1)),ps(rem(pm(Kplus,F).slice(2)),-1));if(!pe(lhs,wrong))out.wrong_order_rejected++;
  const omitted=pa(pm(P,Fp),pa(ps(sh(Fp,2),q2),ps(pm(Fp,W),-1)));if(!pe(lhs,minus2(omitted)))out.derivative_omission_rejected++;
  out.cases++;
 }
 for(let n=8;n<=512;n++){req(79n*50n<=20n*(2n**BigInt(n)),"large padding bound");req(8n*(2n**BigInt(n))-3n>4n*(2n**BigInt(n)),"inverse bound");out.scalar_thresholds+=2}
 for(let n=4;n<=128;n++)for(let L=1;L<=64;L++){const b=BigInt(L),d=2n**BigInt(n);req( (60n+730n*b)*b+3n*b<=793n*b*b,"tradeoff majorant");req(d>0n,"power");out.tradeoff_checks++}
 req(out.wrong_order_rejected===out.cases&&out.derivative_omission_rejected===out.cases,"negative controls");return out;
}
console.log(JSON.stringify(check(),null,2));
