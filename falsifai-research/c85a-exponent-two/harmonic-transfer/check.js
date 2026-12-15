function check(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const ceilLog2=n=>{let l=0n,p=1n;while(p<n){p*=2n;l++}return l};
 const out={harmonic_dyadic:0,static_rational:0,differential_rational:0,coefficient_bounds:0,transfer_rational:0,negative_controls:0};
 // Fraction arithmetic with positive denominators; no floating-point comparisons.
 const F=(a,b=1n)=>[BigInt(a),BigInt(b)];
 const add=([a,b],[c,d])=>[a*d+b*c,b*d];
 const mul=([a,b],[c,d])=>[a*c,b*d];
 const div=([a,b],[c,d])=>[a*d,b*c];
 const lt=([a,b],[c,d])=>a*d<c*b;
 const le=(x,y)=>!lt(y,x);
 const square=x=>mul(x,x);
 for(let k=1n;k<=2048n;k++){
  let ell=ceilLog2(8n*k+1n), M=k+1n;
  assert(1n+ceilLog2(4n*k)<=ell,"harmonic dyadic count");
  assert(8n*k+1n<=10n*k,"gap sum prefactor");
  for(let p=1n;p<=4n*k;p*=2n){let c=(4n*k-p<p?4n*k-p:p);assert(c<=p,"dyadic group size");out.harmonic_dyadic++}
  const q=F(1n,2500n*k*ell),delta=F(1n,100n),den=F(99n,100n);
  const S=F(10n*k*ell), W=F(60n*k*k*ell);
  assert(le(mul(F(2n),q),F(1n,6n*k)),"gap inverse admissibility");
  assert(lt(mul(S,q),delta),"D bound");
  assert(lt(div(mul(W,square(q)),square(den)),F(1n,10000n)),"w contraction");
  assert(lt(add(div(F(1n),den),div(mul(S,q),square(den))),F(103n,100n)),"R Lipschitz");
  assert(lt(add(div(delta,den),div(mul(q,add(S,mul(F(2n),mul(W,q)))),square(den))),F(1n,16n)),"remainder");
  out.static_rational+=5;
  const r2=F(1n,10000n*k*ell),R2=div(r2,F(1000000n*k*k));
  const d0=mul(F(3n*k*M),R2); // upper bound at tau<=1
  assert(lt(d0,F(1n,1000n)),"derivative norm");
  assert(lt(add(F(54n,1000n),mul(d0,F(1n,2n))),F(1n,2n)),"invariance");
  assert(lt(add(F(72n,1000n),d0),F(1n,8n)),"differential contraction");
  assert(lt(F(24n*M,4000000000n*k*k),F(1n,16n)),"Cauchy differential Lipschitz");
  out.differential_rational+=4;
  assert(9612n*9612n<=10000n*10000n,"coefficient majorant");
  assert(k*ell>=1n && 12n*k<=12n*k*k*ell,"sqrt lower bound");
  out.coefficient_bounds+=2;
  // Exact admissibility at the split-transfer worst case b*rho<=1 and rho<=1.
  for(let j=1n;j<=16n;j++){
   const rho=F(1n,j),b=F(j),scale=div(F(2n),rho);
   const Dscaled=add(add(scale,div(F(8n),rho)),add(b,div(F(1n),scale)));
   assert(le(Dscaled,div(F(12n),rho)),"D bound");
   const resid=add(mul(F(8n),mul(b,rho)),add(mul(F(4n),square(rho)),F(32n)));
   assert(le(resid,F(44n)),"corner");
   out.transfer_rational+=2;
  }
  if(k>=16n){assert(!lt(mul(S,F(1n,2500n)),delta),"mutated constant radius must fail this certificate");out.negative_controls++}
 }
 assert(120n*64n===7680n,"transfer prefactor");
 out.scope="Finite exact rational/integer controls for scalar inequalities only; not proof of complex operator norms or a native receipt.";
 return out;
}
console.log(JSON.stringify(check(),null,2));
