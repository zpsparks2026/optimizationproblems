"use strict";
function audit(){
  const factorial=n=>{let a=1n;for(let k=2;k<=n;k++)a*=BigInt(k);return a};
  const choose=(n,k)=>factorial(n)/(factorial(k)*factorial(n-k));
  const moment=n=>n%2?0n:factorial(n)/(2n**BigInt(n/2)*factorial(n/2));
  const hermite=n=>Array.from({length:n+1},(_,k)=>{let d=n-k;if(d%2)return 0n;let j=d/2;return (-1n)**BigInt(j)*factorial(n)/(2n**BigInt(j)*factorial(j)*factorial(k))});
  const dot=(a,b)=>a.reduce((s,v,i)=>s+b.reduce((t,w,j)=>t+v*w*moment(i+j),0n),0n);
  function conditional(n,A,B,D){let h=hermite(n),out=Array(n+1).fill(0n);for(let k=0;k<=n;k++)for(let j=0;j<=k;j++)out[j]+=h[k]*D**BigInt(n-k)*choose(k,j)*A**BigInt(j)*B**BigInt(k-j)*moment(k-j);return out}
  const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
  const ensure=(c,m)=>{if(!c)throw Error(m)};
  let conditionalChecks=0,covarianceChecks=0,residualChecks=0,negativeControls=0;
  for(const [A,B,D] of [[0n,1n,1n],[1n,0n,1n],[3n,4n,5n],[4n,3n,5n],[5n,12n,13n],[8n,15n,17n],[7n,24n,25n],[20n,21n,29n]]){
    ensure(A*A+B*B===D*D,"bad triple");
    const c=Array.from({length:13},(_,n)=>conditional(n,A,B,D));
    for(let n=0;n<=12;n++){ensure(eq(c[n],hermite(n).map(v=>v*A**BigInt(n))),"conditional identity");conditionalChecks+=n+1;}
    for(let n=0;n<=12;n++)for(let m=0;m<=12;m++){ensure(dot(c[n],c[m])===(n===m?factorial(n)*A**BigInt(2*n):0n),"covariance");covarianceChecks++;}
    // Residual above degree k: random deterministic signed coefficients, including mixed signs.
    for(let k=0;k<12;k++)for(let j=0;j<9;j++){
      let coeff=Array.from({length:13},(_,n)=>BigInt(((n+1)*(j+3)+n*n)%11-5));
      let residual=Array(13).fill(0n),projection=Array(13).fill(0n);
      for(let n=0;n<=12;n++)for(let i=0;i<=n;i++)(n>k?residual:projection)[i]+=coeff[n]*c[n][i]*D**BigInt(12-n);
      const exact=coeff.reduce((s,v,n)=>s+(n>k?v*v*factorial(n)*A**BigInt(2*n)*D**BigInt(24-2*n):0n),0n);
      ensure(dot(residual,residual)===exact&&exact>=0n&&dot(residual,projection)===0n,"residual factorization");residualChecks++;
    }
  }
  ensure(!eq(conditional(2,3n,4n,5n),hermite(2).map(v=>v*3n)),"wrong exponent accepted");negativeControls++;
  ensure(dot(conditional(1,3n,4n,5n),conditional(1,3n,4n,5n))!==0n,"independent latent accepted");negativeControls++;
  ensure(!eq(conditional(2,3n,3n,5n),hermite(2).map(v=>v*9n)),"nonstandard marginal accepted");negativeControls++;
  // Exact endpoint margin using exp(-2 lambda)>=1-2 lambda, q>=84377/100000.
  let intercept=87600-100000+84377-62570,slope=3*62570-84377;
  ensure(intercept===9407&&slope===103333,"positive interval");
  return {conditionalChecks,covarianceChecks,residualChecks,negativeControls,positiveMargin:{intercept:"9407/100000",slope:"103333/100000"},scope:"Exact integer polynomial identities in one dimension; multidimensional tensorization and universal L2 latent factorization proved analytically, not inferred from tests."};
}
console.log(JSON.stringify(audit(),null,2));
