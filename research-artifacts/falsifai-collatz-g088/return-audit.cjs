function auditReturn(){
 const abs=x=>x<0n?-x:x;const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};const ck=(v,s)=>{if(!v)throw Error(s)};
 const counts={clocks:0,masks:0,physicalMasks:0,shifts:0,positiveSignals:0,positivePhysicalSignals:0,firstReturnIdentities:0,secondReturnIdentities:0,positiveReturnChecks:0,negativeReturnChecks:0,scaledCongruences:0,integerCongruences:0,integerCongruencePasses:0,mutatedCongruencesRejected:0};let firstNegative=null,firstNontrivialCongruence=null;
 const V=(x,l)=>x.map((_,j)=>(j<l?2n:1n)*x[(j-l+x.length)%x.length]);const sub=(a,b)=>a.map((x,j)=>x-b[j]);const Delta=(x,l)=>sub(V(x,l),x);
 for(let m=2;m<=11;m++)for(let k=m+1;k<2*m;k++){
  const D=2n**BigInt(k)-3n**BigInt(m),s=2*m-k;if(D<=0n||gcd(BigInt(m),BigInt(s))!==1n)continue;
  counts.clocks++;let rho=Array.from({length:m},(_,j)=>(j+s)%m),d=rho.map((x,j)=>(k+x-j)/m);
  for(let mask=0;mask<(1<<m);mask++){
   counts.masks++;let e=Array.from({length:m},(_,j)=>(mask>>j)&1),f=e.map(x=>BigInt(1+x)),phys=e.every((x,j)=>d[j]+e[rho[j]]-x>=1);
   if(phys)counts.physicalMasks++;
   const F=(u,r)=>{let C=0n,K=0;for(let q=0;q<r;q++){C=3n*C+2n**BigInt(K)*f[u];K+=d[u];u=rho[u]}return {C,K,u}};
   let {C:P}=F(0,m),Y=Array(m),j=0;Y[0]=P;
   for(let q=0;q<m;q++){let w=3n*Y[j]+D*f[j],z=2n**BigInt(d[j]);ck(w%z===0n,"cycle numerator");let jj=rho[j];if(jj===0)ck(w/z===P,"closure");else Y[jj]=w/z;j=jj;}
   let g=D;for(const z of Y)g=gcd(g,z);let den=D/g;Y=Y.map(z=>z/g);
   for(let ell=1;ell<m;ell++){
    counts.shifts++;let t=1;while(t*s%m!==ell)t++;if(t>m/2)t-=m;
    let r=Math.abs(t),b=(k*t+ell)/m,B=Math.abs(b);ck(Number.isInteger(b)&&Math.sign(b)===Math.sign(t)&&B<=2*r,"signed clock");
    let M=t>0?3n**BigInt(r):2n**BigInt(B),S=t>0?2n**BigInt(B)-3n**BigInt(r):3n**BigInt(r)-2n**BigInt(B);ck(S!==0n&&gcd(S,6n)===1n,"coprime");
    let I=Array.from({length:m},(_,j)=>{let i=(j-ell+m)%m,sigma=j<ell?1:0;if(t>0){let R=F(i,r);ck(R.u===j&&R.K+sigma===b,"positive clock");return -(2n**BigInt(sigma))*R.C}else{let R=F(j,r);ck(R.u===i&&R.K===B+sigma,"negative clock");return R.C}});
    let G=Delta(Y,ell),h=Delta(G,ell),di=Delta(I,ell),positive=h.every(z=>z>0n);if(positive){counts.positiveSignals++;if(phys)counts.positivePhysicalSignals++}
    for(let j=0;j<m;j++){
     ck(M*G[j]===S*Y[j]+den*I[j],"first return");counts.firstReturnIdentities++;
     let N=M*M*h[j]-den*(S*I[j]+M*di[j]);ck(N===S*S*Y[j],"second return");counts.secondReturnIdentities++;counts[t>0?"positiveReturnChecks":"negativeReturnChecks"]++;
     ck((N%(den*S*S)===0n)===(Y[j]%den===0n),"scaled congruence");counts.scaledCongruences++;
     if(h[j]%den===0n&&phys&&positive){
      counts.integerCongruences++;let n=N/den;ck((n%(S*S)===0n)===(den===1n),"integer congruence");if(n%(S*S)===0n)counts.integerCongruencePasses++;
      if(abs(S)>1n&&gcd(M,S)===1n&&n%(S*S)===0n){ck((n+M*M)%(S*S)!==0n,"mutant");counts.mutatedCongruencesRejected++}
      if(abs(S)>1n&&!firstNontrivialCongruence)firstNontrivialCongruence={m,k,ell,t,mask,j,S:String(S),den:String(den),h:String(h[j]/den),pass:n%(S*S)===0n};
      if(n%(S*S)!==0n&&!firstNegative)firstNegative={m,k,ell,t,mask,j,S:String(S),den:String(den)};
     }
    }
   }
  }
 }
 ck(counts.positiveReturnChecks>0&&counts.negativeReturnChecks>0&&counts.positivePhysicalSignals>0,"nonvacuity");
 return {counts,firstNegative,firstNontrivialCongruence,limitation:"Integer h full-vector nontrivial acceptance is not presumed; the scaled congruence checks include rational inverses and are exact per coordinate."};
}
console.log(JSON.stringify(auditReturn(),null,2));
