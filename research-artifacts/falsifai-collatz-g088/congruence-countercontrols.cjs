function exactSynthetic(){
 const m=8,k=13,s=3,ell=6,r=2,B=4,q=7n,M=9n,S=7n,rho=Array.from({length:m},(_,j)=>(j+s)%m),d=rho.map((v,j)=>(k+v-j)/m);
 const ck=(x,msg)=>{if(!x)throw Error(msg)};
 const V=x=>x.map((_,j)=>(j<ell?2n:1n)*x[(j-ell+m)%m]);
 const de=x=>V(x).map((v,j)=>v-x[j]),A=x=>x.map((v,j)=>2n**BigInt(d[j])*x[rho[j]]-3n*v);
 const invNum=x=>{let z=x.slice(),sum=x.slice();for(let t=1;t<m;t++){z=V(z);sum=sum.map((v,j)=>v+z[j])}return sum};
 const base=invNum(invNum(Array(m).fill(1n))),baseH=de(de(base));
 ck(baseH.every(x=>x===63n*63n),"base positive second");
 const R=Array(m);R[0]=1n;let j=0;
 for(let t=0;t<m;t++){
  let z=1n;while((2n**BigInt(d[j])*z-3n*R[j])%q!==0n)z++;
  ck(z<q,"unit");let u=rho[j];if(u===0)ck(z===R[0],"residue closure");else R[u]=z;j=u
 }
 ck(A(R).every(x=>x%q===0n)&&de(R).every(x=>x%q===0n),"relaxed rational residues");
 function test(Y,den,label){
  const hNum=de(de(Y)),fNum=A(Y);ck(hNum.every(x=>x%den===0n&&x>0n)&&fNum.every(x=>x%den===0n),"positive integral h and integer f");
  const h=hNum.map(x=>x/den),f=fNum.map(x=>x/den);
  const F=(u)=>{let z=0n,K=0;for(let t=0;t<r;t++){z=3n*z+2n**BigInt(K)*f[u];K+=d[u];u=rho[u]}return {z,K,u}};
  const I=Array.from({length:m},(_,j)=>{let i=(j-ell+m)%m,sigma=j<ell?1:0,R=F(i);ck(R.u===j&&R.K+sigma===B,"local return");return -(2n**BigInt(sigma))*R.z});
  const DI=de(I),N=h.map((x,j)=>M*M*x-S*I[j]-M*DI[j]);
  for(let j=0;j<m;j++)ck(N[j]*den===S*S*Y[j],"exact rational identity");
  let passed=N.map(x=>x%(S*S)===0n);ck(passed.every(x=>x===(den===1n)),"integer status");
  let mutantRejected=den===1n&&N.every(x=>(x+M*M)%(S*S)!==0n);
  return {label,Y:Y.map(String),den:String(den),h:h.map(String),f:f.map(String),N:N.map(String),passed,mutantRejected,binary:f.every(x=>x===1n||x===2n)}
 }
 return {clock:{m,k,s,ell,t:r,B,M:String(M),S:String(S)},integerControl:test(base,1n,"relaxed integer forcing"),rationalControl:test(base.map((v,j)=>q*v+R[j]),q,"relaxed rational forcing"),scope:"Both forcing vectors intentionally nonbinary: arithmetic congruence controls, NOT physical rational/positive integer Collatz cycles."}
}
console.log(JSON.stringify(exactSynthetic(),null,2));
