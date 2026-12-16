"use strict";
function checkUniform(){
 const P=1009,m=x=>((x%P)+P)%P;let seed=61215,cases=0,entries=0,wrong=0,domain=0,extract=0;const rand=()=>{seed=(seed*48271)%2147483647;return seed%P};
 for(const d of [2,3])for(let z=0;z<30;z++){
  const N=8,Z=()=>Array(d*d).fill(0),I=()=>Z().map((_,i)=>i%(d+1)===0?1:0),add=(A,B)=>A.map((x,i)=>m(x+B[i])),mul=(A,B)=>Z().map((_,k)=>m(Array.from({length:d},(_,j)=>A[Math.floor(k/d)*d+j]*B[j*d+k%d]).reduce((a,b)=>a+b,0))),sc=(A,s)=>A.map(x=>m(x*s)),eq=(A,B)=>A.every((x,i)=>x===B[i]),S=()=>Array.from({length:N+1},Z),sm=(A,B)=>{let c=S();for(let n=0;n<=N;n++)for(let i=0;i<=n;i++)c[n]=add(c[n],mul(A[i],B[n-i]));return c},A=Z().map(rand),B=Z().map(rand),g=rand(),lambda=rand()||1;
  let H=S();H[1]=I();for(let n=2;n<=N;n++)for(let i=1;i<n-1;i++)H[n]=add(H[n],sc(mul(mul(mul(B,H[i]),A),H[n-1-i]),g));
  if(!eq(mul(A,H[1]),A)||!eq(mul(H[1],B),B))throw Error("extraction");extract+=2*d*d;
  let pairWrong=false;
  for(const [T,wrongT] of [[H.map(a=>sc(mul(a,A),lambda)),H.map(a=>sc(mul(A,a),lambda))],[H.map(a=>sc(mul(B,a),lambda)),H.map(a=>sc(mul(a,B),lambda))]]){
   let R=S();R[0]=I();for(let n=1;n<=N;n++)for(let i=1;i<=n;i++)R[n]=add(R[n],mul(T[i],R[n-i]));
   let Q=S();Q[0]=I();let term=S();term[0]=I();for(let k=1;k<=N;k++){term=sm(term,T);for(let n=0;n<=N;n++)Q[n]=add(Q[n],term[n]);}
   let W=S();W[0]=I();for(let n=1;n<=N;n++)for(let i=1;i<=n;i++)W[n]=add(W[n],mul(wrongT[i],W[n-i]));
   for(let n=0;n<=N;n++){if(!eq(R[n],Q[n]))throw Error("inverse mismatch");entries+=d*d;if(!eq(R[n],W[n]))pairWrong=true;}
  }if(pairWrong)wrong++;cases++;
 }
 // r=i/64, t=j/64. R=1/(r+t/2), alpha=(2i+j)/(2i+2j).
 // beta=(2i+j)/512<=3/8, and beta>=t/8. These inequalities
 // check the disk rescaling for all pairs by exact integer cross products.
 for(let i=0;i<=64;i++)for(let j=1;j<=64;j++){
  const a=2*i+j,b=2*(i+j);
  if(!(a*2>=b&&a<b&&4*(b-a)*64>=j*b&&a>=j&&a*b<512*a&&a<=256))throw Error("domain");
  // beta R=1/4 exactly. beta<alpha since b<512.
  domain++;
 }
 if(wrong!==cases)throw Error("wrong matrix order negative did not reject");
 return {modulus:P,seed:61215,cases,degree:Nsafe(),exact_inverse_coeff_entries:entries,coefficient_extraction_entries:extract,wrong_order_negative_cases:wrong,exact_disk_rescaling_grid_checks:domain,scope:"same-agent exact finite controls, not proof of multivalent distortion or operator transfer"};function Nsafe(){return 8}
}
console.log(JSON.stringify(checkUniform(),null,2));
