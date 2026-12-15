// Original exact arithmetic controls; no dependencies.
function check(){
const p=1009,mod=x=>((x%p)+p)%p,pow=(a,n)=>{let r=1;while(n){if(n%2)r=mod(r*a);a=mod(a*a);n=Math.floor(n/2)}return r},iv=a=>{if(!mod(a))throw Error("zero inverse");return pow(mod(a),p-2)},assert=(b)=>{if(!b)throw Error("check failed")};
let range=0,triangular=0,ordered=0,negative=0,fourier=0,c030=0; 
for(let N=2;N<=24;N++)for(let seed=1;seed<=12;seed++){
 const a=Array.from({length:N},(_,i)=>mod((i+1)*(seed+3)+seed*seed)); const b=a.map((x,i)=>mod(x*x+17*i+seed)),w=a.map((x,i)=>mod(31*x+5*i+seed)),e=a.map((x,i)=>mod(11*x+7*i+3)),tau=iv(seed+N);
 const C=a.map((x,i)=>iv(a.reduce((v,y,j)=>i===j?v:mod(v*(x-y)),1))), L=(v,i)=>mod(a.reduce((s,x,j)=>j===i?s:s+mod(v[i]-v[j])*iv(a[i]-x),0));
 const dot=v=>mod(v.reduce((s,x,i)=>s+C[i]*x,0));
 assert(dot(a.map(()=>1))===0);assert(dot(a.map((_,i)=>L(b,i)))===0);range+=2;
 for(let d=1;d<N;d++){
  const v=a.map(x=>pow(x,d));const f=a.map((_,i)=>L(v,i)); 
  const expected=a.map(x=>{let z=0;for(let l=0;l<d;l++){let s=mod(a.reduce((acc,y)=>acc+pow(y,l),0));z=mod(z+pow(x,d-1-l)*s)}return mod(z-d*pow(x,d-1))});
  assert(f.every((x,i)=>x===expected[i]));assert(dot(f)===0);triangular+=N+1;
 }
 const E=mod(e.reduce((s,x)=>s+x,0));
 for(let root=0;root<N;root++){
  const F=mod(Array.from({length:N-1},(_,j)=>j+1).reduce((s,k)=>s+mod(w[root]+tau*k)*iv(a[root]-a[(root+k)%N]),0));
  let f=Array(N+3).fill(0);f[0]=1;
  for(let k=1;k<N;k++){
   const i=(root+k)%N,g=mod(a[root]-a[i]),edge=e[(root+k-1)%N],h=mod(b[root]-b[i]+w[root]),out=Array(N+3).fill(0);
   for(let d=1;d<=N+2;d++)out[d]=mod(iv(g)*mod((f[d-1]||0)+edge*(f[d-3]||0)-mod(h+tau*(d-2))*(out[d-2]||0)));
   f=out;
  }
  const lead=f[N-1],rel=mod((f[N+1]+e[(root+N-1)%N]*f[N-1])*iv(lead));
  assert(lead===C[root]);assert(rel===mod(E-L(b,root)-F));ordered+=2;
  const omit=mod(w[root]*Array.from({length:N-1},(_,j)=>j+1).reduce((s,k)=>s+iv(a[root]-a[(root+k)%N]),0));if(rel!==mod(E-L(b,root)-omit))negative++;
 }
}
let primitive=2;while(pow(primitive,504)===1||pow(primitive,336)===1||pow(primitive,144)===1)primitive++;
for(let N=2;N<=72;N++)if((p-1)%N===0){
 const a=Array.from({length:N},(_,i)=>pow(primitive,i*(p-1)/N));
 for(let d=0;d<N;d++)for(let i=0;i<N;i++){
  const got=mod(a[i]*a.reduce((s,x,j)=>j===i?s:s+mod(pow(a[i],d)-pow(x,d))*iv(a[i]-x),0));
  assert(got===(d===0?0:mod((N-d)*pow(a[i],d))));fourier++;
 }
}
for(let n=3;n<=501;n++){let den=4*n;for(let i=2;i<=n;i++){let a=2*n+i,c=den-a;let v=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);assert(v<=den*(den-1));c030++;}assert(49152*n*n+258*n<=50000*n*n);c030++;}
for(let k=1;k<=512;k++){assert(BigInt(65*(2*k+10))<=2n**BigInt(k+9));c030++}
const result={range,triangular,ordered,negative,fourier,c030};return result;
}
console.log(JSON.stringify(check(),null,2));
