function checks(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 let offsets=0,positions=0,fourier=0,mutations=0,ratio=0,constant=0,numeric=0,transfer=0;
 for(let K=1;K<=160;K++){
  const N=8*K+1, even=[],odd=[];for(let j=1;j<=K;j++){let k=Math.ceil(j/2),s=j%2?1:-1;even.push(s*2*k);odd.push(s*(2*k-1))}
  const all=[0,...even,...odd];assert(new Set(all.map(x=>(x+N)%N)).size===all.length,"offset collision");assert(Math.max(...all)-Math.min(...all)<N/2,"chord range");offsets+=all.length;
  for(let j=1;j<=K;j++){let a=Math.floor(j/2),b=Math.ceil(j/2);
   for(let k=1;k<=b;k++){assert(a+k-1>=b-k,"positive imbalance");if(k<b){assert(a+k>=b-k,"positive monotonic")};ratio++}
   for(let k=1;k<=a;k++){assert(b+k-1>=a-k,"negative imbalance");ratio++}
   for(let r=1;r<b;r++){assert(2*r-1>0 && 2*r+1<N/2,"midpoint indices");ratio++}
   if(K<=48){for(let ar of [even,odd]){let aa=[0,...ar.slice(0,j)];const ld=x=>aa.filter(y=>y!==x).reduce((v,y)=>v+Math.log(2*Math.sin(Math.PI*Math.abs(x-y)/N)),0);
    let z=ld(0);for(let x of aa){assert(ld(x)+1e-9>=z,"numeric center check");numeric++}}}
   positions+=j;
  }
  let h=Array.from({length:N},(_,l)=>N-1-2*l),sum=h.reduce((a,b)=>a+b,0),abs=h.reduce((a,b)=>a+Math.abs(b),0);
  assert(sum===0 && 2*abs===N*N-1,"Fourier l1 identity");fourier+=2;
  for(let l=0;l<N;l++){assert(h[l]-h[(l+N-1)%N]===(l===0?2*(N-1):-2),"Fourier cyclic identity");fourier++}
  let bad=h.slice();bad[1]++;assert(bad[1]-bad[0]!==-2,"mutated Fourier identity accepted");mutations++;
  assert(N<=9*K && 8*K<=9*K && (2+2*K+4*Math.sqrt(K))<=9*K+1e-12,"norm constant");constant+=3;
  assert((N/4)*((N/4)*(3*Math.sqrt(K)+1))>=1,"Catalan condition H C0");constant++;
 }
 for(let n=3;n<=500;n++){let den=4*n;for(let i=2;i<=n;i++){let a=2*n+i,c=den-a,v=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);assert(v<=den*(den-1),"C030 weighted row");if(i>2&&i<n)assert(v===den*(den-1),"C030 interior");transfer++}
 assert(256*n*n>0&&49152*n*n+258*n<=50000*n*n,"C030 product");transfer++}
 for(let t=16;t<=8192;t++){let x=Math.sqrt(t/Math.log2(t)),K=Math.floor(x),v=13+(3+4/K)*(K+1)*(8+1.5*Math.log2(K))+2*t/K;assert(v<=27*Math.sqrt(t*Math.log2(t)),"quantitative optimization numeric");constant++}
 return {offsets,positions,fourier,mutations,ratio,constant,numeric,transfer,scope:"Exact integer identities and finite index controls; numeric sine/product and optimization checks supplemental only. Universal analytic proof in NOTE.md."};
}
console.log(JSON.stringify(checks(),null,2));
