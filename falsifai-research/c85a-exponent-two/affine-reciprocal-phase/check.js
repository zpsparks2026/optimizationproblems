"use strict";
function run(){
 const c={complete:0,complement:0,affine:0,ordered:0,rank:0,negative:0,c030:0};
 function prime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true}
 function assert(x){if(!x)throw Error("check failed "+JSON.stringify(c))}
 for(let n=2;n<=64;n++){
  let p=n+1;while(!prime(p))p+=n;
  const mod=x=>((x%p)+p)%p;
  function pow(x,k){let r=1;while(k){if(k%2)r=mod(r*x);x=mod(x*x);k=Math.floor(k/2)}return r}
  let w=2;while(w<p&&(pow(w,n)!==1||Array.from({length:n-1},(_,i)=>i+1).some(k=>pow(w,k)===1)))w++;
  assert(w<p);const a=Array.from({length:n},(_,i)=>pow(w,i)),inv=x=>{assert(x!==0);return pow(x,p-2)};
  function factor(poly,l){const q=Array(poly.length+1).fill(0);for(let i=0;i<poly.length;i++){q[i]=mod(q[i]+poly[i]);q[i+1]=mod(q[i+1]-l*poly[i])}return q}
  for(let v=0;v<n;v++){
   let full=[1],partial=[1],remaining=[1],g=inv(mod(a[v]*a[v])),s=0,sc=0;
   const other=Array.from({length:n},(_,j)=>j).filter(j=>j!==v);
   for(let k=0;k<other.length;k++){
    const j=other[k],l=inv(mod(a[v]*a[j]));full=factor(full,l);
    if(k<Math.floor(other.length/2))partial=factor(partial,l);else remaining=factor(remaining,l);
    const h=mod(a[v]-a[j]),hi=mod(inv(a[v])-inv(a[j]));
    for(let t=0;t<=3;t++){assert(mod(h+t*hi)===mod(h*(1-t*l)));c.affine++}
    s=mod(s+(k+1)*mod(a[v]*inv(h)));sc=mod(sc+(k+1)*mod(inv(a[v])*inv(hi)));
   }
   for(let k=0;k<n;k++){assert(full[k]===pow(g,k));c.complete++}
   let q=Array(n).fill(0);for(let i=0;i<partial.length;i++)for(let j=0;j<remaining.length;j++)q[i+j]=mod(q[i+j]+partial[i]*remaining[j]);
   for(let k=0;k<n;k++){assert(q[k]===full[k]);c.complement++}
   assert(mod(s+sc)===mod(n*(n-1)/2));c.ordered++;
   assert(full[1]!==0);c.negative++; // omitting center gauge leaves a nonzero first coefficient
  }
 }
 for(let n=2;n<=24;n++){
  const a=Array.from({length:n},(_,j)=>BigInt(j*j+3*j-2*n));
  for(let d=1;d<n;d++){
   const power=Array.from({length:d},(_,l)=>a.reduce((s,x)=>s+x**BigInt(l),0n));
   for(let v=0;v<n;v++){
    let left=0n;for(let j=0;j<n;j++)if(j!==v){let num=a[v]**BigInt(d)-a[j]**BigInt(d),den=a[v]-a[j];assert(num%den===0n);left+=num/den}
    let right=0n;for(let l=0;l<d;l++)right+=a[v]**BigInt(d-1-l)*power[l];right-=BigInt(d)*a[v]**BigInt(d-1);
    assert(left===right);c.rank++;
   }
  }
 }
 for(let n=3;n<=500;n++){let den=4*n;for(let i=2;i<=n;i++){let a=2*n+i,b=den-a;assert(a*a+b*b+(i<n?a*(b-1):0)+(i>2?(a-1)*b:0)<=den*(den-1));c.c030++}assert(49152*n*n+258*n<=50000*n*n);c.c030++}
 for(let k=1n;k<=512n;k++){assert(65n*(2n*k+10n)<=2n**(k+9n));c.c030++}
 return c;
}
console.log(JSON.stringify(run(),null,2));
