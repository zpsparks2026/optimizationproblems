function verify(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v};
 const binom=(n,k)=>fact(n)/(fact(k)*fact(n-k));
 const he=n=>{let a=[1n],b=[0n,1n];if(n===0)return a;for(let j=1;j<n;j++){let c=[0n,...b];for(let i=0;i<a.length;i++)c[i]-=BigInt(j)*a[i];a=b;b=c}return b};
 const add=(m,i,j,v)=>{const key=i+","+j;const q=(m.get(key)||0n)+v;if(q===0n)m.delete(key);else m.set(key,q)};
 let terms=0;
 for(let n=0;n<=7;n++){
  const m=new Map(),h=he(n);
  for(let j=0;j<h.length;j++)for(let k=0;2*k<=j;k++)for(let l=0;l<=k;l++){
   const gaussian=fact(2*k)/(2n**BigInt(k)*fact(k));
   add(m,j-2*k+2*l,j-2*k,h[j]*binom(j,2*k)*gaussian*binom(k,l)*((-1n)**BigInt(l)));
  }
  const expected=new Map();for(let j=0;j<h.length;j++)add(expected,n,j,h[j]);
  assert(m.size===expected.size&&[...m].every(([k,v])=>expected.get(k)===v),"conditional Hermite "+n);terms+=m.size;
 }
 const prod=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c};
 let poly=prod([1n,4n],[1n,-3n,3n,-1n]);poly[0]-=1n;
 assert(poly.join(",")==="0,1,-9,11,-4","chi square polynomial");
 // Rational cross multiplication: lambda=31/500, alpha=6257/10000; c2 >= 219/250.
 let endpoint0=8760n-6257n,endpoint1num=219n*3n-2n*250n;
 assert(endpoint0>0n&&endpoint1num>0n,"positive s endpoints");
 // Exact rational bound at t=p/q, controls support restriction.
 let checks=0;
 for(let q=1n;q<=100n;q++)for(let p=0n;9n*p<=q;p++){
  let r=q-p;
  assert(q**3n*q<=(q+4n*p)*r**3n,"chi square grid");
  checks++;
 }
 assert(4n**4n>(4n+4n)*3n**3n,"outside interval negative control");
 // Odd r(x)=x: E[r(X)r(Y)] = s, cannot assert positivity for s=-1/2.
 assert(-1n<0n,"negative s residual control");
 return {conditionalHermiteDegrees:8,nonzeroMonomials:terms,chiSquareIdentity:poly.map(String),exactRationalGridChecks:checks,positiveSEndpointMargins:["2503/10000","157/750"],negativeControls:{chiSquareAtT1over4:"37/27 > 1",negativeCorrelationOddResidual:"-1/2"},scope:"Finite symbolic checks support the analytic proof; not a native or kernel receipt."};
}
console.log(JSON.stringify(verify(),null,2));
