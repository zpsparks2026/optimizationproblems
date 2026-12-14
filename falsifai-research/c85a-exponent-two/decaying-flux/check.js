"use strict";
const runChecks=function runChecks(){
 const abs=x=>x<0n?-x:x, key=(i,j)=>i+","+j, coords=k=>k.split(",").map(Number), W=(i,j)=>2n**BigInt(Math.abs(j)+Math.abs(i-j));
 const put=(a,i,j,v)=>{const k=key(i,j),z=(a.get(k)||0n)+v;if(z===0n)a.delete(k);else a.set(k,z)};
 const plus=(a,b,s=1n)=>{const z=new Map(a);for(const [k,v] of b){const [i,j]=coords(k);put(z,i,j,s*v)}return z};
 const mul=(a,b)=>{const z=new Map();for(const [k,v] of a){const [i,l]=coords(k);for(const [h,w] of b){const [m,j]=coords(h);if(l===m)put(z,i,j,v*w)}}return z};
 const scale=(a,s)=>plus(new Map(),a,s);
 const norm=a=>[...a].reduce((z,[k,v])=>z+W(...coords(k))*abs(v),0n);
 const comm=a=>{const z=new Map();for(const [k,v] of a){const [i,j]=coords(k);put(z,i+1,j,v);put(z,i,j-1,-v)}return z};
 const eq=(a,b)=>plus(a,b,-1n).size===0;
 const flux=a=>{const z=new Map();for(const [k,v] of a){const [i,j]=coords(k),d=i-j;z.set(d,(z.get(d)||0n)+v)}return [...z.values()].every(v=>v===0n)};
 const inv=a=>{if(!flux(a))throw Error("nonzero flux");const z=new Map();const groups=new Map();for(const [k,v] of a){const [i,j]=coords(k),d=i-j;if(!groups.has(d))groups.set(d,[]);groups.get(d).push([j,v])}for(const [d,es] of groups){let lo=Math.min(...es.map(x=>x[0])),hi=Math.max(...es.map(x=>x[0]));for(let j=lo;j<=hi;j++){const g=es.reduce((s,[l,v])=>s+(l>=j?v:0n),0n);put(z,j+d-1,j,g)}}return z};
 let seed=123456789;const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 const rand=(count,rad)=>{const a=new Map();for(let k=0;k<count;k++)put(a,rng(2*rad+1)-rad,rng(2*rad+1)-rad,BigInt(rng(11)-5));return a};
 const assert=x=>{if(!x)throw Error("assertion failed")};let count={inverse:0,inverse_norm:0,product_norm:0,negative_flux:0,recurrence:0,weighted_radius:0};
 for(let k=0;k<600;k++){const a=rand(2+k%9,1+k%10),b=rand(3+k%7,1+k%8),c=comm(a),j=inv(c);assert(eq(j,a)&&eq(comm(j),c));count.inverse++;assert(norm(j)<=4n*norm(c));count.inverse_norm++;assert(norm(mul(a,b))<=norm(a)*norm(b));count.product_norm++;const bad=plus(c,new Map([[key(5+k%3,4),1n]]));let rejected=false;try{inv(bad)}catch(e){rejected=true}assert(rejected);count.negative_flux++}
 for(let k=0;k<120;k++){
  let N=2+k%4,t=BigInt(1+k%3),A=[new Map()],B=[new Map()],J=[new Map()];
  for(let m=1;m<=N;m++){A.push(rand(3,2));J.push(rand(3,2));let rhs=plus(comm(J[m]),A[m]);for(let i=1;i<m;i++){rhs=plus(rhs,mul(J[m-i],B[i]),-1n);rhs=plus(rhs,mul(A[i],J[m-i]))}if(m>1)rhs=plus(rhs,J[m-1],-2n*t*BigInt(m-1));B.push(rhs)}
  const Q=[new Map()];for(let m=1;m<=N;m++){let c=plus(B[m],A[m],-1n);for(let i=1;i<m;i++){c=plus(c,mul(Q[m-i],B[i]));c=plus(c,mul(A[i],Q[m-i]),-1n)}if(m>1)c=plus(c,Q[m-1],2n*t*BigInt(m-1));Q.push(inv(c));assert(eq(Q[m],J[m]));count.recurrence++}
 }
 // Exact rational scalar majorant: r=1/(32M), R=1, M>=1.
 for(let M=1n;M<=300n;M++){let den=32n*M;assert(den>=16n&&den>=2n&&16n*M<=den-1n); // M/(den-1)<=1/16
  // 4(s+r)<=1/2 with s<=M/(den-1), r=1/den
  assert(8n*(M*den+den-1n)<=(den-1n)*den);count.weighted_radius++}
 return count;
};
console.log(JSON.stringify(runChecks(),null,2));
