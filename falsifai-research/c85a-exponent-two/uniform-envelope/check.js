"use strict";
function check(){
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a||1n};
 const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return[a/g,b/g]};
 const add=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>f(x[0]*y[0],x[1]*y[1]),div=(x,y)=>f(x[0]*y[1],x[1]*y[0]),sub=(x,y)=>add(x,f(-y[0],y[1])),pow=(x,k)=>f(x[0]**BigInt(k),x[1]**BigInt(k)),le=(x,y)=>x[0]*y[1]<=y[0]*x[1];
 const one=f(1),assert=(b,msg)=>{if(!b)throw Error(msg)};
 const prof=(n,i)=>f(25*n+16*i,50*n);
 function d2(n){let v=one;for(let i=2;i<n;i++)v=mul(v,div(prof(n,i),sub(one,prof(n,i+1))));return v}
 const ln2=f(693,1000); const series=(t,J)=>{let z=f(0);for(let i=0;i<J;i++)z=add(z,div(pow(t,2*i+1),f(2*i+1)));return mul(f(2),z)};
 assert(le(ln2,series(f(1,3),3)),"ln2 lower");
 function minq(accept){let lo=64,hi=67108864;assert(accept(f(hi,64)),"search upper");assert(!accept(f(lo,64)),"search lower");while(hi-lo>1){let m=Math.floor((lo+hi)/2);if(accept(f(m,64)))hi=m;else lo=m}return hi}
 function residual(n,q,hi,D2){return n===2?le(mul(f(8),pow(hi,2)),pow(q,2)):le(mul(f(144*n*n),pow(hi,2)),mul(D2,pow(q,2*(n-1))))}
 function prod2(n,q){let q2=pow(q,2);if(n===2){let D=add(q2,f(3,2));return mul(pow(D,2),add(one,div(f(4),q2)))}
 let X=add(one,div(f(11),mul(f(35*n),sub(q,one))));let D=add(mul(f(35*n*n),add(q2,f(1,2))),mul(f(n),add(one,div(mul(f(11),q2),sub(q,one)))));return pow(mul(D,X),2)}
 let bins=[],max=f(0),negative=0,checks=0;
 for(let k=1;k<16;k++)for(let j=0;j<16;j++){
 let lo=f(2**k*(16+j),16),hi=f(2**k*(17+j),16),L=add(mul(f(k),ln2),series(f(j,32+j),3)),best=null;
 for(let n=2;n<=k+12;n++){
 let D2=n===2?one:d2(n),t=minq(q=>residual(n,q,hi,D2)),q=f(t,64);
 assert(residual(n,q,hi,D2),"residual");checks++;
 assert(!residual(n,f(t-1,64),hi,D2),"q one-step negative");negative++;
 let v=div(prod2(n,q),pow(L,4));if(best===null||le(v,best.v))best={n,t,v};
 }
 assert(le(best.v,f(1000000)),"uniform 1000 fails");checks++;if(!le(best.v,max))max=best.v;
 bins.push([k,j,best.n,best.t]);
 }
 const tail=mul(f(172),pow(add(div(one,f(69,100)),div(f(7),mul(f(16),f(69,100)))),2));
 assert(le(tail,f(750)),"tail");checks++;
 assert(!le(max,f(900*900)),"900 envelope control");negative++;
 assert(!residual(2,f(4),f(2),one),"n=2 undersized q");negative++;
 let ceiling=0;while(!le(max,f(ceiling*ceiling)))ceiling++;
 return {schema:"85a-uniform-envelope-v1",bins,checks,negative_controls_rejected:negative,max_bin_coefficient_upper_integer:ceiling,tail_coefficient_upper:"<750",tail_fraction:tail.map(String).join("/"),scope:"exact rational scalar transfer; no native execution; prior operator proofs required"}
}
console.log(JSON.stringify(check(),null,2));
