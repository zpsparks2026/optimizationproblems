const result = (function replay(){
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
 const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>q(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>q(x[0]*y[0],x[1]*y[1]),sq=x=>mul(x,x),lt=(x,y)=>x[0]*y[1]<y[0]*x[1],le=(x,y)=>!lt(y,x),str=x=>x.join("/");
 const check=(b,m)=>{if(!b)throw Error(m)};
 let low=q(2236,1000),hi=q(2237,1000);check(lt(sq(low),q(5))&&lt(q(5),sq(hi)),"root5");check(lt(q(2),sq(q(1415,1000))),"root2");
 let mn=q(1),count=0,bad=0;
 for(let code=0;code<243;code++){let z=code,k=[];for(let j=0;j<5;j++){k.push(z%3-1);z=Math.floor(z/3)}let N=0,A=0,B=0;for(let j=0;j<5;j++){N+=k[j]**2;A+=k[j]*k[(j+1)%5];B+=k[j]*k[(j+2)%5]}if(!N)continue;let l=mul(q(1,5*N),add(q(3*N+A+B),mul(q(B-A),B>=A?low:hi)));let h=mul(q(1,5*N),add(q(3*N+A+B),mul(q(B-A),B>=A?hi:low)));check(le(q(1,20),l),"leakage");if(lt(l,mn))mn=l;if(lt(h,q(1,16)))bad++;count++}
 check(bad>0,"negative leakage");
 const rho=q(43,1000),T=mul(q(5),sq(rho)),E=q(1,8),U=q(63,5),W=q(69,25);
 const a=q(31,100),b=q(81,100),da=mul(q(2),rho),db=add(mul(q(59,50),rho),mul(q(2),sq(rho)));
 check(lt(sub(mul(q(6),sq(add(a,da))),q(1,4)),q(7,10)),"Taylor A");check(lt(sub(mul(q(6),sq(add(b,db))),q(1,4)),q(17,4)),"Taylor B");
 const sinA=q(905,1000),sinB=q(346,1000);check(lt(sinB,sq(q(59,100))),"sinB");
 const wa=mul(q(7,10),sinA),wb=mul(q(17,4),sinB);let cuts=0;
 for(let mask=0;mask<32;mask++){let A=0,B=0;for(let j=0;j<5;j++){A+=((mask>>j)&1)^((mask>>((j+1)%5))&1);B+=((mask>>j)&1)^((mask>>((j+2)%5))&1)}check(le(add(mul(q(A),wa),mul(q(B),wb)),q(7149,1000)),"cut");cuts++}
 check(lt(mul(mul(q(4),sq(rho)),q(7149,1000)),sq(q(231,1000))),"tangent");
 check(lt(mul(mul(q(5),add(q(7,10),q(17,4))),sq(mul(q(2),sq(rho)))),sq(q(19,1000))),"remainder");
 check(lt(add(mul(mul(q(5),q(1415,1000)),rho),T),q(315,1000)),"Gram delta");check(lt(sq(q(315,1000)),q(1,10)),"Gram squared");check(lt(sub(U,q(5)),sq(W)),"W");
 const C=add(mul(q(174,5),T),mul(q(3,5),W)),B=sub(sub(sub(q(21),mul(q(3,5),U)),mul(q(1218,5),T)),mul(q(48),E)),gap=sub(B,mul(q(1,80),sq(C)));check(lt(q(5),gap),"gap");
 let vectors=[];for(let i=0;i<5;i++){let a=Array(5).fill(0n);a[i]=1n;vectors.push([a,1n])}for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let a=Array(5).fill(0n);a[i]=3n;a[j]=-4n;vectors.push([a,5n])}
 const ix=(i,j,k,l)=>((i*5+j)*5+k)*5+l;
 function h(p,s,co=7n){let z=[];const D=(i,j)=>i===j?1n:0n;for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let k=0;k<5;k++)for(let l=0;l<5;l++){let sym=D(i,j)*p[k]*p[l]+D(i,k)*p[j]*p[l]+D(i,l)*p[j]*p[k]+D(j,k)*p[i]*p[l]+D(j,l)*p[i]*p[k]+D(k,l)*p[i]*p[j],ds=D(i,j)*D(k,l)+D(i,k)*D(j,l)+D(i,l)*D(j,k);z.push(63n*p[i]*p[j]*p[k]*p[l]-co*s*s*sym+s**4n*ds)}return z}
 let ts=vectors.map(([p,s])=>h(p,s)),traces=0,pairs=0;
 for(let z of ts)for(let k=0;k<5;k++)for(let l=0;l<5;l++){let sum=0n;for(let i=0;i<5;i++)sum+=z[ix(i,i,k,l)];check(sum===0n,"trace");traces++}
 for(let i=0;i<vectors.length;i++)for(let j=0;j<vectors.length;j++){let [p,s]=vectors[i],[v,t]=vectors[j],dot=p.reduce((a,x,k)=>a+x*v[k],0n),st=s*t;let lhs=ts[i].reduce((a,x,k)=>a+x*ts[j][k],0n),rhs=3969n*dot**4n-2646n*dot**2n*st**2n+189n*st**4n;check(lhs===rhs,"tensor identity");pairs++}
 let wrong=h(vectors[0][0],1n,6n),negTrace=0n;for(let i=0;i<5;i++)negTrace+=wrong[ix(i,i,0,0)];check(negTrace!==0n,"negative tensor control");
 return {ternary_columns:count,minimum_lower_ratio:str(mn),ratio_1_over_16_rejected_by:bad,weighted_cut_vertices:cuts,harmonic_tensor_traces:traces,harmonic_tensor_pair_identities:pairs,wrong_trace_coefficient_rejected:true,exact_T:str(T),exact_B:str(B),exact_C:str(C),exact_gap:str(gap),local_only:true};
})();
console.log(JSON.stringify(result,null,2));
