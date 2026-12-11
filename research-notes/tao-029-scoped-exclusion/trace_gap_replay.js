"use strict";
function negativeReplay(){
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
 const q=(a,b=0n,d=1n)=>{a=BigInt(a);b=BigInt(b);d=BigInt(d);if(d<=0n)throw Error("den");let g=gcd(gcd(a,b),d);return[a/g,b/g,d/g]},f=(a,d=1)=>q(a,0,d),add=(x,y)=>q(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]),neg=x=>q(-x[0],-x[1],x[2]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>q(x[0]*y[0]+5n*x[1]*y[1],x[0]*y[1]+x[1]*y[0],x[2]*y[2]),sc=(x,n,d=1)=>mul(x,f(n,d)),sq=x=>mul(x,x);
 const sign=x=>{const[a,b]=x;if(!a)return b>0n?1:b<0n?-1:0;if(!b||(a>0n)===(b>0n))return a>0n?1:-1;let c=a*a-5n*b*b;return !c?0:(a>0n?1:-1)*(c>0n?1:-1)};
 const gt=(x,y)=>sign(sub(x,y))>0,ge=(x,y)=>sign(sub(x,y))>=0,eq=(x,y)=>sign(sub(x,y))===0,ok=(x,l)=>{if(!x)throw Error(l)},fmt=x=>({a:String(x[0]),b:String(x[1]),den:String(x[2]),approx:(Number(x[0])+Math.sqrt(5)*Number(x[1]))/Number(x[2])});
 const mat=fn=>Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>fn(i,j))),sum=xs=>xs.reduce(add,f(0)),mm=(A,B)=>mat((i,j)=>sum(Array.from({length:5},(_,k)=>mul(A[i][k],B[k][j])))),tr=A=>sum(A.map((r,i)=>r[i]));
 const P=mat((i,j)=>i===j?f(3,5):q(1,(Math.abs(i-j)===1||Math.abs(i-j)===4)?-1:1,10));
 const ks=[71,806,2797,-4270,-830].map(BigInt),coords=ks.map(k=>[q(1000000n-k*k,0,1000000n+k*k),q(2000n*k,0,1000000n+k*k)]);
 for(const c of coords)ok(eq(add(sq(c[0]),sq(c[1])),f(1)),"unit");
 const G=mat((i,j)=>add(sc(add(mul(coords[i][0],coords[j][0]),mul(coords[i][1],coords[j][1])),985,1000),i===j?f(15,1000):f(0)));
 let E=f(-5,2),caps=0;for(let i=0;i<5;i++){ok(eq(G[i][i],f(1)),"diagonal");for(let j=i+1;j<5;j++){const t=G[i][j];ok(ge(f(1,2),t),"cap");E=add(E,sc(sub(sq(sq(t)),sc(sq(t),1,4)),2));caps++}}
 const G2=mm(G,G),U=tr(G2),Lmat=mat((i,j)=>sub(sc(G[i][j],7),G2[i][j]));
 const L=tr(mm(P,Lmat));ok(gt(E,f(0))&&gt(L,f(0)),"positive E,L");
 const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y]));
 let count=0,ties=0;
 const diag=sc(tr(Lmat),3,5);
 for(const p of perms([0,1,2,3,4]))for(let mask=0;mask<32;mask++){
 let l=diag;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let s=((mask>>i&1)===(mask>>j&1))?1:-1;l=add(l,sc(mul(P[i][j],Lmat[p[i]][p[j]]),2*s))}
 ok(ge(l,L),"L_min");if(eq(l,L))ties++;count++;}
 const b0=sub(sc(sub(sub(f(35),U),sc(L,20)),3,5),sc(E,32)),b1=sc(L,57,5),bm=sc(E,32);
 const margin=sub(sc(mul(b1,bm),4),sq(add(b0,f(3))));ok(gt(add(b0,f(3)),f(0))&&gt(margin,f(0)),"all-s new B<-3");
 ok(!gt(sub(sc(mul(b1,bm),4),sq(add(b0,f(4)))),f(0)),"negative control rejects -4");
 return {scope:"realizable rank-five residual Gram not excluded by the trace-coupled predicate in any signed ordering or parameter; NOT a kissing counterexample",parameters:{k:ks.map(String),ridge:"15/1000"},counts:{unit:5,caps,signed_permutations:count,minimizers:ties,negative_controls:1},E:fmt(E),U:fmt(U),Lmin:fmt(L),b0:fmt(b0),b1:fmt(b1),bm:fmt(bm),squared_margin:fmt(margin),new_all_s_gap_upper:"strictly below -3"};
}
console.log(JSON.stringify(negativeReplay(),null,2));
