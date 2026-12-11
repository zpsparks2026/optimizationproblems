"use strict";
// All assertions exact in Q(sqrt(5)); floating values display only.
function replay(){
 const abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 function q(a,b=0n,d=1n){a=BigInt(a);b=BigInt(b);d=BigInt(d);if(d<=0n)throw Error("denominator");const g=gcd(gcd(a,b),d);return[a/g,b/g,d/g]}
 const f=(n,d=1)=>q(n,0,d), add=(x,y)=>q(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]),neg=x=>q(-x[0],-x[1],x[2]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>q(x[0]*y[0]+5n*x[1]*y[1],x[0]*y[1]+x[1]*y[0],x[2]*y[2]),scale=(x,n,d=1)=>mul(x,f(n,d)),sq=x=>mul(x,x);
 const sign=x=>{const[a,b]=x;if(a===0n)return b>0n?1:b<0n?-1:0;if(b===0n)return a>0n?1:-1;if((a>0n)===(b>0n))return a>0n?1:-1;let c=a*a-5n*b*b;return !c?0:(a>0n?1:-1)*(c>0n?1:-1)};
 const gt=(a,b)=>sign(sub(a,b))>0,ge=(a,b)=>sign(sub(a,b))>=0,eq=(a,b)=>sign(sub(a,b))===0;
 const fmt=x=>({a:String(x[0]),b:String(x[1]),den:String(x[2]),approx:(Number(x[0])+Math.sqrt(5)*Number(x[1]))/Number(x[2])});
 const ok=(x,l)=>{if(!x)throw Error(l)},n=5,sum=xs=>xs.reduce(add,f(0)),mat=fn=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>fn(i,j))),mm=(A,B)=>mat((i,j)=>sum(Array.from({length:n},(_,k)=>mul(A[i][k],B[k][j])))),tr=A=>sum(A.map((r,i)=>r[i]));
 const I=mat((i,j)=>f(i===j?1:0)),P=mat((i,j)=>i===j?f(3,5):q(1,(Math.abs(i-j)===1||Math.abs(i-j)===4)?-1:1,10));
 let P2=mm(P,P);for(let i=0;i<n;i++)for(let j=0;j<n;j++)ok(eq(P2[i][j],P[i][j]),"projector");ok(eq(tr(P),f(3)),"rank");
 const ks=[85,768,2525,-2685,-819].map(BigInt),coords=ks.map(k=>[q(1000000n-k*k,0n,1000000n+k*k),q(2000n*k,0n,1000000n+k*k)]);
 for(const c of coords)ok(eq(add(sq(c[0]),sq(c[1])),f(1)),"unit");
 const ridge=f(16,1000),G=mat((i,j)=>add(scale(add(mul(coords[i][0],coords[j][0]),mul(coords[i][1],coords[j][1])),984,1000),i===j?ridge:f(0)));
 ok(gt(ridge,f(0)),"ridge");let caps=0,E=f(-5,2);
 for(let i=0;i<n;i++){ok(eq(G[i][i],f(1)),"diagonal");for(let j=i+1;j<n;j++){ok(eq(G[i][j],G[j][i]),"symmetry");ok(ge(f(1,2),G[i][j]),"cap");caps++;let t=G[i][j];E=add(E,scale(sub(sq(sq(t)),scale(sq(t),1,4)),2));}}
 const G2=mm(G,G),T=tr(mm(P,G)),U=tr(G2),H=tr(mm(P,G2)),J=tr(mm(mm(P,G),mm(P,G)));
 for(const [v,k] of [[E,"E"],[T,"T"],[H,"H"],[J,"J"]])ok(ge(v,f(0)),k);
 const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y]));
 let count=0,ties=0,minT=null;
 for(const p of perms([0,1,2,3,4]))for(let mask=0;mask<32;mask++){let t=f(3);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let s=((mask>>i&1)===(mask>>j&1))?1:-1;t=add(t,scale(mul(P[i][j],G[p[i]][p[j]]),2*s));}ok(ge(t,T),"minimum");if(eq(t,T))ties++;if(minT===null||gt(minT,t))minT=t;count++;}
 ok(count===3840&&eq(minT,T),"all signed permutations");
 const oldA=scale(T,399,5),oldD=scale(E,32),oldK=sub(sub(scale(sub(f(35),U),3,5),scale(T,84)),scale(E,32)),k1=add(oldK,f(1)),amgm=sub(scale(mul(oldA,oldD),4),sq(k1));
 ok(gt(oldA,f(0))&&gt(oldD,f(0))&&gt(k1,f(0))&&gt(amgm,f(0)),"old all s");
 const A=f(59,2),D=f(60),B=sub(scale(sub(sub(f(35),U),mul(A,sub(scale(T,7),H))),3,5),scale(mul(D,E),8,5));
 const center=scale(sq(sub(f(5),mul(A,T))),1,5);
 const C2=scale(sub(add(sub(U,scale(mul(A,H),2)),mul(sq(A),J)),center),9,25);
 const gap=sub(B,scale(C2,1,160));ok(ge(C2,f(0))&&gt(gap,f(3,5)),"new gap");
 const M=mat((i,j)=>sub(I[i][j],mul(A,P[i][j]))),GM=mm(G,M),direct=sub(tr(mm(GM,GM)),scale(sq(tr(GM)),1,5));ok(eq(scale(direct,9,25),C2),"direct trace");
 let controls=0;ok(!ge(T,add(T,f(1,1000000))),"bad min");controls++;ok(!gt(gap,f(1)),"bad gap");controls++;ok(!gt(sub(scale(mul(oldA,oldD),4),sq(add(oldK,f(2)))),f(0)),"bad old margin");controls++;
 const corrupt=scale(sub(add(add(U,scale(mul(A,H),2)),mul(sq(A),J)),center),9,25);ok(!eq(corrupt,C2),"wrong mixed term");controls++;
 return {scope:"exact Q(sqrt(5)) replay; no native execution",parameters:{k:ks.map(String),ridge:"16/1000",s:"1/2"},counts:{projector:25,unit_circle:5,caps,signed_permutations:count,minimizers:ties,trace_identity:1,negative_controls:controls},T:fmt(T),E:fmt(E),U:fmt(U),H:fmt(H),J:fmt(J),old_K:fmt(oldK),old_amgm_margin:fmt(amgm),new_B:fmt(B),new_C2:fmt(C2),new_gap:fmt(gap),old_all_s_upper:"strictly below -1",new_gap_lower:"strictly above 3/5"};
}
console.log(JSON.stringify(replay(),null,2));
