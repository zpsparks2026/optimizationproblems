"use strict";
function run(){
 let out={gram_and_flux_checks:0,maximal_group_checks:0,wrong_alpha_controls:0,wrong_cross_term_controls:0,scalar_threshold_checks:0};
 const I=[1n,0n,0n,1n],Z=[0n,0n,0n,0n],add=(A,B)=>A.map((x,i)=>x+B[i]),scale=(A,s)=>A.map(x=>s*x),sub=(A,B)=>add(A,scale(B,-1n)),tr=A=>[A[0],A[2],A[1],A[3]],mul=(A,B)=>[A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]],eq=(A,B)=>A.every((x,i)=>x===B[i]),sum=As=>As.reduce(add,Z),assert=b=>{if(!b)throw Error("identity failed")};
 const perms=[I,[0n,1n,1n,0n],[1n,0n,0n,-1n],[0n,-1n,1n,0n]];
 for(let seed=1;seed<=160;seed++){
  let m=2+seed%5,rs=Array.from({length:m},(_,i)=>1+(i*3+seed)%4),alpha=BigInt(1+seed%7);
  let V=rs.map((_,i)=>Array.from({length:4},(_,k)=>BigInt((seed*17+i*13+k*11+i*k*7)%13-6)));
  let W=V.map((v,i)=>mul(v,perms[(rs[i]+seed)%4]));
  let C=X=>X.map(x=>X.map(y=>mul(x,tr(y)))),cv=C(V),cw=C(W);
  let mv=sum(V.map(v=>mul(tr(v),v))),mw=sum(W.map(w=>mul(tr(w),w)));
  for(let i=0;i<m;i++){
   let d=cv[i][i];assert(eq(d,cw[i][i]));
   assert(eq(mul(mul(V[i],mv),tr(V[i])),sum(cv[i].map((x,j)=>mul(x,cv[j][i])))));
   assert(eq(mul(mul(W[i],mw),tr(W[i])),sum(cw[i].map((x,j)=>mul(x,cw[j][i])))));
   let same=rs.map((r,j)=>r===rs[i]?j:-1).filter(j=>j>=0);for(let j of same)assert(eq(cv[i][j],cw[i][j]));
   let delta=j=>sub(mul(cw[i][j],cw[j][i]),mul(cv[i][j],cv[j][i]));
   let lower=rs.map((r,j)=>r<rs[i]?j:-1).filter(j=>j>=0),higher=rs.map((r,j)=>r>rs[i]?j:-1).filter(j=>j>=0);
   let t4=sub(mul(mul(V[i],add(mv,scale(I,alpha))),tr(V[i])),mul(mul(W[i],mw),tr(W[i])));
   let p=sum(lower.map(j=>mul(sub(cw[i][j],cv[i][j]),cw[j][i]))),q=sum(lower.map(j=>mul(cv[i][j],sub(cw[j][i],cv[j][i]))));
   let flux=add(add(t4,p),q),target=sub(scale(d,alpha),sum(higher.map(delta)));
   assert(eq(flux,target));out.gram_and_flux_checks++;
   if(rs[i]===Math.max(...rs)){assert(eq(flux,scale(d,alpha)));out.maximal_group_checks++}
   if(!eq(d,Z)){assert(!eq(flux,sub(target,scale(d,alpha))));out.wrong_alpha_controls++}
   if(!eq(q,Z)){assert(!eq(add(t4,p),target));out.wrong_cross_term_controls++}
  }
 }
 // Exact finite scalar check of the threshold argument:
 // sum d_i>=alpha/2 implies max_i max(0,(alpha-2 prefix)d_i)>=alpha²/(8m).
 for(let m=1;m<=5;m++)for(let alpha=1;alpha<=12;alpha++){
  let count=5**m;
  for(let mask=0;mask<count;mask++){
   let q=mask,S=0n,F=0n,A=BigInt(alpha);
   for(let i=0;i<m;i++){let d=BigInt(q%5);q=Math.floor(q/5);let f=(A-2n*S)*d;if(f>F)F=f;S+=d}
   if(2n*S>=A){assert(8n*BigInt(m)*F>=A*A);out.scalar_threshold_checks++}
  }
 }
 return out;
}
console.log(JSON.stringify(run(),null,2));
