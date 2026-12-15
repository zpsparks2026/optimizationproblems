function checker(){
const P=1009, mod=x=>((x%P)+P)%P, zero=()=>[0,0,0,0], I=[1,0,0,1], add=(a,b)=>a.map((x,i)=>mod(x+b[i])), neg=a=>a.map(x=>mod(-x)), sub=(a,b)=>add(a,neg(b)), sc=(a,s)=>a.map(x=>mod(x*s)), mul=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])], eq=(a,b)=>a.every((x,i)=>x===b[i]);
const inv=x=>{let y=1;for(let k=0;k<P-2;k++)y=mod(y*x);return y};
let seed=113;const rand=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%P}, mat=()=>[rand(),rand(),rand(),rand()];
const counts={cases:0,zeroLeading:0,singularLeading:0,recurrence:0,lastRow:0,leftHankel:0,commutator:0,fullResidual:0,highDegree:0,wrongOrderRejected:0,wrongRightRejected:0,wrongDerivativeRejected:0};
const check=(a,b,k)=>{if(!eq(a,b))throw Error(k+" "+JSON.stringify([a,b]));counts[k]+=4;};
for(let n=4;n<=12;n++)for(let c=0;c<30;c++){
 const F=[I,...Array.from({length:n},mat)]; if(c%3===0){F[n]=zero();counts.zeroLeading++;counts.singularLeading++;}else if(c%3===1){F[n]=[1,2,2,4];counts.singularLeading++;}
 const H=[zero(),zero(),...Array.from({length:2*n+2},mat)], getH=r=>H[r]||zero(), getF=r=>F[r]||zero();
 const sum=(xs)=>xs.reduce(add,zero()), range=(a,b)=>Array.from({length:Math.max(0,b-a+1)},(_,i)=>i+a);
 const T=d=>sum(range(0,n).map(p=>mul(F[p],getH(d+p))));
 const N=range(1,n).map(i=>range(1,n).map(j=>sub(i>=j?T(i-j):zero(),sum(range(n-i+1,n).map(p=>mul(F[p],getH(i-j+p)))))));
 const f=range(1,n).map(i=>neg(F[n+1-i]));
 const Y=range(1,n).map(i=>range(1,n).map(j=>j===n?f[i-1]:i===j+1?I:zero()));
 const mm=(A,B)=>range(0,n-1).map(i=>range(0,n-1).map(j=>sum(range(0,n-1).map(k=>mul(A[i][k],B[k][j])))));
 const comm=(A,B)=>{let a=mm(A,B),b=mm(B,A);return a.map((row,i)=>row.map((v,j)=>sub(v,b[i][j])))};
 const C=[zero(),...range(1,n-1).map(l=>neg(sum(range(l+2,n).map(p=>mul(F[p],H[p-l])))))];
 const B=[zero(),...range(1,n-1).map(l=>neg(sum(range(l+2,n).map(p=>mul(H[p-l],F[p])))))];
 const wrong=[zero(),...range(1,n-1).map(l=>neg(sum(range(l+2,n).map(p=>mul(F[p],H[p-l])))))];
 const polyMul=(a,b)=>range(0,a.length+b.length-2).map(k=>sum(range(0,k).filter(i=>a[i]&&b[k-i]).map(i=>mul(a[i],b[k-i]))));
 const g=(a,i)=>a[i]||zero();
 const FB=polyMul(F,B),CF=polyMul(C,F),FW=polyMul(F,wrong);
 const R=comm(N,Y);let rejectOrder=false,rejectRight=false;
 for(let i=1;i<=n;i++){
  check(N[n-1][i-1],H[n-i],"lastRow");check(N[i-1][n-1],C[n-i],"leftHankel");
  for(let j=1;j<n;j++)check(R[i-1][j-1],zero(),"recurrence");
  check(R[i-1][n-1],sub(g(FB,n-i+1),g(CF,n-i+1)),"commutator");
  rejectRight ||= !eq(R[i-1][n-1],sub(g(FW,n-i+1),g(CF,n-i+1)));
  const wrongN=neg(sum(range(n-i+2,n).map(p=>mul(H[p-(n-i)],F[p])))); if(i<n)rejectOrder ||= !eq(N[i-1][n-1],wrongN);
 }
 if(rejectOrder)counts.wrongOrderRejected++;if(rejectRight)counts.wrongRightRejected++;
 const A0=mat(),A1=mat(),q=7,qi=inv(q),ni=inv(n), W1=add(A1,sc(sub(mul(A0,F[1]),mul(F[1],A0)),q));
 const U=range(1,n).map(i=>range(1,n).map(j=>j===i+1?sc(I,i):zero()));
 const D=range(1,n).map(i=>range(1,n).map(j=>sum([sc(U[i-1][j-1],qi),sc(mul(Y[i-1][j-1],A0),n*q),i===j?sc(A1,n):zero(),sc(N[i-1][j-1],n)])));
 const full=comm(D,Y.map(row=>row.map(v=>sc(v,q))));
 const Pp=[A0,sc(A1,qi),...range(1,n-1).map(l=>sc(C[l],qi))], Wp=[A0,sc(W1,qi),...range(1,n-1).map(l=>sc(B[l],qi))]; Pp[2]=add(Pp[2],sc(I,qi*qi));
 const pf=polyMul(Pp,F),fw=polyMul(F,Wp);
 const E=range(0,2*n).map(k=>sub(sub(g(pf,k),g(fw,k)),k>=3?sc(getF(k-2),(k-2)*ni*qi*qi):zero()));
 let rejectDer=false;
 for(let i=1;i<=n;i++){
  for(let j=1;j<n;j++)check(sub(full[i-1][j-1],i===j?I:zero()),zero(),"fullResidual");
  const actual=sub(full[i-1][n-1],i===n?I:zero());
  check(actual,sc(g(E,n-i+2),-n*q*q),"fullResidual");
  rejectDer ||= !eq(actual,sc(sub(g(pf,n-i+2),g(fw,n-i+2)),-n*q*q));
 }
 for(let k of [...range(0,1),...range(n+2,2*n)])check(E[k],zero(),"highDegree");
 if(rejectDer)counts.wrongDerivativeRejected++;counts.cases++;
}
if(counts.wrongOrderRejected!==counts.cases||counts.wrongRightRejected!==counts.cases||counts.wrongDerivativeRejected!==counts.cases)throw Error("negative controls");
return counts;
}
console.log(JSON.stringify(checker(),null,2));
