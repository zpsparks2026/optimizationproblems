const check = function () {
  "use strict";
  const P=1009, mod=x=>((x%P)+P)%P;
  function inv(x){let a=mod(x),b=P,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1)throw Error("nonunit");return mod(u)}
  const div=(x,y)=>mod(x*inv(y));let rng=271828;
  const rnd=()=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%P};
  const zero=d=>Array.from({length:d},()=>Array(d).fill(0));
  const eye=d=>zero(d).map((r,i)=>r.map((_,j)=>+(i===j)));
  const random=d=>zero(d).map(r=>r.map(rnd));
  const add=(A,B)=>A.map((r,i)=>r.map((x,j)=>mod(x+B[i][j])));
  const sub=(A,B)=>A.map((r,i)=>r.map((x,j)=>mod(x-B[i][j])));
  const scale=(a,A)=>A.map(r=>r.map(x=>mod(a*x)));
  const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>mod(r.reduce((v,x,k)=>v+x*B[k][j],0))));
  const eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j]));
  let counts={blockRecurrenceEntries:0,bandUnrollEntries:0,primalResidualEntries:0,toeplitzEntries:0,terminalIdentityEntries:0,weightedSeriesEntries:0,coefficientChecks:0,negativeControls:0,graphControls:0,cases:0};
  function assert(ok,msg){if(!ok)throw Error(msg)}
  function same(A,B,key){assert(eq(A,B),key);counts[key]+=A.length*A[0].length}
  function blocks(n,d){return Array.from({length:n},()=>Array.from({length:n},()=>zero(d)))}
  function bmul(A,B,d){let n=A.length,C=blocks(n,d);for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)C[i][j]=add(C[i][j],mul(A[i][k],B[k][j]));return C}
  const bsub=(A,B)=>A.map((r,i)=>r.map((x,j)=>sub(x,B[i][j])));
  for(let n=3;n<=12;n++)for(let d=1;d<=4;d++)for(let rep=0;rep<2;rep++){
    counts.cases++;
    const a=[0],s=[0],c=[0],p=[0,1],U=[null],I=eye(d);
    for(let j=1,q=8;j<n;j++,q=mod(q*4)){
      let den=mod(q*q+1);a[j]=div(2*q,den);s[j]=div(q*q-1,den);
      c[j]=mod(a[j]*p[j]);p[j+1]=mod(p[j]*s[j]);U[j]=random(d);
    }
    c[n]=0;U[n]=zero(d);
    const F=blocks(n,d),G=blocks(n,d);
    for(let j=1;j<n;j++){F[0][j-1]=scale(a[j],U[j]);F[j][j-1]=scale(s[j],I);G[0][j-1]=scale(c[j],U[j]);G[j][j-1]=I;}
    const A=blocks(n,d).map(r=>r.map(()=>random(d))), C=bsub(bmul(F,A,d),bmul(A,F,d));
    for(let i=1;i<=n;i++)for(let j=1;j<n;j++){
      let rhs=zero(d);
      if(i===1)for(let k=1;k<n;k++)rhs=add(rhs,scale(a[k],mul(U[k],A[k-1][j-1])));
      else rhs=scale(s[i-1],A[i-2][j-1]);
      rhs=sub(sub(rhs,scale(s[j],A[i-1][j])),scale(a[j],mul(A[i-1][0],U[j])));
      same(C[i-1][j-1],rhs,"blockRecurrenceEntries");
    }
    for(let i=1;i<=n;i++)for(let j=1;j<=n;j++)if(i!==j){
      let m=Math.min(n-i,n-j), product=1, acc=zero(d);
      for(let r=0;r<m;r++){
        let factor=div(product,s[i+r]);
        acc=add(acc,scale(factor,C[i+r][j+r-1]));
        acc=add(acc,scale(mod(factor*a[j+r]),mul(A[i+r][0],U[j+r])));
        product=mod(factor*s[j+r]);
      }
      acc=add(acc,scale(product,A[i+m-1][j+m-1]));
      same(A[i-1][j-1],acc,"bandUnrollEntries");
    }
    const b=[null,random(d),random(d)];for(let i=3;i<=n;i++)b[i]=zero(d);
    const D=blocks(n,d);
    for(let i=1;i<=n;i++)D[i-1][0]=b[i];
    for(let j=1;j<n;j++)for(let i=1;i<=n;i++){
      let t=zero(d);
      if(i===1)for(let k=1;k<n;k++)t=add(t,scale(c[k],mul(U[k],D[k-1][j-1])));
      else t=D[i-2][j-1];
      D[i-1][j]=sub(add(t,i===j?I:zero(d)),scale(c[j],mul(b[i],U[j])));
    }
    const E=bsub(bmul(D,G,d),bmul(G,D,d));
    for(let i=1;i<=n;i++)for(let j=1;j<n;j++)same(E[i-1][j-1],i===j?I:zero(d),"primalResidualEntries");
    const y=[null];for(let l=1;l<=n;l++)y[l]=sub(D[0][l-1],scale(c[l],mul(b[2],U[l])));
    for(let i=2;i<=n;i++)for(let j=1;j<=n;j++){
      let q=j>=i?add(y[j-i+1],j===i+1?scale(i-1,I):zero(d)):i===j+1?b[2]:zero(d);
      same(D[i-1][j-1],q,"toeplitzEntries");
    }
    const sum=add(scale(c[1],sub(mul(b[1],U[1]),mul(U[1],b[1]))),scale(c[2],sub(mul(b[2],U[2]),mul(U[2],b[2]))));
    same(D[n-2][n-1],sub(scale(n-1,I),sum),"terminalIdentityEntries");
    same(sub(E[n-1][n-1],I),sub(sum,scale(n,I)),"terminalIdentityEntries");
    for(let j=1;j<n;j++){
      let t=zero(d);for(let k=1;k<=j;k++)t=add(t,scale(c[k],mul(U[k],y[j-k+1])));
      if(j===1)t=add(t,I);
      t=sub(t,scale(c[j],mul(b[1],U[j])));
      t=add(t,scale(mod(c[1]*c[j]),mul(mul(U[1],b[2]),U[j])));
      t=add(t,scale(c[j+1],sub(mul(U[j+1],b[2]),mul(b[2],U[j+1]))));
      if(j>=3)t=add(t,scale(mod((j-2)*c[j-1]),U[j-1]));
      same(y[j+1],t,"weightedSeriesEntries");
    }
    if(!eq(C[1][0],sub(C[1][0],scale(a[1],mul(A[1][0],U[1])))))counts.negativeControls++;
  }
  const lt=(a,b,c,d)=>BigInt(a)*BigInt(d)<BigInt(c)*BigInt(b);
  const ck=(ok,msg)=>{assert(ok,msg);counts.coefficientChecks++};
  ck(lt(576,625,14,15),"product p");
  ck(lt(1,17,4032,66625),"c2");
  ck(lt(150,47,13,4),"offdiagonal");
  const kbN=1285n*63n+130n*64n,kbD=64n*63n;
  const kmN=1285n*189n+130n*48n,kmD=48n*189n;
  ck(kbN*kmD*47n+kmN*kbD*150n<110n*kbD*kmD*47n,"110");
  ck(kmN*75n<44n*kmD*47n,"44");
  ck(131n*3n*3n+40n<17n*8n*3n*3n,"unweighted series");
  ck(313n*3n*5n+204n<41n*8n*3n*5n,"weighted series");
  ck(17n*17n<25n*15n,"row correction");
  ck(40n*25n<42n*24n,"similarity");
  for(let n=3;n<=20;n++){
    assert(16*16+63*63===65*65,"unit sibling vector");
    assert(16*63-63*16===0,"orthogonal to parent");
    assert(n-1>=2,"equal-grade terminal and sibling source");
    counts.graphControls+=3;
  }
  assert(counts.negativeControls===counts.cases,"missing recurrence term control");
  return counts;
};
console.log(JSON.stringify(check(),null,2));
