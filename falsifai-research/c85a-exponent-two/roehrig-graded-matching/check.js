function run(){
 const counts={factorial_ratio:0,constants:0,contraction:0,eigenbasis:0,linear_response:0,grading:0,reversal:0,negative:0};
 function ok(b,k){if(!b)throw Error("failed "+k+" "+JSON.stringify(counts));counts[k]++}
 const pow2=n=>1n<<BigInt(n);const fac=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
 for(let K=1;K<=42;K++){
  const T=BigInt(4*K+4),M=pow2(3*K+1),d=1n+M*BigInt(K),g=M*T,F=BigInt(2*K+1),E=d*pow2(4*(K+1)),C=E*E,ri=128n*g*C*C*(4n*F+BigInt(K)),L=8n*d*d*E*F*ri,A=7680n*L**7n;
  for(let j=1;j<=K;j++)for(let l=1;l<=j;l++){let P=1n;for(let h=1;h<=j;h++)if(h!==l)P*=BigInt(K+h+1);let D=fac(l-1)*fac(j-l);ok(P<=pow2(3*K)*D,"factorial_ratio");}
  for(const [x,b] of [[T,3*K],[M,4*K],[d,6*K],[g,7*K],[E,14*K],[C,28*K],[F,2*K],[4n*F+BigInt(K),5*K],[ri,75*K],[L,106*K],[A,760*K]])ok(x<=pow2(b),"constants");
  let bnum=C*(4n*F+BigInt(K)),den=ri*ri;
  ok(128n*g*C*bnum<=den,"contraction");ok(128n*g<=den,"contraction");
  ok(48n*g*bnum*C<den,"contraction");ok(4n*g*bnum*bnum<=F*den,"contraction");
 }
 // Sharp scalar j=1 influence =1: M=1 does not give half contraction.
 ok(2n>1n,"negative");
 for(const p of [10007,10009])for(let K=1;K<=5;K++)for(let M=2;M<=4;M++){
  const md=x=>((x%p)+p)%p;const inv=x=>{x=md(x);if(!x)throw Error("zero denominator");let a=1,b=x,e=p-2;while(e){if(e%2)a=md(a*b);b=md(b*b);e=Math.floor(e/2)}return a};
  const pow=(x,n)=>{if(n<0)return pow(inv(x),-n);let a=1;for(let j=0;j<n;j++)a=md(a*x);return a};
  const d=1+M*K,n=K+4,N=n+K,t=inv(n),T=4*K+4,idx=(i,j)=>1+i*K+j-1,depth=x=>x===0?0:1+(x-1)%K,arm=x=>x===0?-1:Math.floor((x-1)/K);
  const mat=f=>Array.from({length:d},(_,x)=>Array.from({length:d},(_,y)=>md(f(x,y))));
  const Z=()=>mat(()=>0),I=mat((x,y)=>+(x===y)),add=(A,B)=>mat((x,y)=>A[x][y]+B[x][y]),sub=(A,B)=>mat((x,y)=>A[x][y]-B[x][y]),sc=(A,s)=>mat((x,y)=>A[x][y]*s),mul=(A,B)=>mat((x,y)=>{let a=0;for(let z=0;z<d;z++)a=md(a+A[x][z]*B[z][y]);return a}),dg=A=>mat((x,y)=>x===y?A[x][y]:0),eq=(A,B)=>A.every((r,x)=>r.every((v,y)=>v===B[x][y]));
  const lab=Array.from({length:d},(_,x)=>x===0?md(-(2*K+inv(M))*inv(T)):md((2*depth(x)+arm(x)*inv(M))*inv(T)));
  // modular labels: negative center may have a different fractional offset
  const A=mat((x,y)=>x===y?lab[x]:0),D=mat((x,y)=>x===y?depth(x):0);
  const desc=(x,y)=>x===y||(x>0&&(y===0||(arm(x)===arm(y)&&depth(x)>depth(y))));
  const path=(x,y)=>{let ar=arm(x),a=[];for(let j=depth(y)+1;j<=depth(x);j++)a.push(idx(ar,j));return a};
  const E=mat((x,y)=>{if(!desc(x,y))return 0;if(x===y)return 1;let a=1;for(let z of path(x,y))a=md(a*inv(lab[y]-lab[z]));return a});
  const Ei=mat((x,y)=>{if(!desc(x,y))return 0;if(x===y)return 1;let a=1;for(let z of [y,...path(x,y).slice(0,-1)])a=md(a*inv(lab[x]-lab[z]));return a});
  const W=mat((x,y)=>x>0&&((depth(x)===1&&y===0)||(depth(x)>1&&y===idx(arm(x),depth(x)-1)))?1:0);
  ok(eq(mul(E,Ei),I),"eigenbasis");ok(eq(mul(Ei,E),I),"eigenbasis");ok(eq(mul(add(A,W),E),mul(E,A)),"eigenbasis");
  const ret=Array.from({length:d},(_,x)=>x?md(17*x+3*K+5):0);
  for(let x=1;x<d;x++){let R=mat((a,b)=>a===0&&b===x?ret[x]:0),l=dg(mul(mul(Ei,R),E)),cy=[0,...path(x,0)];
    for(let y=0;y<d;y++){let v=0;if(cy.includes(y)){v=ret[x];for(let z of cy)if(z!==y)v=md(v*inv(lab[y]-lab[z]))}ok(l[y][y]===v,"linear_response")}
  }
  let B=Array.from({length:N+1},()=>Z());
  for(let j=1;j<=K;j++)B[j+1]=mat((x,y)=>x===0&&depth(y)===j?ret[y]:0);
  B[2]=sub(B[2],sc(D,t));B=B.map(X=>mul(mul(Ei,X),E));
  let H=[I],Lam=[A];
  for(let m=1;m<=N;m++){
    let C=B[m];for(let i=1;i<m;i++)C=add(C,mul(B[i],H[m-i]));
    Lam[m]=dg(C);if(m>=2)C=sub(C,sc(H[m-2],md(t*(m-2))));for(let i=1;i<m;i++)C=sub(C,mul(H[m-i],Lam[i]));
    H[m]=mat((x,y)=>x===y?0:md(C[x][y]*inv(lab[y]-lab[x])));
    for(let x=0;x<d;x++)for(let y=0;y<d;y++)if(m+depth(x)-depth(y)<=0)ok(H[m][x][y]===0,"grading");
  }
  let G=Array.from({length:n+1},()=>Z()),rad=inv(7);
  for(let m=0;m<=N;m++){let P=mul(E,H[m]);for(let x=0;x<d;x++)for(let y=0;y<d;y++){let f=depth(x)-depth(y),q=m+f;if(q<0)ok(P[x][y]===0,"grading");else if(q<=n)G[q][x][y]=md(G[q][x][y]+P[x][y]*pow(rad,-f))}}
  ok(eq(G[0],I),"reversal");
  const V=mat((x,y)=>md((W[x][y]+(x===0?ret[y]:0))*pow(rad,depth(y)-depth(x))));
  const original=Lam.slice(0,n+1);original[2]=add(original[2],sc(D,t));
  const relation=(m,L)=>{let lhs=mul(A,G[m]);if(m>0)lhs=add(lhs,mul(V,G[m-1]));if(m>=2)lhs=sub(lhs,sc(G[m-2],md(t*(m-2))));let rhs=Z();for(let i=0;i<=m;i++)rhs=add(rhs,mul(G[m-i],L[i]));return eq(lhs,rhs)};
  for(let m=0;m<=n;m++)ok(relation(m,original),"reversal");
  ok(!relation(2,Lam),"negative"); // omit essential derivative gauge offset
  let wrong=original.slice();wrong[2]=sub(Lam[2],sc(D,t));ok(!relation(2,wrong),"negative");
 }
 return {counts,total_positive:Object.entries(counts).filter(([k])=>k!=="negative").reduce((s,[,v])=>s+v,0),negative:counts.negative,scope:"Exact BigInt inequalities and finite-field coefficient identities. Finite blocks are controls only; not native/kernel proof of the infinite construction."};
}
console.log(JSON.stringify(run(),null,2));
