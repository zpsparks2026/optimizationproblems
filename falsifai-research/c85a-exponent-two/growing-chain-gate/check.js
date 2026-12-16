"use strict";
function checker(){
 const p=1009,m=x=>((x%p)+p)%p;
 function inv(x){for(let y=1;y<p;y++)if(m(x*y)===1)return y;throw Error("not invertible")}
 const frac=(a,b)=>m(a*inv(b)), z=(a,b)=>Array.from({length:a},()=>Array(b).fill(0)), I=n=>z(n,n).map((r,i)=>r.map((_,j)=>+(i===j)));
 const tr=A=>A[0].map((_,j)=>A.map(r=>r[j])), add=(A,B)=>A.map((r,i)=>r.map((x,j)=>m(x+B[i][j]))), sc=(a,A)=>A.map(r=>r.map(x=>m(a*x))), sub=(A,B)=>add(A,sc(-1,B)), mul=(A,B)=>A.map(r=>B[0].map((_,j)=>m(r.reduce((s,x,k)=>s+x*B[k][j],0))));
 const eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j])); const block=(A,i,j,B)=>{for(let a=0;a<B.length;a++)for(let b=0;b<B[0].length;b++)A[i+a][j+b]=B[a][b];return A};
 const col=(N,i)=>block(z(N,2),i,0,I(2));
 let c={cases:0,gram_entries:0,range_entries:0,polynomial_entries:0,negative_controls:0,noncommuting_cases:0}; function chk(A,B,key){if(!eq(A,B))throw Error(key);c[key]+=A.length*A[0].length}
 let triples=[[3,4,5],[5,12,13],[8,15,17],[7,24,25],[20,21,29]];
 for(let n=2;n<=10;n++)for(let a=0;a<triples.length;a++)for(let b=0;b<triples.length;b++)if(a!==b){
  let N=2*n,[u,v,w]=triples[a],[x,y,q]=triples[b],t=frac(u,w),s=frac(v,w),t2=frac(x,q),s2=frac(y,q),O=[[frac(3,5),frac(-4,5)],[frac(4,5),frac(3,5)]],Y=mul(O,[[t,0],[0,t2]]),S=[[s,0],[0,s2]],V=z(N,N);
  block(V,0,0,Y);block(V,2,0,S);for(let j=1;j<n-1;j++)block(V,2*(j+1),2*j,I(2));
  let F=[I(N)];for(let k=1;k<=n+1;k++)F.push(mul(V,F[k-1]));
  let W=mul(F[n-1],col(N,0)),P=mul(W,tr(W)),Q=sub(I(N),P),en=col(N,2*(n-1)),e2=col(N,2);
  chk(mul(tr(W),W),I(2),"gram_entries");chk(mul(F[n-1],tr(F[n-1])),P,"range_entries");
  chk(mul(F[n-1],e2),z(N,2),"range_entries");chk(mul(F[n-2],e2),en,"range_entries");
  chk(mul(tr(en),mul(Q,en)),mul(tr(Y),Y),"gram_entries");chk(mul(tr(F[n]),F[n]),block(z(N,N),0,0,mul(tr(Y),Y)),"gram_entries");
  let D=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>m((i+2)*(j+7)+i*i*j+17*a+31*b))),E=sub(sub(mul(D,V),mul(V,D)),I(N)),R=z(N,N),k=n-1;
  for(let j=0;j<k;j++)R=add(R,mul(F[j],mul(E,F[k-1-j])));
  let comm=sub(mul(D,F[k]),mul(F[k],D));
  chk(comm,add(sc(k,F[k-1]),R),"polynomial_entries");chk(mul(Q,mul(comm,e2)),z(N,2),"range_entries");chk(mul(Q,mul(R,e2)),sc(-k,mul(Q,en)),"range_entries");
  // General polynomial derivative identity with coefficients 2, -3, 5, 1.
  let A=add(add(sc(2,F[0]),sc(-3,F[1])),add(sc(5,F[2]),F[3])),der=add(add(sc(-3,F[0]),sc(10,F[1])),sc(3,F[2])),Err=z(N,N);
  for(let l=1;l<=3;l++)for(let j=0;j<l;j++)Err=add(Err,sc([-0,-3,5,1][l],mul(F[j],mul(E,F[l-1-j]))));
  chk(sub(mul(D,A),mul(A,D)),add(der,Err),"polynomial_entries");
  if(eq(mul(Y,S),mul(S,Y)))throw Error("commuting control");c.noncommuting_cases++;
  let bad=V.map(r=>r.slice());block(bad,2,0,I(2));if(eq(mul(tr(bad),bad),mul(tr(V),V)))throw Error("bad S");c.negative_controls++;
  if(eq(mul(tr(en),mul(Q,en)),z(2,2)))throw Error("false terminal inclusion");c.negative_controls++;
  c.cases++;
 }
 return c;
}
console.log(JSON.stringify(checker(),null,2));
