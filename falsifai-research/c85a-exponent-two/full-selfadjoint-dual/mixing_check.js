const check=function(){
 "use strict";
 const p=1009,m=x=>((x%p)+p)%p;
 let seed=86125;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%p};
 const z=d=>Array.from({length:d},()=>Array(d).fill(0)),id=d=>z(d).map((r,i)=>r.map((_,j)=>+(i===j))),ran=d=>z(d).map(r=>r.map(rnd));
 const add=(a,b)=>a.map((r,i)=>r.map((v,j)=>m(v+b[i][j]))),sub=(a,b)=>a.map((r,i)=>r.map((v,j)=>m(v-b[i][j]))),sc=(s,a)=>a.map(r=>r.map(v=>m(s*v)));
 const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>m(r.reduce((s,v,k)=>s+v*b[k][j],0))));
 const adj=a=>a[0].map((_,j)=>a.map(r=>r[j]));
 const equal=(a,b)=>a.every((r,i)=>r.every((v,j)=>v===b[i][j]));
 const blocks=(n,d)=>Array.from({length:n},()=>Array.from({length:n},()=>z(d)));
 function bm(a,b,d){let n=a.length,c=blocks(n,d);for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)c[i][j]=add(c[i][j],mul(a[i][k],b[k][j]));return c}
 let out={cases:0,superdiagonalEntries:0,sourceTraceEntries:0,topRowEntries:0,firstColumnEntries:0,negativeControls:0,rationalChecks:0};
 const ok=(v,s)=>{if(!v)throw Error(s)};
 const eq=(a,b,key)=>{ok(equal(a,b),key);out[key]+=a.length*a[0].length};
 for(let n=3;n<=13;n++)for(let d=1;d<=4;d++)for(let rep=0;rep<3;rep++){
  out.cases++;
  let I=id(d),c=[0],U=[null],G=blocks(n,d),D=blocks(n,d).map(r=>r.map(()=>ran(d)));
  for(let j=1;j<n;j++){c[j]=1+rnd();U[j]=ran(d);G[0][j-1]=sc(c[j],U[j]);G[j][j-1]=I}
  const E=bm(D,G,d).map((r,i)=>r.map((x,j)=>sub(sub(x,bm(G,D,d)[i][j]),i===j?I:z(d))));
  const b=[null,...D.map(r=>r[0])],x3=D[0][2];
  let tail=add(x3,E[n-2][n-1]);
  for(let k=2;k<=n-2;k++)tail=add(tail,sub(E[k-1][k],sc(c[k+1],mul(b[k],U[k+1]))));
  eq(tail,z(d),"superdiagonalEntries");
  let sum=z(d),diag=z(d);
  for(let i=1;i<n;i++)sum=add(sum,sc(c[i],sub(mul(b[i],U[i]),mul(U[i],b[i]))));
  for(let i=1;i<=n;i++)diag=add(diag,E[i-1][i-1]);
  eq(sum,add(sc(n,I),diag),"sourceTraceEntries");
  for(let i=2;i<n;i++)eq(D[i-1][1],add(sub(b[i-1],sc(c[1],mul(b[i],U[1]))),E[i-1][0]),"firstColumnEntries");
  let rhs=sc(c[1],mul(U[1],D[0][1]));
  for(let i=2;i<n;i++)rhs=add(rhs,sc(c[i],mul(U[i],add(sub(b[i-1],sc(c[1],mul(b[i],U[1]))),E[i-1][0]))));
  rhs=add(sub(rhs,sc(c[2],mul(b[1],U[2]))),E[0][1]);
  eq(x3,rhs,"topRowEntries");
  if(!equal(x3,sub(rhs,E[0][1])))out.negativeControls++;
 }
 function ck(v){ok(v,"rational check");out.rationalChecks++}
 // q>=8: c_j/c_(j+1)=4+17/(4(q^2-1))<=4+17/252<4.1.
 ck(10n*(16n*64n+1n)<41n*4n*(64n-1n));
 ck(19n*192n===192n*(4n+3n+12n));
 ck(41n*19n===779n);
 ck(480n*2n>779n);
 // 1-1/40-1/4-(41/5)/40 >1/2
 ck(200n-5n-50n-41n>100n);
 // n>=8: 25/24*2^-n <=1/(20n), by induction n/2^n decreases
 ck(25n*20n*8n<=24n*(2n**8n));
 // 1-[1+(41/5)(n-2)]/(20n) > 1/2
 for(let n=3n;n<=100n;n++)ck(2n*(5n+41n*(n-2n))<100n*n);
 // 126/1025 = c2/(2 c1)
 ck(4032n*65n*1025n===126n*66625n*32n);
 ok(out.negativeControls>0,"omitted E12 negative");
 return out;
};
console.log(JSON.stringify(check(),null,2));
