'use strict';
function check(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const seq=n=>Array.from({length:n},(_,i)=>i);
 const pop=x=>{let k=0;while(x){k+=x&1;x>>=1}return k};
 const basis=(n,k)=>seq(1<<n).filter(x=>pop(x)===k);
 const mat=(n,k,edges)=>{
   const b=basis(n,k),idx=new Map(b.map((x,i)=>[x,i])),a=b.map(()=>b.map(()=>0n));
   for(const [i,j,w] of edges)for(const [col,v] of b.entries()){
     const u=((v>>i)&1)===((v>>j)&1)?v:v^((1<<i)|(1<<j));
     a[idx.get(u)][col]-=BigInt(w);
   }return a
 };
 const mul=(A,B)=>A.map((r,i)=>B[0].map((_,j)=>r.reduce((t,a,k)=>t+a*B[k][j],0n)));
 const pmul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]+=v*w));return c};
 const poly=(factors)=>factors.reduce(pmul,[1n]);
 const char=A=>{
  const n=A.length,tr=[0n];let P=A;
  for(let j=1;j<=n;j++){tr.push(P.reduce((t,r,i)=>t+r[i],0n));if(j<n)P=mul(P,A)}
  const c=[1n];for(let k=1;k<=n;k++){let z=0n;for(let i=1;i<=k;i++)z+=c[k-i]*tr[i];assert(z%BigInt(k)===0n,"Newton divisibility");c.push(-z/BigInt(k))}
  return c
 };
 const F0=[[1n,6n]],F1=[...F0,[1n,4n,-2n],[1n,8n,14n]],F2=[[1n,2n],...F1,[1n,2n,-12n],[1n,2n,-4n]];
 const edges=[[0,1,1],[1,2,2],[2,3,2],[3,4,1]];
 let sectors=0,coefficients=0;
 for(let k=0;k<=5;k++){const A=mat(5,k,edges),f=poly([F0,F1,F2][Math.min(k,5-k)]),c=char(A);assert(f.length===c.length&&f.every((x,i)=>x===c[i]),"factorization "+k);sectors++;coefficients+=c.length}
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],scale=(a,s)=>a.map(x=>x*s),rmul=(a,b)=>[a[0]*b[0]+13n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],eq=(a,b)=>a.every((x,i)=>x===b[i]),zero=()=>[0n,0n];
 const apply=(A,v)=>A.map(r=>r.reduce((t,a,i)=>add(t,scale(v[i],a)),zero()));
 const dot=(a,b)=>a.reduce((t,x,i)=>add(t,rmul(x,b[i])),zero());
 const v=[[2n,0n],[-3n,-1n],[3n,1n],[3n,1n],[-8n,-2n],[3n,1n],[-2n,0n],[3n,1n],[-3n,-1n],[2n,0n]],L=[-1n,1n],N=dot(v,v);
 assert(eq(N,[260n,68n]),"norm");
 const Av=apply(mat(5,2,edges),v);let eigenRows=0,uniformEdges=0;
 for(let i=0;i<v.length;i++){assert(eq(Av[i],rmul(L,v[i])),"eigenvector "+i);eigenRows++}
 for(const [i,j] of edges){const e=dot(v,apply(mat(5,2,[[i,j,1]]),v));assert(eq(scale(e,6n),rmul(L,N)),"uniform marginal");uniformEdges++}
 const den=1000000n,up=2605552n,down=2605551n;
 assert((up+den)**2n>13n*den**2n,"upper bracket");assert((down+den)**2n<13n*den**2n,"lower bracket");assert(6n*87n*den>200n*up,"threshold separation");
 // Exact two-sided controls: replacing upper by down fails; unweighted bound < 1.855 is invalid only for uniform weights, not used here.
 let rejected=0;
 if((down+den)**2n<13n*den**2n)rejected++;else throw Error("lower endpoint mutation");
 const bad=edges.map(e=>e.slice());bad[1][2]=1;
 if(!char(mat(5,2,bad)).every((x,i)=>x===poly(F2)[i]))rejected++;else throw Error("weight mutation");
 const badv=v.map(a=>a.slice());badv[0][0]+=1n;
 if(apply(mat(5,2,edges),badv).some((a,i)=>!eq(a,rmul(L,badv[i]))))rejected++;else throw Error("witness mutation");
 // K2,2 state in two-up sector: 2 for pairs in one bipartition, -1 for mixed.
 const C=[[0,1,1],[1,2,1],[2,3,1],[3,0,1]],b=basis(4,2),u=b.map(x=>[x===5||x===10?2n:-1n,0n]),un=dot(u,u);
 assert(eq(un,[12n,0n]),"C4 norm");let c4Edges=0;
 for(const e of C){assert(eq(scale(dot(u,apply(mat(4,2,[e]),u)),2n),un),"C4 saturation");c4Edges++}
 return {sectors,characteristicCoefficients:coefficients,eigenRows,uniformEdges,c4Edges,rejected,exactUpper:"sqrt(13)-1",rationalUpper:"2605552/1000000",sharpUniform:"(sqrt(13)-1)/6",graphThreshold:"87/200"};
}
console.log(JSON.stringify(check(),null,2));
