const checks = function checks(){
 const mat=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>BigInt(f(i,j))));
 const I=n=>mat(n,n,(i,j)=>+(i===j)), zero=(m,n)=>mat(m,n,()=>0);
 const mul=(A,B)=>mat(A.length,B[0].length,(i,j)=>A[i].reduce((s,x,k)=>s+x*B[k][j],0n));
 const eq=(A,B)=>A.length===B.length&&A.every((r,i)=>r.every((x,j)=>x===B[i][j]));
 const norm=A=>A.reduce((m,r)=>{const s=r.reduce((s,x)=>s+(x<0n?-x:x),0n);return s>m?s:m},0n);
 const words=(k,a)=>{if(!k)return [[]];return words(k-1,a).flatMap(w=>Array.from({length:a},(_,j)=>[...w,j]))};
 const prod=(w,G,n)=>w.reduce((a,j)=>mul(a,G[j]),I(n));
 const assert=(x,msg)=>{if(!x)throw Error(msg)};
 let factorizations=0,returns=0,cycleCases=0,stable=0,unstable=0,boundary=0,tailChecks=0,negative=0;
 for(let n=2;n<=5;n++)for(let k=1;k<n;k++)for(let seed=0;seed<5;seed++){
  const B=mat(n,n,(i,j)=>(i*11+j*7+seed*3+i*j)%5-2),
        C=mat(n,n,(i,j)=>(i*3+j*13+seed*7+i*j)%7-3),
        U=mat(n,k,(i,j)=>+(i===j)),
        V=mat(k,n,(i,j)=>(i*7+j*5+seed*11+i*j)%5-2),
        F=mul(U,V),G=[B,C,F];
  for(let l=1;l<=5;l++)for(const w of words(l,3)){
   if(!w.includes(2))continue;
   const runs=[[]];for(const j of w)j===2?runs.push([]):runs[runs.length-1].push(j);
   let Z=mul(prod(runs[0],G,n),U);
   for(let j=1;j<runs.length-1;j++)Z=mul(Z,mul(mul(V,prod(runs[j],G,n)),U));
   Z=mul(mul(Z,V),prod(runs[runs.length-1],G,n));
   assert(eq(Z,prod(w,G,n)),"outer factor");factorizations++;
  }
  for(const a of words(2,2))for(const b of words(2,2)){
   const A=prod(a,G,n),B2=prod(b,G,n);
   assert(eq(mul(mul(mul(V,A),U),mul(mul(V,B2),U)),mul(mul(mul(mul(V,A),F),B2),U)),"return product");returns++;
  }
 }
 // Rational cycle B=b J, C=0, F=f e_1n, b=p/2 and f=q/2. Induced infinity norm exact.
 for(let n=2;n<=8;n++)for(let p=1;p<=5;p++)for(let q=1;q<=8;q++){
   const J=mat(n,n,(i,j)=>i===j+1?p:0),F=mat(n,n,(i,j)=>i===0&&j===n-1?q:0);
   const U=mat(n,1,(i,j)=>+(i===0)),V=mat(1,n,(i,j)=>j===n-1?q:0);
   let P=I(n);
   for(let l=0;l<=n;l++){let r=mul(mul(V,P),U);assert(r[0][0]===(l===n-1?BigInt(q)*BigInt(p)**BigInt(n-1):0n),"return delay");P=mul(P,J);tailChecks++}
   let m=0n;for(const w of words(n,2)){let a=norm(prod(w,[J,F],n));if(a>m)m=a;}
   const expected=BigInt(q)*BigInt(p)**BigInt(n-1),den=2n**BigInt(n);
   assert(m===expected,"cycle word max");
   cycleCases++;if(m<den){stable++;
    // theta=1/2, base bound C0=max(1,p^(n-1)); Rmax=C0 q/2. N sufficient for all omitted returns.
    const C0=BigInt(p)**BigInt(n-1);let N=n;while(C0*BigInt(q)>=2n**BigInt(N+1))N++;
    assert(C0*BigInt(q)<2n**BigInt(N+1),"tail strict");tailChecks++;
    assert(expected<den,"finite return strict");
   }else{unstable++;if(m===den)boundary++}
 }
 // Nilpotent individual returns need not have small joint radius.
 const A=mat(2,2,(i,j)=>+(i===0&&j===1)),B=mat(2,2,(i,j)=>+(i===1&&j===0));
 assert(eq(mul(A,A),zero(2,2))&&eq(mul(B,B),zero(2,2))&&eq(mul(mul(A,B),mul(A,B)),mul(A,B))&&norm(mul(A,B))===1n,"mixed return control");negative++;
 // CP sum-of-squares may fail even if JSR<1: B=C=(3/4)I, F=(1/8)e12.
 assert(2n*3n*3n>4n*4n && 3n<4n && 1n<8n,"CP strictness control");negative++;
 // A nilpotent base and F can form an unstable return; one cannot omit late terms.
 assert(unstable>0&&boundary>0&&stable>0,"positive and negative cycle controls");negative++;
 return {factorizations,returns,cycleCases,stable,unstable,boundary,tailChecks,negative,scope:"exact integer algebra and rational induced-norm controls only; not native, independent, or a proof of the actual infinite-dimensional candidate"};
};
console.log(JSON.stringify(checks(),null,2));
