const audit = function audit(){
 const eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 const add=(a,b)=>a.map((r,i)=>r.map((v,j)=>v+b[i][j]));
 const scale=(a,k)=>a.map(r=>r.map(v=>k*v));
 const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0n)));
 const eq=(a,b)=>a.every((r,i)=>r.every((v,j)=>v===b[i][j]));
 const trace=a=>a.reduce((s,r,i)=>s+r[i],0n);
 const zero=n=>scale(eye(n),0n);
 const assert=(b,msg)=>{if(!b)throw Error(msg)};
 function block(n,k){return Array.from({length:2**n},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,"").length===k)}
 function h(bs,a,b){let I=eye(bs.length);let M=bs.map(i=>bs.map(j=>{let x=((j>>a)^(j>>b))&1;return BigInt(i===(j^(x<<a)^(x<<b)))}));return add(I,scale(M,-1n))}
 function certify(M,roots){
  const I=eye(M.length);
  let prod=I;
  for(const r of roots)prod=mul(prod,add(M,scale(I,-r)));
  assert(eq(prod,zero(M.length)),"annihilator");
  let sum=zero(M.length),weighted=zero(M.length),ranks=[];
  // common denominator, all exact integers
  const ds=roots.map(r=>roots.filter(s=>s!==r).reduce((a,s)=>a*(r-s),1n));
  const den=ds.reduce((a,b)=>a*(b<0n?-b:b),1n);
  for(let i=0;i<roots.length;i++){
   const r=roots[i];let P=I;
   for(const s of roots)if(s!==r)P=mul(P,add(M,scale(I,-s)));
   P=scale(P,den/ds[i]);
   assert(eq(mul(P,P),scale(P,den)),"projector idempotence");
   assert(trace(P)%den===0n,"integral rank");
   let rank=trace(P)/den;assert(rank>=0n,"nonnegative rank");
   ranks.push(Number(rank));
   sum=add(sum,P);weighted=add(weighted,scale(P,r));
  }
  assert(eq(sum,scale(I,den)),"resolution");assert(eq(weighted,scale(M,den)),"spectral identity");
  return ranks;
 }
 let five=[],three=[],sandwich=0,negative=0;
 for(let k=0;k<=5;k++){
  const bs=block(5,k), I=eye(bs.length), P=h(bs,0,1);let D=zero(bs.length);
  for(let j=2;j<5;j++)D=add(D,add(h(bs,0,j),h(bs,1,j)));
  assert(eq(mul(D,P),scale(P,3n)),"singlet restriction");
  assert(eq(mul(P,D),scale(P,3n)),"commutation");
  const M=add(add(scale(I,16n),scale(D,-2n)),scale(P,-5n));
  five.push({weight:k,dimension:bs.length,ranks:certify(M,[0n,6n,12n,16n])});
  if(k===1){
    const v=bs.map(i=>i===1?1n:i===2?-1n:0n);
    const form=(A)=>v.reduce((s,x,i)=>s+x*A[i].reduce((t,y,j)=>t+y*v[j],0n),0n);
    assert(form(M)===0n,"singlet equality");assert(form(add(M,scale(P,-1n)))<0n,"strengthening control");negative++;
    assert(form(add(M,scale(I,-1n)))<0n,"constant control");negative++;
  }
 }
 for(let k=0;k<=3;k++){
  const bs=block(3,k),I=eye(bs.length),A=h(bs,0,1),B=h(bs,0,2),C=h(bs,1,2);
  assert(eq(mul(mul(A,B),A),A),"h_ab h_ac h_ab=h_ab");sandwich++;
  const T=add(scale(I,3n),scale(add(add(A,B),C),-1n));
  three.push({weight:k,dimension:bs.length,ranks:certify(T,[0n,3n])});
 }
 return {five,three,sandwich,negative,scope:"exact integer finite physical operators, not complete theorem or native validation"};
};
console.log(JSON.stringify(audit(),null,2));
