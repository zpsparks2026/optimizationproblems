const result=(function check(){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],T=[501,550,600,700,870,950,990],B=[[1,0,0,0,0,0,0,0],[-17,1,0,0,0,0,0,-1],[-6,0,1,0,0,0,0,-1],[-3,0,0,1,0,0,0,-1],[-78,2,0,0,0,0,0,1],[-51,1,0,0,0,0,1,0],[-40,0,1,0,0,1,0,0],[-61,0,0,2,0,1,0,0],[-26,0,0,0,2,1,0,0],[-51,1,0,0,0,1,0,0],[21,0,0,0,0,-1,0,0]];
 const Z=[[-549,0,0,0,0,0],[500,-563,-563,-563,-730,500],[-563,500,-650,-650,500,-749],[402,-720,-730,-730,-720,500]],weights=[932,2,58,8]; const assert=(v,msg)=>{if(!v)throw Error(msg)};
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), sum=a=>a.reduce((s,x)=>s+x,0), W=E.map(e=>E.map(f=>({2:602,3:12341,4:493640})[new Set([...e,...f]).size]));
 const det=A=>A.length===0?1n:A[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(A.slice(1).map(row=>row.filter((_,k)=>k!==j))),0n);
 let minors=0, coeff=0, perms=0, checks=0;
 function matrices(z){
  const A=T.map(t=>z.map(x=>+(x<=-t))),S=A.map(sum), H=Array.from({length:8},()=>Array(8).fill(0));H[0][0]=4;
  for(let i=0;i<7;i++){H[0][i+1]=H[i+1][0]=602*S[i];for(let j=0;j<7;j++) H[i+1][j+1]=sum(A[i].map((x,k)=>x*dot(W[k],A[j])));}
  const G=B.map(b=>B.map(c=>dot(H.map(h=>dot(h,c)),b)));
  const a=B.slice(1).map(b=>z.map((_,k)=>dot(b.slice(1),A.map(x=>x[k])))),s=a.map(sum),L=s.map((x,i)=>602*x+4*B[i+1][0]);
  const P=a.map((x,i)=>a.map((y,j)=>sum(x.map((v,k)=>v*dot(W[k],y)))+602*(B[i+1][0]*s[j]+B[j+1][0]*s[i])+4*B[i+1][0]*B[j+1][0]));
  assert(G[0][0]===4,"constant");
  for(let i=0;i<10;i++){assert(G[0][i+1]===L[i],"linear");for(let j=0;j<10;j++){assert(G[i+1][j+1]===P[i][j],"quadratic");coeff++;}}
  const rows=[...L];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)rows.push(P[i][j]);for(let i=0;i<10;i++)rows.push(P[i][i]-L[i]);
  return {rows,H,G,ray:P[0][0]+P[1][1]-2*P[0][1],shift:P[0][0]+P[1][1]-2*P[0][1]-L[0]+L[1]};
 }
 const ps=[];function perm(a,r=[]){if(!a.length){ps.push(r);return;}a.forEach((v,i)=>perm(a.filter((_,k)=>k!==i),[...r,v]));}perm([0,1,2,3]);
 const ms=Z.map(z=>{assert(z.every(v=>v>=-1000&&v<=500),"domain");const G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>BigInt(i===j?1000:z[E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))])));
 for(let m=1;m<16;m++){const I=[0,1,2,3].filter(i=>m&(1<<i));assert(det(I.map(i=>I.map(j=>G[i][j])))>0n,"Gram positivity");minors++;}
 const out=matrices(z); for(const p of ps){const y=E.map(([i,j])=>z[E.findIndex(([a,b])=>a===Math.min(p[i],p[j])&&b===Math.max(p[i],p[j]))]);assert(JSON.stringify(matrices(y).rows)===JSON.stringify(out.rows),"permutation");perms++;}return out;});
 const total=Array.from({length:65},(_,i)=>sum(ms.map((x,k)=>weights[k]*x.rows[i]))),ray=sum(ms.map((x,k)=>weights[k]*x.ray)),shift=sum(ms.map((x,k)=>weights[k]*x.shift));
 assert(sum(weights)===1000&&weights.every(x=>x>0),"mass");assert(Math.min(...total)===3744&&ray===-11298344&&shift===-11815408,"witness exact");
 // Exhaust every threshold category (not asserted physically realizable). The congruence is an algebraic identity.
 const V=[0,-501,-550,-600,-700,-870,-950,-990];let z=Array(6).fill(0);
 // Deterministic full 8^3 slice + 512 independent six-coordinate cases; no claim all categories.
 for(let n=0;n<512;n++){for(let j=0;j<6;j++)z[j]=V[(n>>(3*(j%3)))%8];matrices(z);checks++;}
 let rng=29;for(let n=0;n<512;n++){for(let j=0;j<6;j++){rng=(Math.imul(rng,1664525)+1013904223)>>>0;z[j]=V[rng>>>29];}matrices(z);checks++;}
 // Explicit inverse for K from q: K870=21-q9; K501=q8+51-K870; K550=q5+40-K870; K600=q2+3+K990; K990=q3+78-2K501; K700=(q7+26-K870)/2; K950=q4+51-K501.
 for(let t=0;t<8;t++){const u=Array(8).fill(0);u[t]=1;const q=B.map(b=>dot(b,u));const k870=21*q[0]-q[10],k501=q[9]+51*q[0]-k870,k550=q[6]+40*q[0]-k870,k990=q[4]+78*q[0]-2*k501,k600=q[3]+3*q[0]+k990,k700=(q[8]+26*q[0]-k870)/2,k950=q[5]+51*q[0]-k501;assert(JSON.stringify([q[0],k501,k550,k600,k700,k870,k950,k990])===JSON.stringify(u),"left inverse");}
 return {atoms:Z,weights,denominator:1000,gram_minors:minors,permutations:perms,category_tests:checks,coefficient_checks:coeff,scalar_minimum_numerator:Math.min(...total),rayleigh_numerator:ray,shifted_difference_numerator:shift,all_scalar_numerators:total,block_dimension:8,packed_entries:36,left_inverse_basis_checks:8};
})();
console.log(JSON.stringify(result,null,2));
