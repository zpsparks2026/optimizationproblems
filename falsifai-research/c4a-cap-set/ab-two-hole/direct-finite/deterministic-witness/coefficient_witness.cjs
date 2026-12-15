"use strict";
// Explicit coefficient-mask certificates for the finite node's actual subspaces.
// Independent row-rank calculation checks the ordered pivot positions.
const bit=(v,i)=>Number((v>>BigInt(i))&1n);
const low=v=>(v&-v).toString(2).length-1;
function certifiedSpace(columns,indices){
  const b=new Map();
  for(const i of indices){
    let v=columns[i],m=1n<<BigInt(i);
    for(const [p,u] of [...b].sort((a,b)=>a[0]-b[0]))if(bit(v,p)){v^=u.v;m^=u.m}
    if(!v)continue;
    const p=low(v);
    for(const [q,u] of b)if(bit(u.v,p))b.set(q,{v:u.v^v,m:u.m^m});
    b.set(p,{v,m});
  }
  const pivots=[...b.keys()].sort((a,b)=>a-b);
  const allowed=indices.reduce((m,i)=>m|(1n<<BigInt(i)),0n);
  for(const [p,u] of b){
    if((u.m&~allowed)!==0n||!u.m||!u.v||low(u.v)!==p)throw Error("bad support/pivot");
    let v=0n;for(const i of indices)if(bit(u.m,i))v^=columns[i];
    if(v!==u.v||pivots.some(q=>bit(v,q)!==Number(q===p)))throw Error("bad representative");
  }
  return {b,pivots};
}
function rowPivots(columns,indices,R){
  const basis=new Map(),pivots=[];
  for(let r=0;r<R;r++){
    let row=0n;for(let j=0;j<indices.length;j++)if(bit(columns[indices[j]],r))row|=1n<<BigInt(j);
    // Reduce using first-nonzero row-echelon pivots, not the column representatives.
    while(row){const p=low(row);if(basis.has(p))row^=basis.get(p);else{basis.set(p,row);pivots.push(r);break}}
  }
  return pivots;
}
function verify(columns,indices,R,ordinary){
  const w=certifiedSpace(columns,indices),p=rowPivots(columns,indices,R),q=ordinary(columns,indices);
  if(w.pivots.join(",")!==p.join(",")||w.pivots.join(",")!==q.p.join(","))throw Error("pivot disagreement");
  for(const [i,u] of w.b)if(u.v!==q.b.get(i))throw Error("reduced basis disagreement");
  return {rank:p.length,representatives:w.b.size};
}
module.exports={certifiedSpace,rowPivots,verify};
