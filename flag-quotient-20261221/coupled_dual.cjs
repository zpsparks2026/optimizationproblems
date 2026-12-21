// Exact regression of the R/L inverse-transpose coupling via orthogonal subspaces.
// All central free bits in five old pivots x two central free rows are enumerated;
// exterior coefficients varied deterministically, not exhausted. Universal proof is separate.
const ck=(x,m)=>{if(!x)throw Error(m)};
const range=(a,b)=>Array.from({length:Math.max(0,b-a+1)},(_,i)=>a+i);
const lead=x=>31-Math.clz32(x&-x);
const pivot=b=>{let m=new Map;for(let v of b){while(v){const p=lead(v);if(m.has(p))v^=m.get(p);else{m.set(p,v);break}}}return [...m.keys()].sort((a,b)=>a-b)};
const canonical=b=>{let rows=new Map;for(let v of b){while(v){const p=lead(v);if(rows.has(p))v^=rows.get(p);else{rows.set(p,v);break}}}const ps=[...rows.keys()].sort((a,b)=>a-b);for(const q of [...ps].reverse())for(const p of ps.filter(x=>x<q)){if((rows.get(p)>>q)&1)rows.set(p,rows.get(p)^rows.get(q))}return rows};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const permute=(v,p)=>p.reduce((z,q,i)=>z|(((v>>q)&1)<<i),0);
let result={R:0,L:0,dimension_pairs:0,negative_controls:0};
for(let k=8;k<=12;k++)for(let l=8;l<=12;l++){
 const n=k+l;result.dimension_pairs++;
 for(const side of ["R","L"]){
  const P=side==="R"?[...range(0,k-2),k+1]:[...range(0,k-3),k+1,k+4];
  const Q=range(0,n-1).filter(x=>!P.includes(x));
  const central=side==="R"?[k-1,k]:[k-2,k-1];
  const ps=P.filter(x=>x<central[0]).slice(-5);
  const excluded=side==="R"?[[k-2,k-1]]:[[k-3,k-2],[k-3,k-1],[k-4,k-1],[k-5,k-1]];
  const free=ps.flatMap(p=>central.filter(q=>!excluded.some(([a,b])=>a===p&&b===q)).map(q=>[p,q]));
  const pi=side==="R"?[...range(k+2,n-1).reverse(),k,k+1,k-2,k-1,...range(0,k-3).reverse()]:[...Q.filter(q=>!central.includes(q)).reverse(),k+4,k+1,k-3,k-2,k-4,k-5,k-1,...P.filter(p=>![k+4,k+1,k-3,k-4,k-5].includes(p)).reverse()];
  ck(pi.length===n&&new Set(pi).size===n,"permutation");
  for(let mask=0;mask<(1<<free.length);mask++){
   const A=P.map(p=>{let v=1<<p;for(const q of Q){if(q<p)continue;let bit=0;if(central.includes(q)&&ps.includes(p)){const j=free.findIndex(([a,b])=>a===p&&b===q);bit=j<0?0:(mask>>j)&1}else bit=((p*31+q*17+mask*13+k+l)>>>((p+q)%7))&1;v|=bit<<q}return v});
   ck(eq(pivot(A),P),"old pivots");
   const dual=Q.map(q=>P.reduce((v,p,i)=>v|(((A[i]>>q)&1)<<p),1<<q));
   const B=dual.map(v=>permute(v,pi)),C=canonical(B);
   const expected=side==="R"?[...range(0,l-2),l+1]:[...range(0,l-3),l+1,l+4];
   ck(eq([...C.keys()].sort((a,b)=>a-b),expected),"dual pivot mismatch");
   if(side==="R")ck(((C.get(l-2)>>(l-1))&1)===0,"dual R zero");
   result[side]++;
  }
 }
}
// R: omitting the prescribed zero lets the transformed second central entry be nonzero.
// L: omitting the prescribed two zeros at k-3 lets the third central entry become a pivot.
for(const side of ["R","L"]){
 const k=8,l=8,n=k+l,P=side==="R"?[...range(0,k-2),k+1]:[...range(0,k-3),k+1,k+4],Q=range(0,n-1).filter(x=>!P.includes(x));
 const p=side==="R"?k-2:k-3,q=side==="R"?k-1:k-2;
 const A=P.map(x=>(1<<x)|(x===p?1<<q:0));
 const dual=Q.map(q=>P.reduce((v,p,i)=>v|(((A[i]>>q)&1)<<p),1<<q));
 const pi=side==="R"?[...range(k+2,n-1).reverse(),k,k+1,k-2,k-1,...range(0,k-3).reverse()]:[...Q.filter(q=>![k-2,k-1].includes(q)).reverse(),k+4,k+1,k-3,k-2,k-4,k-5,k-1,...P.filter(p=>![k+4,k+1,k-3,k-4,k-5].includes(p)).reverse()];
 const C=canonical(dual.map(v=>permute(v,pi))),expected=side==="R"?[...range(0,l-2),l+1]:[...range(0,l-3),l+1,l+4];
 ck(!eq([...C.keys()].sort((a,b)=>a-b),expected)||(side==="R"&&((C.get(l-2)>>(l-1))&1)),"mutation not rejected");result.negative_controls++;
}
console.log(JSON.stringify(result,null,2));
