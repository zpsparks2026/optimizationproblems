'use strict';
const audit = function audit(maxN=5){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const first=x=>31-Math.clz32(x&-x),last=x=>31-Math.clz32(x),parity=x=>{let z=0;while(x){x&=x-1;z^=1}return z};
 const signature=W=>W.join(",");
 const extend=(W,v)=>[...W,...W.map(w=>w^v)].sort((a,b)=>a-b);
 const pivots=(W,n)=>{let prev=1,P=0;for(let t=0;t<n;t++){const s=new Set(W.map(w=>w&((1<<(t+1))-1))).size;if(s>prev){P|=1<<t;prev=s}}return P};
 const canonical=(W,P,r)=>{const v=W.filter(w=>(w&P)===(1<<r));assert(v.length===1,"not canonical");return v[0]};
 const group=(n)=>{const A=[[0]],seen=new Set(["0"]);for(let i=0;i<A.length;i++)for(let v=1;v<1<<n;v++)if(!A[i].includes(v)){let U=extend(A[i],v),k=signature(U);if(!seen.has(k)){seen.add(k);A.push(U)}}return A};
 const results=[];
 for(let n=1;n<=maxN;n++){
  let stats={n,subspaces:0,deletionPairs:0,additionPairs:0,readerIndices:0,independentTriples:0,collapsedTriples:0,wrongDeletionReader:0,wrongAdditionReader:0};
  for(const W of group(n)){
   stats.subspaces++;const P=pivots(W,n);const forms=[];const reps=[];
   for(let u=1;u<1<<n;u++){if((u&P)===u)forms.push(u);if((u&P)===0)reps.push(u)}
   const D=forms.map(l=>{const U=W.filter(w=>!parity(w&l));return {l,U,Q:pivots(U,n)}});
   for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++){
    const {l,U,Q}=D[i],{l:m,U:V,Q:R}=D[j];if(last(l)!==last(m))continue;
    const e=last(l),d=last(l^m);const L=U.filter(w=>V.includes(w));assert(Q===R&&Q===(P^(1<<e))&&pivots(L,n)===(Q^(1<<d)),"deletion pivot");
    const diff=canonical(U,Q,d)^canonical(V,Q,d);assert(diff===canonical(W,P,e),"deletion reader");
    assert((diff&(1<<e))!==0,"ideal deletion reader");
    if(!(diff&(1<<d)))stats.wrongDeletionReader++;
    stats.deletionPairs++;
   }
   const E=reps.map(a=>{const U=extend(W,a);return {a,U,Q:pivots(U,n)}});
   for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
    const {a,U,Q}=E[i],{a:c,U:V,Q:R}=E[j];if(first(a)!==first(c))continue;
    const e=first(a),d=first(a^c);assert(Q===R&&Q===(P|(1<<e))&&pivots(extend(U,c),n)===(Q|(1<<d)),"addition pivot");
    for(let t=0;t<n;t++)if(Q&(1<<t)){
     const diff=canonical(U,Q,t)^canonical(V,Q,t),want=t===e?1:(canonical(W,P,t)>>e)&1;
     assert(((diff>>d)&1)===want,"addition reader");stats.readerIndices++;
    }
    assert(((canonical(U,Q,e)^canonical(V,Q,e))>>d&1)===1,"ideal addition reader");
    if(!( (canonical(U,Q,e)^canonical(V,Q,e))>>e&1))stats.wrongAdditionReader++;
    stats.additionPairs++;
   }
   for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++){
    const x=E[i],y=E[j],z=E[k];if((x.a^y.a)===z.a)continue;stats.independentTriples++;
    if(x.Q!==y.Q||y.Q!==z.Q)continue;
    const xy=pivots(extend(x.U,y.a),n),yz=pivots(extend(y.U,z.a),n),zx=pivots(extend(z.U,x.a),n);
    if(xy===yz&&yz===zx)stats.collapsedTriples++;
   }
  }
  assert(stats.collapsedTriples===0,"collapsed selected triple");
  results.push(stats)
 }
 return results
};
console.log(JSON.stringify(audit(),null,2));
