function covarianceAudit(fixedMapModule,mtext,rtext,paths){
 const fail=(m)=>{throw Error(m)}, ok=(x,m)=>{if(!x)fail(m)}, bit=i=>1n<<BigInt(i), range=n=>Array.from({length:n},(_,i)=>i);
 let seed=0x4c591a21;const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0};
 const shuffle=a=>{a=a.slice();for(let i=a.length-1;i>0;i--){const j=rand()%(i+1);[a[i],a[j]]=[a[j],a[i]]}return a};
 const M=fixedMapModule(mtext,rtext,paths), output=[];let pairComparisons=0,wordChecks=0,edgeChecks=0,mutationRejected=0,rank0Checks=0;
 for(const row of paths.results){
   const n=row.b, orient=Array(n);row.paths.forEach((s,j)=>[...s].forEach((x,i)=>orient[j+3*i]=+x));
   const ks=new Map();for(let k=16;k<=n-16;k++){let mode=''+orient[k-2]+orient[k+1];if(!ks.has(mode)||Math.abs(k-n/2)<Math.abs(ks.get(mode)-n/2))ks.set(mode,k)}
   const vals=[...new Set([9,13,...ks.values()])], h0=orient[0]===0?0:orient[n-1]===1?n-1:null;
   const cases=[]; 
   for(const k of vals){
     // Construct actual invertible flags from a fixed pivot profile; column operations preserve invertibility.
     const ps=range(k).map(i=>i===k-1&&k>15?i+2:i), fs=range(n).filter(i=>!ps.includes(i));
     const W=ps.map(i=>fs.reduce((z,j)=>j>i&&(rand()&1)?z|bit(j):z,bit(i))), Q=fs.map(bit);
     for(const v of [W,Q])for(let t=0;t<3*v.length;t++){const i=rand()%v.length,j=rand()%v.length;if(i!==j)v[i]^=v[j]}
     for(let j=0;j<Q.length;j++)Q[j]^=W[rand()%W.length];
     const V=W.concat(Q), perm=shuffle(range(n)), P=perm.map(i=>V[i]), F=M.createFlag(V,n), G=M.createFlag(P,n);
     const compare=(a,b)=>{ok(a.color===b.color,"permuted color differs");if(a.legs){ok(b.legs&&a.legs.length===b.legs.length,"leg shape");for(let i=0;i<a.legs.length;i++){for(const key of ["pairs","selected","failed"])ok(a.legs[i][key]===b.legs[i][key],"permuted leg "+key);pairComparisons+=a.legs[i].pairs;}}wordChecks++};
     const w=range(n).map(i=>i<k?1:-1), w2=perm.map(i=>w[i]); const a=F.evaluate(w),c=G.evaluate(w2);compare(a,c);
     for(const i of [0,k-1,k,n-1]){const z=w.slice();z[i]=0;compare(F.evaluate(z),G.evaluate(perm.map(j=>z[j])));edgeChecks++;}
     for(const h of [0,n-1]){const z=range(n).map(i=>i===n-1?0:i<h?1:-1);compare(F.evaluate(z),G.evaluate(perm.map(j=>z[j])));edgeChecks++;if((h===0&&orient[h]===0)||(h===n-1&&orient[h]===1))rank0Checks++;}
     // A column-only permutation is not the claimed action; detect differences but do not require each fixture to distinguish it.
     const wrong=G.evaluate(w);if(a.color!==wrong.color||(a.legs&&wrong.legs&&a.legs.some((x,i)=>x.selected!==wrong.legs[i].selected||x.failed!==wrong.legs[i].failed)))mutationRejected++;
     cases.push({k,mode:""+orient[k-2]+orient[k+1],color:a.color,pairs:a.legs.reduce((s,t)=>s+t.pairs,0),selected:a.legs.reduce((s,t)=>s+t.selected,0),failed:a.legs.reduce((s,t)=>s+t.failed,0)});
   }
   output.push({arity:n,centralModes:[...ks.keys()],cases});
 }
 ok(mutationRejected>0,"non-equivariant control unexercised");
 return {scope:"Deterministic real source-map covariance regression; no probability estimate; no native execution",arities:output,wordChecks,edgeChecks,pairComparisons,rank0Checks,mutationRejected,seed:0x4c591a21};
}
module.exports={covarianceAudit};
