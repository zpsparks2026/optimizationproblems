/* Exact selected-mode independent literal triangle/closed-walk replay. */
function exactSelected(R,W){
 const n=3840,D=1048576,B=BigInt(D),H=BigInt(n)**4n*B**6n,need=(x,m)=>{if(!x)throw Error(m)},key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 need(R.length===n&&R.every(r=>r.length===n),"matrix size");
 function structure(modes){let loads=new Map;const adj=modes.map(m=>{let A=new Map;for(const e of m.edges){need(Array.isArray(e)&&e.length===3,"edge");let[i,j,x]=e;need(Number.isInteger(i)&&Number.isInteger(j)&&i>=0&&i<j&&j<n&&Number.isSafeInteger(x)&&x!==0&&Math.abs(x)<=D,"edge data");if(!A.has(i))A.set(i,new Map);if(!A.has(j))A.set(j,new Map);need(!A.get(i).has(j),"duplicate edge");A.get(i).set(j,BigInt(x));A.get(j).set(i,BigInt(x));let k=key(i,j);loads.set(k,(loads.get(k)||0)+Math.abs(x));}return A;});
 let minSlack=Infinity,tight=0;for(const [k,x] of loads){let i=Math.floor(k/n),j=k%n;need(R[i][j]===R[j][i],"symmetry");let s=Math.min(R[i][j],D-R[i][j])-x;need(Number.isInteger(s)&&s>=0,"capacity "+i+" "+j);minSlack=Math.min(s,minSlack);if(!s)tight++;}
 return {adj,capacity:{keys:loads.size,minSlack,tight}};
 }
 need(new Set(W.modes.map(m=>m.id)).size===W.modes.length,"duplicate mode");
 const {adj,capacity}=structure(W.modes);let controls=0;
 const fail=f=>{let ok=false;try{f()}catch(e){ok=true}need(ok,"negative control accepted");controls++};
 const one=W.modes[0],e=one.edges[0];fail(()=>structure([{...one,edges:[...one.edges,e]}]));fail(()=>structure([{...one,edges:[[e[0],e[0],1],...one.edges]}]));fail(()=>structure([{...one,edges:[[e[0],e[1],D]]}]));
 const rows=[];const cube=B**3n;
 for(let a=0;a<adj.length;a++){
  const A=adj[a];let triangles=0,terms=0,walks=0,cubic=0n,quartic=0n,positiveWalk=0n;
  for(const [i,Ni] of A)for(const [j,x] of Ni)if(i<j)for(const [k,y] of A.get(j))if(j<k&&Ni.has(k)){
   let q=0n,fullR=0,fullB=0;const Ri=R[i],Rj=R[j],Rk=R[k];
   for(let l=0;l<n;l++){let r=Ri[l],s=Rj[l],t=Rk[l];if(r===D&&s===D&&t===D)fullR++;else if(r&&s&&t)q+=BigInt(r)*BigInt(s)*BigInt(t);
    if(r===0&&s===0&&t===0)fullB++;else if(r<D&&s<D&&t<D)q-=BigInt(D-r)*BigInt(D-s)*BigInt(D-t);}
   q+=BigInt(fullR-fullB)*cube;triangles++;terms+=n;cubic+=24n*x*y*Ni.get(k)*q;
  }
  for(const [i,Ni] of A)for(const [j,x] of Ni)for(const [k,y] of A.get(j))for(const [l,z] of A.get(k))if(Ni.has(l)){
   const prod=x*y*z*Ni.get(l),r=BigInt(R[i][k]),s=BigInt(R[j][l]);quartic+=3n*prod*(r*s+(B-r)*(B-s));if(prod>0n)positiveWalk+=prod;walks++;
  }
  let upperQuartic=3n*B**2n*positiveWalk;need(quartic<=upperQuartic,"quartic inequality");rows.push({id:W.modes[a].id,triangles,terms,walks,cubic:String(cubic),quartic:String(quartic),upperQuartic:String(upperQuartic)});
 }
 const base=4347525749574714773367495662280747417382535450880n+4363129905016370302137679359058597051177306312960n;
 const summarize=(ids,majorant)=>{const sel=rows.filter(r=>ids.includes(r.id));need(sel.length===ids.length&&new Set(ids).size===ids.length,"subset coverage");const sum=sel.reduce((s,r)=>s+BigInt(r.cubic)+BigInt(majorant?r.upperQuartic:r.quartic),0n),num=base+sum;need(num*10n**10n<301388355n*H,"fallback threshold");return {ids,numerator:String(num),denominator:String(H),outwardDecimal:"0.0301388355",marginNumerator:String(301388355n*H-num*10n**10n),triangles:sel.reduce((s,r)=>s+r.triangles,0),terms:sel.reduce((s,r)=>s+r.terms,0),walks:sel.reduce((s,r)=>s+r.walks,0)};};
 return {capacity,controls,rows,exact6:summarize(W.exact6,false),majorant8:summarize(W.majorant8,true),exact8:summarize(W.majorant8,false)};
}
if(typeof module!=='undefined')module.exports={exactSelected};
