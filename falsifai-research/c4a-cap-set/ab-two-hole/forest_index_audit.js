'use strict';
function forestIndexAudit(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const delta=98312n;
 const params=(A,B,d)=>{
  assert(d>0n&&A>=0n&&B>=0n&&718n*A>=9n*B&&137n*B>=6n*A,"cone");
  const k=(718n*A-9n*B)/(delta*d),l=(137n*B-6n*A)/(delta*d),m=k*d,n=l*d;
  const ra=A-137n*m-9n*n,rb=B-6n*m-718n*n;
  assert(ra>=0n&&ra<146n*d&&rb>=0n&&rb<724n*d,"remainder");
  return {A,B,d,k,l,m,n,ra,rb};
 };
 const leaf=(p,type,t,h,j,marked)=>{
  const {m,n}=p;
  if(type==="a"){assert(t>=0n&&t<m&&h===0n&&j>=0n&&j<(marked?137n:6n),"a domain");return (marked?137n:6n)*t+j}
  assert(t>=0n&&t<n,"b domain");
  if(type==="c"){assert(h>=0n&&h<3n&&j>=0n&&j<(marked?3n:180n),"c domain");return (marked?137n*m+9n*t+3n*h:6n*m+718n*t+180n*h)+j}
  assert(type==="b"&&!marked&&h===0n&&j>=0n&&j<178n,"b root domain");return 6n*m+718n*t+540n+j;
 };
 const decode=(p,i,marked)=>{
  const {m,n,A,B}=p;assert(i>=0n&&i<(marked?A:B),"index domain");
  const width=marked?137n:6n,base=width*m;
  if(i<base)return ["a",i/width,0n,i%width];
  i-=base;const w=marked?9n:718n;
  if(i>=w*n)return ["unused",i-w*n,0n,0n];
  const t=i/w,r=i%w;
  if(marked)return ["c",t,r/3n,r%3n];
  if(r<540n)return ["c",t,r/180n,r%180n];
  return ["b",t,0n,r-540n];
 };
 const tag=(type,t,h=0n)=>`${type}:${t}:${h}`;
 const level=(p,type,t)=>type==="c"?0n:t%p.d+1n;
 const visit=(p,type,t,h=0n,mutant=false)=>{
  let ins=[];
  const add=(marked,j)=>ins.push([marked?"M":"O",leaf(p,type,t,h,j,marked)]);
  if(type==="a"){for(let j=0n;j<137n;j++)add(true,j);for(let j=0n;j<6n;j++)add(false,j)}
  if(type==="c"){for(let j=0n;j<3n;j++)add(true,j);for(let j=0n;j<180n;j++)add(false,j)}
  if(type==="b"){for(let j=0n;j<3n;j++)ins.push(["N",tag("c",t,j),0n]);for(let j=0n;j<178n;j++)ins.push(["O",leaf(p,type,t,0n,j,false)-(mutant?1n:0n)])}
  if(type!=="c"){if(t%p.d===0n)ins.push(["F",1n]);else ins.push(["N",tag(type,t-1n),level(p,type,t-1n)])}
  assert(ins.length===({a:144,b:182,c:183}[type]),"arity");
  for(const w of ins)if(w[0]==="N")assert(w[2]<level(p,type,t),"topology");
  return ins;
 };
 let scenarios=0,leaves=0,internalEdges=0,nodes=0,inverseChecks=0;
 const full=(p,mutant=false)=>{
  const used=new Set(),consumed=new Set(),all=new Set(),roots=new Set();let fixed=0n;
  const use=(type,t,h)=>{
   const id=tag(type,t,h);assert(!all.has(id),"duplicate node");all.add(id);
   if(type!=="c"&&t%p.d===p.d-1n)roots.add(id);
   for(const w of visit(p,type,t,h,mutant)){
    if(w[0]==="F"){fixed++;continue}
    if(w[0]==="N"){assert(!consumed.has(w[1]),"duplicate internal wire");consumed.add(w[1]);continue}
    const k=`${w[0]}:${w[1]}`;assert(!used.has(k),"overlap");used.add(k);
    const a=decode(p,w[1],w[0]==="M");assert(tag(a[0],a[1],a[2])===id,"wrong inverse owner");assert(leaf(p,...a,w[0]==="M")===w[1],"inverse index");
   }
  };
  for(let t=0n;t<p.m;t++)use("a",t,0n);
  for(let t=0n;t<p.n;t++){for(let h=0n;h<3n;h++)use("c",t,h);use("b",t,0n)}
  assert(BigInt(all.size)===p.m+4n*p.n,"node count");
  assert(BigInt(roots.size)===p.k+p.l&&fixed===p.k+p.l,"root/fixed count");
  for(const id of all)assert(consumed.has(id)!==roots.has(id),"root/child partition");
  for(const id of consumed)assert(all.has(id),"missing child");
  assert(BigInt(used.size)===p.A+p.B-p.ra-p.rb,"leaf count");
  for(const marked of [true,false])for(let i=0n;i<(marked?p.A:p.B);i++){
   const a=decode(p,i,marked),k=`${marked?"M":"O"}:${i}`;
   assert(used.has(k)===(a[0]!=="unused"),"leaf coverage");
  }
  if(!mutant){scenarios++;leaves+=used.size;internalEdges+=consumed.size;nodes+=all.size;inverseChecks+=used.size}
 };
 for(let d=1n;d<=4n;d++)for(let k=0n;k<=3n;k++)for(let l=0n;l<=3n;l++){
  full(params(137n*k*d+9n*l*d,6n*k*d+718n*l*d,d));
  if(k+l>0n)full(params(137n*k*d+9n*l*d+1n,6n*k*d+718n*l*d+1n,d));
 }
 let giantChecks=0;
 for(const d of [2048n,4096n,131072n,10n**17n]) {
  const p=params(137n*123456789n*d+9n*987654321n*d+146n*(d-1n),6n*123456789n*d+718n*987654321n*d+724n*(d-1n),d);
  for(const marked of [true,false]){
   const base=(marked?137n:6n)*p.m,w=marked?9n:718n,lim=base+w*p.n,end=marked?p.A:p.B;
   const indices=new Set([0n,1n,base-1n,base,base+1n,lim-1n,lim,end-1n,base+w*(p.n/2n),base+w*(p.n/2n)+w-1n]);
   for(const i of indices)if(i>=0n&&i<end){const a=decode(p,i,marked);if(a[0]!=="unused"){assert(leaf(p,...a,marked)===i,"giant inverse");giantChecks++}else assert(i>=lim,"giant unused")}
  }
  for(const t of [0n,d-1n,d,p.m-1n])if(t>=0n&&t<p.m){visit(p,"a",t);giantChecks++}
  for(const t of [0n,d-1n,d,p.n-1n])if(t>=0n&&t<p.n){visit(p,"b",t);for(let h=0n;h<3n;h++)visit(p,"c",t,h);giantChecks+=4}
 }
 let controls=0;try{full(params(9n,718n,1n),true)}catch(e){assert(String(e).includes("overlap")||String(e).includes("wrong inverse owner"),"control cause");controls++}
 try{params(0n,1n,1n)}catch(e){assert(String(e).includes("cone"),"cone control");controls++}
 assert(controls===2,"negative controls");
 return {scenarios,leaves,nodes,internalEdges,inverseChecks,giantChecks,controls,arities:[144,182,183],status:"PASS",scope:"Exact actual-arity wiring and index implementation checks; universal proof is by quotient/remainder; not a cap witness or native receipt."}
}
console.log(JSON.stringify(forestIndexAudit(),null,2));
