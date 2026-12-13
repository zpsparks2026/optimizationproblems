function auditMajorants(data,needed,oldKeys){
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b];}return a;},lcm=(a,b)=>a/gcd(a,b)*b;
 const f=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}if(!d)throw Error("zero denominator");let z=gcd(n,d);return [n/z,d/z];};
 const rat=v=>{let s=String(v);if(s.includes("/")){let [a,b]=s.split("/");return f(a,b);}let neg=s.startsWith("-");if(neg)s=s.slice(1);let [a,b=""]=s.split(".");return f((neg?-1n:1n)*BigInt((a||"0")+b),10n**BigInt(b.length));};
 const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>f(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
 const req=(v,m)=>{if(!v)throw Error(m);},zero=f(0),one=f(1),two=f(2),e0=rat(".74"),e=rat(".7414");
 const C=Array.from({length:7},(_,n)=>{let a=[1n];for(let i=1;i<=n;i++)a.push(a[i-1]*BigInt(n-i+1)/BigInt(i));return a;});
 const determinant=M=>{if(M.length===1)return M[0][0];let x=zero;for(let j=0;j<M.length;j++){let a=mul(M[0][j],determinant(M.slice(1).map(r=>r.filter((_,k)=>k!==j))));x=j%2?sub(x,a):add(x,a);}return x;};
 let minors=0;
 function gate(M,strict){
   for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++)req(cmp(M[i][j],M[j][i])===0,"matrix symmetry");
   for(let mask=1;mask<(1<<M.length);mask++){let ids=Array.from({length:M.length},(_,i)=>i).filter(i=>(mask>>i)&1),det=determinant(ids.map(i=>ids.map(j=>M[i][j])));req(strict?det[0]>0n:det[0]>=0n,"principal minor");minors++;}
 }
 function matrixGates(g){
   let penalty=g.transfer?e0:e,delta=rat(g.delta),E=g.E.map(row=>row.map(rat)),R=g.R.map(row=>row.map(rat));
   req(cmp(delta,zero)>0&&cmp(delta,penalty)<0,"delta");
   gate(E,true);gate(R,true);
   const subtract=(M,d)=>M.map((row,i)=>row.map((v,j)=>i===j?sub(v,d[i]):v));
   gate(subtract(E,[f(-1),penalty,penalty]),false);gate(subtract(E,[sub(penalty,delta),zero,zero]),false);gate(subtract(R,[f(-1),penalty]),false);gate(subtract(R,[penalty,zero]),false);
 }
 function polynomial(row){
   const p=[rat(row[0]),zero,rat(row[1]),zero,rat(row[2]),zero,rat(row[3])];req(p[6][0]>=0n,"sixth coefficient");
   const pd=p.reduce((a,v)=>lcm(a,v[1]),1n);return {pd,coeff:p.map(v=>v[0]*(pd/v[1]))};
 }
 // Translate p(l+w*t) by Horner over integer-scaled affine polynomials.
 function shifted(P,l,w){
   let d=lcm(l[1],w[1]),a=l[0]*(d/l[1]),b=w[0]*(d/w[1]),p=[P.coeff[6]],dp=1n;
   for(let i=5;i>=0;i--){let q=Array(p.length+1).fill(0n);for(let j=0;j<p.length;j++){q[j]+=p[j]*a;q[j+1]+=p[j]*b;}dp*=d;q[0]+=P.coeff[i]*dp;p=q;}
   return {p,den:P.pd*dp};
 }
 function difference(P,l,w,capA,capB){
   let t=shifted(P,l,w),den=lcm(lcm(t.den,capA[1]),capB[1]),p=t.p.map(v=>v*(den/t.den));p[0]-=capA[0]*(den/capA[1]);p[1]-=capB[0]*(den/capB[1])-capA[0]*(den/capA[1]);return {p,den};
 }
 function bern(p){return C[6].map((_,i)=>{let z=0n;for(let j=0;j<=i;j++)z+=p[j]*C[i][j]*(60n/C[6][j]);return z;});}
 function segment(P,l,r,capA,capB,stats){
   let init=bern(difference(P,l,sub(r,l),capA,capB).p),stack=[[init,0]];
   while(stack.length){const [b,depth]=stack.pop();stats.max_depth=Math.max(stats.max_depth,depth);
     if(b.every(x=>x>=0n)){stats.bernstein_leaves++;continue;}
     req(b[0]>=0n&&b[6]>=0n&&depth<32,"majorant segment not certified");
     let rows=[b];for(let i=0;i<6;i++){let a=rows[i];rows.push(a.slice(1).map((x,j)=>x+a[j]));}
     let left=rows.map((r,i)=>r[0]*(1n<<BigInt(6-i))),right=rows.map((r,i)=>r[r.length-1]*(1n<<BigInt(6-i))).reverse();stack.push([left,depth+1],[right,depth+1]);
   }
 }
 function checkOne(g,k,stats){
   const P=polynomial(g.polys[k]),nodes=g.nodes.map(row=>row.slice(0,2).map(rat));
   req(nodes.length>1&&nodes[0][0][0]===0n,"node origin");for(let i=0;i<nodes.length-1;i++){let [l,a]=nodes[i],[r,b]=nodes[i+1];req(cmp(l,r)<0,"node order");segment(P,l,r,a,b,stats);stats.chords++;}
   const [s,cap]=nodes[nodes.length-1];let u=s,pass=false;
   for(let j=0;j<24;j++){const v=add(u,one),a=add(cap,mul(two,sub(u,s))),b=add(a,two);
     const t=difference(P,u,one,a,b);
     if(t.p.every(x=>x>=0n)){pass=true;stats.tails++;break;}
     segment(P,u,v,a,b,stats);stats.tail_segments++;u=v;
   }req(pass,"tail not certified");
 }

function select(data,needed,oldKeys){
 const want=new Set(oldKeys),seen=new Set(),report=[];
 req(want.size===oldKeys.length,"duplicate selected root");
 for(let id=0;id<data.length;id++){
  const g=data[id], pol=needed.filter(v=>v.startsWith(id+":"));
  const keep=g.nodes.map((_,j)=>j).filter(j=>want.has(g.parent_source+"/"+j+"/"+id));
  if(!pol.length){req(keep.length===0,"unused profile");continue;}
  req(g.parent_source!==8&&keep.length>=2&&keep[0]===0,"source/profile or origin");
  for(const j of keep){const key=g.parent_source+"/"+j+"/"+id;req(!seen.has(key),"duplicate root");seen.add(key);}
  g.nodes=keep.map(j=>g.nodes[j]);report.push({id,parent:g.parent_source,nodes:keep.length});
 }
 req(seen.size===want.size&&[...want].every(k=>seen.has(k)),"missing source root");
 return {selection:[...seen],report};
}
 let selected=select(data,needed,oldKeys);let records=[];
 for(let id=0;id<data.length;id++){let g=data[id],ks=needed.filter(v=>v.split(":")[0]===String(id)).map(v=>Number(v.split(":")[1]));if(!ks.length)continue;matrixGates(g);let stats={id,parent_source:g.parent_source,transfer:g.transfer,nodes:g.nodes.length,selected_polys:ks.length,chords:0,tails:0,tail_segments:0,bernstein_leaves:0,max_depth:0};for(const k of ks)checkOne(g,k,stats);records.push(stats);}
 let controls={};let g=JSON.parse(JSON.stringify(data[0]));g.nodes[0][1]="1000";try{checkOne(g,Number(needed.find(v=>v.startsWith("0:")).split(":")[1]),{chords:0,tails:0,tail_segments:0,bernstein_leaves:0,max_depth:0});controls.bad_node="unexpected pass";}catch(e){controls.bad_node=String(e);}
 g=JSON.parse(JSON.stringify(data[0]));g.E[0][0]="-1";try{matrixGates(g);controls.bad_matrix="unexpected pass";}catch(e){controls.bad_matrix=String(e);}
 req(!Object.values(controls).includes("unexpected pass"),"red control");
 const sum=k=>records.reduce((a,r)=>a+r[k],0);
 return {selection:selected,pass:true,profiles:records.length,polys:sum("selected_polys"),price_node_uses:sum("nodes"),chords:sum("chords"),tails:sum("tails"),tail_segments:sum("tail_segments"),bernstein_leaves:sum("bernstein_leaves"),max_depth:Math.max(...records.map(r=>r.max_depth)),matrix_gates:records.length*6,principal_minors:minors,controls,records};
}
export {auditMajorants};
