"use strict";
console.log(JSON.stringify((function replay(){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
 const F=(n,d=1)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]};
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0};
 const sq=a=>mul(a,a),sum=a=>a.reduce(add,F(0)),dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),mv=(M,v)=>M.map(row=>dot(row,v)),quad=(M,v,w=v)=>dot(v,mv(M,w)),num=a=>Number(a[0])/Number(a[1]),str=a=>a[0]+"/"+a[1],min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b;
 const inv=M=>{let n=M.length,B=M.map((row,i)=>[...row,...Array.from({length:n},(_,j)=>F(i===j?1:0))]);for(let i=0;i<n;i++){let j=B.findIndex((r,j)=>j>=i&&r[i][0]!==0n);if(j<0)throw Error("singular");[B[i],B[j]]=[B[j],B[i]];let p=B[i][i];B[i]=B[i].map(x=>div(x,p));for(let k=0;k<n;k++)if(k!==i){let a=B[k][i];B[k]=B[k].map((x,l)=>sub(x,mul(a,B[i][l])))}}return B.map(r=>r.slice(n))};
 const check=(c,m)=>{if(!c)throw Error(m)}, f=t=>sub(sq(sq(t)),div(sq(t),F(4))),g=t=>neg(f(t));
 const k=[71,806,2797,-4270,-830],q=k.map(k=>[F(1000000-k*k,1000000+k*k),F(2000*k,1000000+k*k)]),r=F(12,1000),eps=F(1,10000000),h=F(1,2);
 const G=q.map((u,i)=>q.map((v,j)=>add(mul(sub(F(1),r),dot(u,v)),i===j?r:F(0))));
 q.forEach(u=>check(cmp(dot(u,u),F(1))===0,"unit"));
 const A=inv(G),An=A.map(row=>row.map(num));let E=F(-5,2),caps=0;
 for(let i=0;i<5;i++)for(let j=0;j<5;j++){check(cmp(sum(G[i].map((x,k)=>mul(x,A[k][j]))),F(i===j?1:0))===0,"inverse");if(j<i){check(cmp(add(G[i][j],eps),h)<0,"residual cap");E=add(E,mul(F(2),f(G[i][j])));caps++}}
 const eta=n=>div(mul(F(n),eps),mul(r,sub(r,mul(F(n),eps)))),err=mul(F(15,4),eta(4)),energyErr=mul(F(70),eps);
 const configs=[[F(1,1000),F(64,1000),F(495,1000),3],[F(2,1000),F(91,1000),F(491,1000),6],[F(28,10000),F(109,1000),F(488,1000),8]];
 let prev=F(0),total=F(0),records=[],checked=0,pairs=0;
 for(let [d,a,l,expectedCap] of configs){
  check(cmp(g(a),d)>0&&cmp(g(l),d)>0,"energy endpoints");
  const zero=div(d,mul(sub(r,mul(F(4),eps)),sub(F(1,4),sq(a))));check(cmp(zero,F(1))<0,"zero class");
  let surviving=[],rejected=[],minRejected=F(99999);
  for(let c=0;c<243;c++){let n=c,t=[];for(let j=0;j<5;j++){t.push(n%3-1);n=Math.floor(n/3)}if(t.find(x=>x!==0)!==1)continue;
   let bounds=t.map(s=>s===0?[neg(a),a]:s===1?[l,h]:[neg(h),neg(l)]),bn=bounds.map(row=>row.map(num)),y=t.map(s=>s/2);
   for(let sweep=0;sweep<1000;sweep++)for(let j=0;j<5;j++){let v=0;for(let m=0;m<5;m++)if(m!==j)v+=An[j][m]*y[m];y[j]=Math.max(bn[j][0],Math.min(bn[j][1],-v/An[j][j]))}
   const z=y.map((v,i)=>max(bounds[i][0],min(bounds[i][1],F(Math.round(v*1000000),1000000)))),Az=mv(A,z),qz=dot(z,Az),tangent=add(qz,mul(F(2),sum(Az.map((v,i)=>mul(v,sub(v[0]>=0n?bounds[i][0]:bounds[i][1],z[i]))))));
   checked++;
   if(cmp(sub(tangent,err),F(1))>0){rejected.push({pattern:t,center:z.map(str),lower:str(tangent)});minRejected=min(minRejected,tangent)}
   else {surviving.push({pattern:t,center:z.map(str),qz:str(qz)});check(cmp(qz,F(1))<0,"unresolved tangent; actual below-unit control");check(cmp(quad(A,t.map(s=>F(s,2))),F(1))>0,"survivor above-unit control")}
  }
  let capacity=0;
  for(let s of surviving){let t=s.pattern,I=t.map((v,i)=>v?i:-1).filter(i=>i>=0);check(I.length===3,"three anchors");let H=inv(I.map(i=>I.map(j=>G[i][j]))),verts=Array.from({length:8},(_,m)=>I.map((i,j)=>mul(F(t[i]),(m>>j)&1?h:l)));let L=F(999),D=F(0);
   for(let v of verts)for(let w of verts){let dv=v.map((x,i)=>sub(x,w[i]));L=min(L,quad(H,v,w));D=max(D,quad(H,dv));pairs++}
   let Llo=sub(L,mul(F(3,4),eta(2))),Dhi=add(D,mul(mul(F(3),sq(sub(h,l))),eta(2)));
   check(cmp(Llo,F(0))>0&&cmp(Llo,F(1))<0&&cmp(Dhi,F(1))<0,"projection range");
   let cap=cmp(sub(F(1),Dhi),mul(F(2),sub(F(1),Llo)))>0?3:4;
   check(cmp(sub(F(1),Dhi),mul(cap===3?F(2):F(7,5),sub(F(1),Llo)))>0,"angle packing");
   capacity+=cap;Object.assign(s,{cap,Llo:str(Llo),Dhi:str(Dhi),LloApprox:num(Llo),DhiApprox:num(Dhi)});
  }
  check(capacity===expectedCap,"capacity");
  const standalone=mul(F(10,3),mul(d,F(18-capacity)));check(cmp(standalone,sub(E,energyErr))<0,"single threshold negative control");
  total=add(total,mul(sub(d,prev),F(18-capacity)));prev=d;
  records.push({delta:str(d),a:str(a),l:str(l),zeroUpper:num(zero),capacity,rejectedCount:rejected.length,minRejectedApprox:num(minRejected),singleBound:num(standalone),surviving,rejected});
 }
 const bound=mul(F(10,3),total),gap=sub(bound,add(E,energyErr));check(cmp(total,F(7,200))===0,"integrated energy");check(cmp(gap,F(9,1000))>0,"strict robust gap");
 // Prior 0.003 zero box actually cannot be ruled out: eigenvalue r with multiplicity >=3, so g-energy <=r/4=0.003.
 check(cmp(div(r,F(4)),F(3,1000))===0&&cmp(r,sq(F(113,1000)))<0,"old zero cell actual obstruction");
 // D5 scaled integer roots
 let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let u of [-1,1])for(let v of [-1,1]){let z=[0,0,0,0,0];z[i]=u;z[j]=v;roots.push(z)}
 let rootChecks=0;for(let i=0;i<roots.length;i++)for(let j=0;j<i;j++){check(roots[i].reduce((s,x,k)=>s+x*roots[j][k],0)<=1,"D5");rootChecks++}
 return {k,ridge:str(r),eps:str(eps),E:str(E),Eapprox:num(E),upperEnergyApprox:num(add(E,energyErr)),thresholds:records,checked,pairs,caps,rootChecks,total:str(total),bound:str(bound),gap:str(gap),gapApprox:num(gap),negativeControls:4};
})(),null,2));
