"use strict";
console.log(JSON.stringify((function replay(){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
 const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]};
 const add=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0};
 const sq=a=>mul(a,a),sum=a=>a.reduce(add,F(0)),dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),mv=(M,v)=>M.map(row=>dot(row,v)),quad=(M,v,w=v)=>dot(v,mv(M,w)),num=a=>Number(a[0])/Number(a[1]),str=a=>a[0]+"/"+a[1],minimum=a=>a.reduce((x,y)=>cmp(x,y)<0?x:y),maximum=a=>a.reduce((x,y)=>cmp(x,y)>0?x:y);
 const inv=M=>{let n=M.length,B=M.map((row,i)=>[...row,...Array.from({length:n},(_,j)=>F(i===j?1:0))]);for(let i=0;i<n;i++){let j=B.findIndex((r,j)=>j>=i&&r[i][0]!==0n);if(j<0)throw Error("singular");[B[i],B[j]]=[B[j],B[i]];let p=B[i][i];B[i]=B[i].map(x=>div(x,p));for(let k=0;k<n;k++)if(k!==i){let a=B[k][i];B[k]=B[k].map((x,l)=>sub(x,mul(a,B[i][l])))}}return B.map(r=>r.slice(n))};
 const check=(c,m)=>{if(!c)throw Error(m)};
 const f=t=>sub(sq(sq(t)),div(sq(t),F(4))),g=t=>neg(f(t));
 const k=[71,806,2797,-4270,-830],q=k.map(k=>[F(1000000-k*k,1000000+k*k),F(2000*k,1000000+k*k)]),ridge=F(15,1000),G=q.map((u,i)=>q.map((v,j)=>add(mul(F(985,1000),dot(u,v)),i===j?ridge:F(0))));
 q.forEach(u=>check(cmp(dot(u,u),F(1))===0,"unit"));let caps=0;for(let i=0;i<5;i++)for(let j=0;j<i;j++){check(cmp(G[i][j],F(1,2))<=0,"residual cap");caps++}
 const A=inv(G);for(let i=0;i<5;i++)for(let j=0;j<5;j++)check(cmp(sum(G[i].map((x,k)=>mul(x,A[k][j]))),F(i===j?1:0))===0,"inverse");
 let E=F(-5,2);for(let i=0;i<5;i++)for(let j=0;j<i;j++)E=add(E,mul(F(2),f(G[i][j])));
 const delta=F(3,1000),a=F(113,1000),b=F(13,1000),h=F(1,2),l=sub(h,b);
 check(cmp(g(a),delta)>0&&cmp(g(l),delta)>0,"energy endpoints");check(cmp(E,F(13,200))<0&&cmp(E,F(0))>0,"energy");
 const zeroUpper=div(delta,mul(ridge,sub(F(1,4),sq(a))));check(cmp(zeroUpper,F(1))<0,"zero class");
 // Numerical center generation only. Exact tangent is checked for each rejected box.
 const An=A.map(r=>r.map(num)),survive=[],rejected=[],controls=[];
 for(let c=0;c<243;c++){let n=c,t=[];for(let j=0;j<5;j++){t.push(n%3-1);n=Math.floor(n/3)}if(t.find(x=>x!==0)!==1)continue;
  let bounds=t.map(s=>s===0?[neg(a),a]:s===1?[l,h]:[neg(h),neg(l)]),bn=bounds.map(r=>r.map(num));
  let y=t.map(s=>s/2);
  for(let sweep=0;sweep<1000;sweep++)for(let j=0;j<5;j++){let v=0;for(let m=0;m<5;m++)if(m!==j)v+=An[j][m]*y[m];y[j]=Math.max(bn[j][0],Math.min(bn[j][1],-v/An[j][j]))}
  const z=y.map((v,i)=>{let w=F(Math.round(v*1000000),1000000);return cmp(w,bounds[i][0])<0?bounds[i][0]:cmp(w,bounds[i][1])>0?bounds[i][1]:w}),Az=mv(A,z),qz=dot(z,Az);
  const tangent=add(qz,mul(F(2),sum(Az.map((v,i)=>mul(v,sub(v[0]>=0n?bounds[i][0]:bounds[i][1],z[i]))))));
  if(cmp(tangent,F(1))>0){rejected.push({pattern:t,center:z.map(str),lower:str(tangent),approx:num(tangent)})}
  else {check(cmp(qz,F(1))<0,"survivor actual below unit");check(cmp(quad(A,t.map(s=>F(s,2))),F(1))>0,"survivor actual above unit");survive.push({pattern:t,center:z.map(str),lower:str(tangent),qz:str(qz)})}
 }
 check(rejected.length===119&&survive.length===2,"classification");
 const expected=["0,1,1,0,-1","1,0,-1,-1,0"];check(survive.every(s=>expected.includes(s.pattern.join(","))),"survivor patterns");
 let pairs=0,packing=[];for(let s of survive){let t=s.pattern,I=t.map((x,i)=>x?i:-1).filter(i=>i>=0);check(I.length===3,"three anchors");let H=inv(I.map(i=>I.map(j=>G[i][j]))),verts=Array.from({length:8},(_,m)=>I.map((i,j)=>mul(F(t[i]),(m>>j)&1?h:l)));
  let L=F(999),D=F(0);for(let v of verts)for(let w of verts){let d=v.map((x,i)=>sub(x,w[i])),p=quad(H,v,w),ds=quad(H,d);L=minimum([L,p]);D=maximum([D,ds]);pairs++}
  check(cmp(L,F(9,20))>0&&cmp(D,F(31,1000))<0,"strict projection margins");check(cmp(sub(F(1),D),mul(F(7,5),sub(F(1),L)))>0,"angle separation");packing.push({pattern:t,minBilinear:str(L),maxDifferenceSq:str(D),minApprox:num(L),maxApprox:num(D)})
 }
 check(cmp(sub(F(1),F(31,1000)),mul(F(7,5),sub(F(1),F(9,20))))>0,"uniform angle margin");
 check(cmp(mul(F(10,3),mul(F(10),delta)),F(13,200))>0,"total budget contradiction");
 // Negative controls: zero bound cannot accept enlarged threshold; bad endpoint and extra rejected classes fail.
 check(cmp(div(F(4,1000),mul(ridge,sub(F(1,4),sq(F(132,1000))))),F(1))>0,"wider zero negative");
 check(cmp(g(F(1,10)),delta)<0,"too small zero endpoint");
 check(survive.every(s=>{let t=s.pattern, z=s.center.map(x=>F(...x.split("/")));return cmp(quad(A,z),F(1))<0&&cmp(quad(A,t.map(x=>F(x,2))),F(1))>0}),"false all classes rejected");
 // Known D5 construction (scaled integer roots, max raw dot 1).
 let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let u of [-1,1])for(let v of [-1,1]){let r=[0,0,0,0,0];r[i]=u;r[j]=v;roots.push(r)}
 let rootChecks=0;for(let i=0;i<roots.length;i++)for(let j=0;j<i;j++){check(roots[i].reduce((s,x,k)=>s+x*roots[j][k],0)<=1,"D5 cap");rootChecks++}
 return {witness:k,ridge:str(ridge),E:str(E),Eapprox:num(E),zeroUpper:str(zeroUpper),zeroUpperApprox:num(zeroUpper),rejectedCount:rejected.length,minimumRejectedLower:Math.min(...rejected.map(x=>x.approx)),rejected,survive,packing,pairChecks:pairs,caps,rootChecks,negativeControls:3,energyGap:"7/200"};
})(), null, 2));
