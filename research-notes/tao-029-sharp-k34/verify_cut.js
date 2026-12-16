function verifyCut(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const C=(n,k)=>{let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return n<k?0:x};
 const v=c=>C(c,2)-c;
 let degreeChecks=0,polyChecks=0;
 for(let d=0;d<=42;d++){
  const P=d*(d-3)*(4*d-13); // numerator, denominator 6
  if(d<=3){for(let c=0;c<=d;c++){assert(v(c)<=0&&P>=0,"small d");degreeChecks++}continue}
  let l,b,z;
  if(d<=7){l=2;b=0;z=1}else if(d===8){l=3;b=5;z=4}else if(d<=19){l=1;b=21;z=4}else{l=0;b=v(d);z=1}
  for(let c=0;c<=d;c++){assert(z*v(c)<=l*C(c,4)+b,"affine majorant");degreeChecks++}
  assert(6*(l*C(d,4)+b*(42-d))<=z*P,"cubic envelope");degreeChecks++;
 }
 for(let c=0;c<=42;c++)for(let k=2;k<=10;k++){const q=6*C(c,3)+k*(k-1)*c-4*(k-1)*C(c,2);assert(q===c*(c-k)*(c-k-1)&&q>=0,"integer polynomial");polyChecks++}
 const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],index=(i,j)=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
 const perm=(xs)=>xs.length===0?[[]]:xs.flatMap((x,i)=>perm(xs.filter((_,j)=>i!==j)).map(a=>[x,...a]));
 const P=perm([0,1,2,3]).map(p=>pairs.map(([i,j])=>index(p[i],p[j])));
 function counts(f){let A=Array.from({length:4},()=>Array(4).fill(0));pairs.forEach(([i,j],k)=>A[i][j]=A[j][i]=f[k]);const d=A.map(a=>a.reduce((s,t)=>s+t,0));const e=f.reduce((s,t)=>s+t,0),w=d.reduce((s,t)=>s+C(t,2),0),s=d.reduce((s,t)=>s+C(t,3),0),q2=pairs.reduce((s,[i,j])=>s+C(A[i].reduce((s,x,k)=>s+x*A[j][k],0),2),0);assert(q2%2===0,"cycles");return [e,w,s,q2/2]}
 function rows(f){const [e,w,s,q]=counts(f);return Array.from({length:9},(_,i)=>{const k=i+2;return 40*(6*s-8*(k-1)*q)+k*(k-1)*w}).concat([36*e-287*w+19680*(s-q)])}
 const canon=new Set();let labelled=0;
 for(let j=0;j<46656;j++){let n=j,f=Array.from({length:6},()=>{const x=n%6;n=Math.floor(n/6);return x});let bad=false;
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++)if(f[index(a,b)]&&f[index(a,c)]&&f[index(b,c)])bad=true;
 if(bad)continue;labelled++;canon.add(P.map(p=>p.map(k=>f[k]).join("")).sort()[0])}
 assert(labelled===4281&&canon.size===266,"category coverage");let permutationChecks=0;
 const table=[...canon].sort().map(s=>{const cat=s.split("").map(Number),r=[];for(let h=1;h<=5;h++){const f=cat.map(x=>+(x>=h)),w=rows(f);for(const p of P){const y=rows(p.map(k=>f[k]));assert(y.every((x,i)=>x===w[i]),"invariance");permutationChecks+=w.length}r.push(...w)}return {category:cat,rows:r}});
 assert(3*(30+16)-8*18===-6&&12*16+18*12-7*30-12*18===-18,"negative control");
 return {degreeChecks,polyChecks,labelled,canonical:canon.size,rowCount:50,rowValues:canon.size*50,permutationChecks,countermodel:{familyA:-6,familyB:-18},table};
}
console.log(JSON.stringify(verifyCut(),null,2));
