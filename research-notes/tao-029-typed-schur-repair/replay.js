function replay(){
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
 const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]};
 const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]), sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]), add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), cmp=(x,y)=>{let t=x[0]*y[1]-y[0]*x[1];return t<0n?-1:t>0n?1:0}, pow=(x,n)=>F(x[0]**BigInt(n),x[1]**BigInt(n)), abs=x=>F(x[0]<0n?-x[0]:x[0],x[1]), str=x=>x.join("/"), half=F(1,2),one=F(1),zero=F(0);
 const assert=(b,m)=>{if(!b)throw Error(m)};
 function det(x,y,z){let D=x[1]*y[1]*z[1],X=x[0]*y[1]*z[1],Y=y[0]*x[1]*z[1],Z=z[0]*x[1]*y[1];return D**3n+2n*X*Y*Z-D*(X*X+Y*Y+Z*Z)}
 function det2(x,y,z){return sub(mul(sub(one,pow(x,2)),sub(one,pow(y,2))),pow(sub(z,mul(x,y)),2))}
 const result=[];
 for(const [label,M,P] of [[".995",F(135669,250000),F(67,133)],[".99",F(279993,500000),F(101,199)]]){
  const q=F(M[1],2n*M[0]),b=F(P[1],2n*P[0]),gap=sub(b,pow(q,2));
  assert(cmp(gap,zero)>0&&cmp(b,one)<0,"invalid multiplier");
  const cap=t=>t===0?one:t===1?M:P, factor=t=>t===0?one:t===1?q:b;
  const grid=t=>t===0?Array.from({length:31},(_,k)=>F(k-20,20)):Array.from({length:21},(_,k)=>mul(F(k-10,10),cap(t)));
  let gridTriples=0,admissible=0,detCrosschecks=0,capChecks=0,signControls=0;
  for(let mask=0;mask<8;mask++){
   let p=[mask&1,(mask>>1)&1,(mask>>2)&1],t=[p[0]+p[1],p[0]+p[2],p[1]+p[2]],gr=t.map(grid);
   for(let x of gr[0])for(let y of gr[1])for(let z of gr[2]){
    gridTriples++;let d=det(x,y,z);if(d<0n)continue;admissible++;
    let w=[x,y,z].map((v,i)=>mul(v,factor(t[i])));
    assert(det(...w)>=0n,"repaired Gram not PSD");
    for(let i=0;i<3;i++){assert(t[i]===0?cmp(w[i],half)<=0&&cmp(w[i],F(-1))>=0:cmp(abs(w[i]),half)<=0,"cap");capChecks++}
    if(admissible%97===0){assert(cmp(det2(x,y,z),zero)>=0&&cmp(det2(...w),zero)>=0,"independent det");detCrosschecks+=2}
    if(admissible%127===0){for(let signs of [[-1,-1,1],[-1,1,-1],[1,-1,-1]]){let v=w.map((a,i)=>mul(a,F(signs[i])));assert(det(...v)===det(...w)||cmp(det2(...v),det2(...w))===0,"sign");signControls++}}
   }
  }
  let max=zero,maxPair=zero,monomialChecks=0,uniformStrict=0,maxArg=[];
  const powerBound=sub(pow(M,2),F(1,4));
  for(let r=0;r<=12;r++)for(let s=0;s<=12-r;s++)for(let u=0;u<=12-r-s;u++){
    let v=sub(mul(pow(M,r),pow(P,s)),pow(half,r+s));assert(cmp(v,zero)>=0&&cmp(v,powerBound)<=0,"monomial bound");monomialChecks++;
    if(cmp(v,max)>0){max=v;maxArg=[r,s,u]}
    if(r===0&&cmp(v,maxPair)>0)maxPair=v;
    // Uniform q on all edges, U-U absolute cap 1, gives a weak but valid error bound.
    let old=mul(mul(pow(M,r),pow(P,s)),sub(one,pow(q,r+s+u)));
    assert(cmp(v,old)<=0,"type repair must dominate uniform scaling");
    if(cmp(v,old)<0)uniformStrict++;
  }
  assert(cmp(max,powerBound)===0,"max attained by pure mixed square");
  result.push({label,M:str(M),P:str(P),q:str(q),b:str(b),b_minus_q_squared:str(gap),gridTriples,admissible,capChecks,detCrosschecks,signControls,monomialChecks,uniformStrict,maxError:str(max),maxArg,maxPairError:str(maxPair),maxErrorDecimal:Number(max[0])/Number(max[1])});
 }
 // Direct actual point-index counting, not a formula-only check.
 let points=Array.from({length:43},(_,i)=>i<12?Math.floor(i/2):-1),counts={};
 for(let i=0;i<43;i++)for(let j=i+1;j<43;j++)for(let k=j+1;k<43;k++){
   let a=[points[i],points[j],points[k]],u=a.filter(x=>x<0).length,p=a.filter(x=>x>=0),same=new Set(p).size<p.length;
   let type=same?(u===1?"complete+U":"complete+P"):u===3?"UUU":u===2?"PUU":u===1?"PPU":"PPP";counts[type]=(counts[type]||0)+1;
 }
 assert(Object.values(counts).reduce((a,b)=>a+b,0)===12341,"triple total");
 assert(counts.UUU===4495&&counts.PUU===5580&&counts.PPU===1860&&counts.PPP===160&&counts["complete+U"]===186&&counts["complete+P"]===60,"count mismatch");
 // Wrong repair factors: keep q=1 when M>.5, and impossible b<q^2 for a large type mask.
 assert(cmp(mul(F(135669,250000),one),half)>0,"missing shrink control");
 assert(det(F(1,10),F(9,10),F(9,10))<0n,"indefinite multiplier control");
 // Rank warning: six D5 lines (integer reps) produce G rank <=5, offdiagonal abs <=1/2.
 const roots=[[1,1,0,0,0],[1,-1,0,0,0],[1,0,1,0,0],[1,0,-1,0,0],[1,0,0,1,0],[1,0,0,0,1]];
 let rootChecks=0;
 for(let i=0;i<6;i++)for(let j=0;j<6;j++){let z=roots[i].reduce((s,a,k)=>s+a*roots[j][k],0);assert(i===j?z===2:Math.abs(z)<=1,"rank warning root");rootChecks++}
 return {result,counts,negativeControls:2,rankWarningRootChecks:rootChecks};
}
console.log(JSON.stringify(replay(),null,2));
