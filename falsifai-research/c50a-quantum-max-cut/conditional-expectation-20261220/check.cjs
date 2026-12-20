function diagnostic(){
  const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
  const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return[n/g,d/g]};
  const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{const v=a[0]*b[1]-b[0]*a[1];return v<0n?-1:v>0n?1:0},min=(a,b)=>cmp(a,b)<=0?a:b,max=(a,b)=>cmp(a,b)>=0?a:b,sq=a=>mul(a,a),sum=a=>a.reduce(add,Q(0)),str=a=>a[0]+"/"+a[1];
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  const e=Q(1,100000000),tau=Q(1,100000),delta=Q(1,1000000),one=Q(1),zero=Q(0),kappa=Q(7,10);
  const budget={cutoff:mul(Q(2),sq(tau)),gram:mul(Q(3,5),e),opt:e,selection:mul(Q(9,100),e),compile:mul(Q(2,5),e)};
  const total=sum(Object.values(budget)),reserve=sub(div(delta,Q(2)),total);
  assert(cmp(total,mul(Q(3),e))<0,"global loss");
  assert(cmp(reserve,Q(47,100000000))>0,"reserve");
  let budgetChecks=0;
  for(const n of [...Array.from({length:1000},(_,i)=>BigInt(i+1)),10n**6n,10n**12n]){
    const eta=div(e,Q(100n*n)),B=div(Q(100),eta),h=min(div(mul(eta,tau),Q(10000)),div(eta,mul(Q(1000),B))),zeta=div(mul(eta,tau),mul(Q(10000),add(B,one))),a=div(eta,mul(Q(1000),B)),xi=div(mul(e,tau),Q(100n*n));
    const mass=add(mul(B,h),mul(mul(Q(2),B),a));
    const factor=mul(div(Q(15),tau),mul(Q(24),add(mul(Q(2),h),mul(B,zeta))));
    const quad=sum([div(Q(12),sq(B)),mul(Q(12),mass),factor,div(eta,Q(4))]);
    const choose=sum([mul(div(Q(60),tau),h),div(Q(2),sq(B)),mul(Q(2),eta)]);
    assert(cmp(mass,mul(Q(3,1000),eta))<=0,"quadrature mass");
    assert(cmp(quad,div(eta,Q(2)))<0,"quadrature budget");
    assert(cmp(choose,mul(Q(3),eta))<0,"choice budget");
    assert(cmp(mul(Q(n),xi),one)<0,"rational gram row norm");
    assert(cmp(mul(Q(3n*n),choose),mul(Q(9,100),e))<0,"all choices");
    budgetChecks+=5;
  }
  const vadd=(a,b)=>a.map((x,i)=>add(x,b[i])),vsub=(a,b)=>a.map((x,i)=>sub(x,b[i])),vscale=(c,a)=>a.map(x=>mul(c,x)),norm2=a=>sum(a.map(sq)),cross=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
  const directions=[[Q(1),Q(0)],[Q(-1),Q(0)],[Q(0),Q(1)],[Q(0),Q(-1)],[Q(3,5),Q(4,5)],[Q(-3,5),Q(4,5)],[Q(5,13),Q(-12,13)]];
  const slopes=[[Q(0),Q(1)],[Q(3,4),Q(5,4)],[Q(-3,4),Q(5,4)],[Q(5,12),Q(13,12)],[Q(-5,12),Q(13,12)]];
  const points=[];
  for(const rFactor of [Q(1,100),Q(1,4),Q(1,2),one,Q(2),Q(4)]){
    const r=mul(tau,rFactor),chi=min(one,rFactor);
    for(const [dx,dy] of directions)for(const [s,c] of slopes){
      const g=[mul(r,dx),mul(r,dy),div(mul(r,s),kappa)],u=[div(dx,c),div(dy,c),div(s,c)],phi=[neg(dy),dx,zero],theta=cross(phi,u);
      assert(cmp(norm2(u),one)===0&&cmp(norm2(phi),one)===0&&cmp(norm2(theta),one)===0,"frame norm");
      points.push({g,chi,frame:[vscale(chi,u),vscale(chi,phi),vscale(chi,theta),vscale(chi,vadd(theta,phi)),vscale(chi,vsub(phi,theta))]});
    }
  }
  for(const z of [zero,tau,neg(tau)])points.push({g:[zero,zero,z],chi:zero,frame:Array.from({length:5},()=>[zero,zero,zero])});
  let frameChecks=0;
  for(let i=0;i<points.length;i++)for(let j=0;j<=i;j++){
    const a=points[i],b=points[j],dist=norm2(vsub(a.g,b.g)),limit=mul(div(Q(49),sq(tau)),dist);
    assert(cmp(sq(sub(a.chi,b.chi)),div(dist,sq(tau)))<=0,"cutoff Lipschitz");frameChecks++;
    for(let k=0;k<5;k++){let d=norm2(vsub(a.frame[k],b.frame[k]));if(k>=3)d=div(d,Q(2));assert(cmp(d,limit)<=0,"scaled frame Lipschitz");frameChecks++}
  }
  let selectChecks=0;
  const error=Q(1,8);
  for(let a=0;a<=16;a++)for(let b=0;b<=16;b++)for(const da of [-1,0,1])for(const db of [-1,0,1]){
    const A=Q(a,8),B=Q(b,8),qa=add(A,mul(Q(da),error)),qb=add(B,mul(Q(db),error)),picked=cmp(qa,qb)>=0?A:B;
    assert(cmp(picked,sub(max(A,B),mul(Q(2),error)))>=0,"selection loss");selectChecks++;
  }
  const noCutoffViolation=cmp(Q(4),mul(div(Q(49),sq(tau)),sq(div(tau,Q(50)))))>0;
  const lostTie=cmp(Q(0),sub(Q(1,4),error))<0;
  const actualTie=cmp(add(Q(0),error),sub(Q(1,4),error))===0;
  assert(noCutoffViolation&&lostTie&&actualTie,"negative controls");
  return {status:"PASS",budgetChecks,framePoints:points.length,frameChecks,selectionChecks:selectChecks,negativeControls:2,loss:str(total),remainingNormalizedEnergySlack:str(reserve),conservativeSlack:"47/100000000",scope:"author-side exact rational diagnostics; not a full quadrature implementation, independent review, Lean or native validation"};
}
console.log(JSON.stringify(diagnostic(),null,2));
