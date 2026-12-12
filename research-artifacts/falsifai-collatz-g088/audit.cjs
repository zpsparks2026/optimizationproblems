function audit(){
 const abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 const check=(ok,msg)=>{if(!ok)throw Error(msg)};
 const mod2=x=>Number((x%2n+2n)%2n);
 const counts={clocks:0,masks:0,physicalMasks:0,nonphysicalMasks:0,shiftCases:0,commutation:0,parityDecode:0,exactForcing:0,positivePhysical:0,positiveInvalidValuation:0,positiveGapCases:0,zeroRunStarts:0,zeroRunEdges:0,homogeneousDivisibility:0,randomPositiveSignals:0,randomAccepted:0,randomRejected:0,integerSignalRationalInverse:0,positiveStrictSecond:0};
 let invalidValuation=null, relaxedCounter=null, rationalIntegerSignal=null, rationalUnscaledFailure=null;
 function clock(m,k){
  const s=2*m-k,rho=Array.from({length:m},(_,j)=>(j+s)%m),d=rho.map((r,j)=>(k+r-j)/m);
  return {m,k,s,rho,d,D:2n**BigInt(k)-3n**BigInt(m)};
 }
 function V(x,l){let m=x.length;return x.map((_,j)=>(j<l?2n:1n)*x[(j-l+m)%m])}
 const minus=(x,y)=>x.map((v,i)=>v-y[i]);
 const delta=(x,l)=>minus(V(x,l),x), second=(x,l)=>delta(delta(x,l),l);
 const A=(x,c)=>x.map((v,j)=>(2n**BigInt(c.d[j]))*x[c.rho[j]]-3n*v);
 function inverse(x,l){let m=x.length,z=x.slice(),sum=x.slice();for(let q=1;q<m;q++){z=V(z,l);sum=sum.map((v,j)=>v+z[j])}return [sum,2n**BigInt(l)-1n]}
 function reduce(x,D){let g=D;for(const v of x)g=gcd(g,v);return [x.map(v=>v/g),D/g]}
 function construct(c,e){
  const f=e.map(v=>1n+BigInt(v));let P=0n,K=0,j=0;
  for(let t=0;t<c.m;t++){P=P*3n+(2n**BigInt(K))*f[j];K+=c.d[j];j=c.rho[j]}
  check(K===c.k&&j===0,"clock");
  let y=Array(c.m);y[0]=P;j=0;
  for(let t=0;t<c.m;t++){let q=3n*y[j]+c.D*f[j],div=2n**BigInt(c.d[j]);check(q%div===0n,"scaled recurrence");let n=c.rho[j];if(n===0)check(q/div===P,"cycle");else y[n]=q/div;j=n}
  return reduce(y,c.D);
 }
 function decode(h,c,l,D){
  let p=[];for(let j=0;j<c.m;j++)p.push((mod2(h[j])+(j>=2*l?p[j-2*l]:0))%2);
  let e=p.map(v=>1-v),f=e.map(v=>1n+BigInt(v));
  let E=A(h,c),F=second(f,l),force=E.every((v,j)=>v===D*F[j]);
  let vals=e.map((v,j)=>c.d[j]+e[c.rho[j]]-v),physical=vals.every(v=>v>=1);
  return {p,e,f,force,physical,vals};
 }
 function direct(y,D,c,e){
  if(y.some(v=>v<=0n))return false;
  let x=[];
  for(let j=0;j<c.m;j++){let p=2n**BigInt(e[j]);if(y[j]%p||mod2(y[j]/p)!==1)return false;x.push(y[j]/p)}
  return x.every((v,j)=>{let w=c.d[j]+e[c.rho[j]]-e[j];return w>=1&&2n**BigInt(w)*x[c.rho[j]]===3n*v+D});
 }
 for(let m=2;m<=11;m++)for(let k=m+1;k<2*m;k++){
  let c=clock(m,k);if(c.D<=0n||gcd(BigInt(m),BigInt(c.s))!==1n)continue;counts.clocks++;
  let cap=1<<m;
  for(let mask=0;mask<cap;mask++){
   let e=Array.from({length:m},(_,j)=>(mask>>j)&1);counts.masks++;
   let [y,D]=construct(c,e),f=e.map(v=>1n+BigInt(v));
   let physical=e.every((v,j)=>c.d[j]+e[c.rho[j]]-v>=1);
   counts[physical?"physicalMasks":"nonphysicalMasks"]++;
   check(direct(y,D,c,e)===physical,"direct valuation equivalence");
   for(let l=1;l<m;l++){
    counts.shiftCases++;let g=delta(y,l),h=delta(g,l);
    check(A(V(y,l),c).every((v,j)=>v===V(A(y,c),l)[j]),"commute");counts.commutation+=m;
    let dc=decode(h,c,l,D);check(dc.e.every((v,j)=>v===e[j]),"parity decode");counts.parityDecode+=m;
    check(dc.force&&dc.physical===physical,"binary/physical guard");counts.exactForcing+=m;
    if(h.every(v=>v>0n)){
     if(physical)counts.positivePhysical++;else{counts.positiveInvalidValuation++;if(!invalidValuation)invalidValuation={m,k,l,mask,y:y.map(String),D:String(D),h:h.map(String),e,vals:dc.vals}}
     if(h.every((v,j)=>j===0||h[j-1]>v))counts.positiveStrictSecond++;
     if(physical&&!rationalIntegerSignal&&h.every(v=>v%D===0n)&&D>1n){rationalIntegerSignal={m,k,l,mask,D:String(D),h:h.map(v=>String(v/D)),y:y.map(String)};counts.integerSignalRationalInverse++}
    }
    if(g.every(v=>v>0n)){
     counts.positiveGapCases++;let [G,dd]=reduce(g,D),E=delta(f,l);check(E.some(v=>v!==0n),"positive gap zero forcing all");
     for(let j=0;j<m;j++)if(E[j]===0n){counts.zeroRunStarts++;let t=j,K=0,n=0;while(E[t]===0n){K+=c.d[t];n++;t=c.rho[t];check(n<m,"zero entire orbit")}
      counts.zeroRunEdges+=n;check(G[t]%3n**BigInt(n)===0n&&G[j]%2n**BigInt(K)===0n,"zero run divisibility");counts.homogeneousDivisibility+=2;
      if(!rationalUnscaledFailure&&dd>1n&&g[t]<D*3n**BigInt(n))rationalUnscaledFailure={m,k,l,mask,j,n,denom:String(dd),endNumerator:String(G[t]),threePower:String(3n**BigInt(n))};
     }
    }
   }
  }
 }
 // Explicit relaxed G087C control.
 {let c=clock(5,8),h=[11n,10n,8n,7n,6n],dc=decode(h,c,1,1n);check(!dc.force,"G087C unexpectedly passed");relaxedCounter={e:dc.e,force:dc.force,physical:dc.physical,actualE:A(h,c).map(String),binaryE:second(dc.f,1).map(String)}}
 // Deterministic positive arbitrary signals: independently reconstruct exact inverse,
 // compare the decoder with direct physical conditions (not sampled native validation).
 let seed=3141592653>>>0;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 for(let m=2;m<=16;m++)for(let q=0;q<120;q++){
  let k=Math.ceil(m*Math.log2(3));if(k>=2*m)continue;let c=clock(m,k);
  if(c.D<=0n||gcd(BigInt(m),BigInt(c.s))!==1n)continue;
  let l=1+rng()%(m-1),h=Array.from({length:m},()=>1n+BigInt(rng()%4000));counts.randomPositiveSignals++;
  let dc=decode(h,c,l,1n),[z,a]=inverse(h,l),[y,b]=inverse(z,l),[Y,D]=reduce(y,a*b);
  check(second(Y,l).every((v,j)=>v===D*h[j]),"inverse reconstruct");
  let actual=direct(Y,D,c,dc.e);check(actual===(dc.force&&dc.physical),"recognition mismatch");
  counts[actual?"randomAccepted":"randomRejected"]++;
 }
 check(counts.positivePhysical>0&&counts.positiveInvalidValuation>0&&counts.homogeneousDivisibility>0,"nonvacuity");
 return {counts,invalidValuation,relaxedCounter,rationalIntegerSignal,rationalUnscaledFailure};
}
console.log(JSON.stringify(audit(),null,2));
