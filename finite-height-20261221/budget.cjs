// Exact sufficient finite-height budget. Run: node budget.cjs
// No native receipt. Does not certify the physical count premise.
function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<=0n)throw Error("denominator");const g=gcd(a,b);return [a/g,b/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>Q(-x[0],x[1]), sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]), div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const cmp=(x,y)=>x[0]*y[1]-y[0]*x[1];
const str=x=>x[0]+"/"+x[1], approx=x=>Number(x[0]*1000000000000000000n/x[1])/1e18;
const must=(b,msg)=>{if(!b)throw Error(msg)};
function logbounds(x,K=24){
  const u=div(sub(x,Q(1)),add(x,Q(1))),u2=mul(u,u);
  must(cmp(u,Q(0))>=0n && cmp(u,Q(1))<0n,"log domain");
  let p=u,s=Q(0);
  for(let k=0;k<K;k++){s=add(s,div(p,Q(2*k+1)));p=mul(p,u2)}
  const lo=mul(Q(2),s), hi=add(lo,div(mul(Q(2),p),mul(Q(2*K+1),sub(Q(1),u2))));
  return [lo,hi];
}
const z=Q(5576081,2500000),t=Q(26181,25000);
const L=Q("6807119169220242192900658072874304736614803370190859437261","235725136187835208841808204282253906250000000000000000000");
const G=Q("24493598406060872732679679353101672507679361703","14577981902624638117212086861824000000000000000000");
const [zlo,zhi]=logbounds(z),[tlo,thi]=logbounds(t);
const d=sub(add(L,G),mul(Q(36),zhi));
const previous=Q("2443010408162712051276967300621530985310380706321198283588804279739924571253183907","1718198384669994926151101265263089080363318931855907240280064000000000000000000000000000");
must(cmp(d,previous)>=0n,"new directed log bound must dominate previous");
const N0=100000000000n, h=10000000n, c0=16n;
const lossR=Q(1,4000000), E=Q(51003952,3125);
must(2n*h<3n**c0,"Markov union");
must(1n+N0<2n**37n && cmp(zhi,Q(1))<0n,"group overhead bounds");
function budget(H,N,loss,c){
  // for N>=N0 the log(1+N/w)/N overhead is <=37/N0;
  // for controls at smaller N, use a conservative 37/N bound (N<=N0).
  const den=N<N0?N:N0;
  const overhead=Q(1n+37n*(H-1n)+H*(c+1n),den);
  const parts={heightGain:mul(Q(H),d),countLoss:mul(Q(H),loss),
    samplingLoss:mul(Q(H-3n),div(E,Q(N))),
    boundaryLoss:add(mul(Q(3),G),mul(Q(32),thi)),
    terminalLoss:mul(Q(7),zhi),overhead};
  let remaining=parts.heightGain;for(const k of Object.keys(parts))if(k!=="heightGain")remaining=sub(remaining,parts[k]);
  return {parts,remaining};
}
const b=budget(h,N0,lossR,c0);
must(cmp(b.remaining,Q(2))>0n,"strict finite-height slack >2");
const controls=[
  ["too_short",budget(1000000n,N0,lossR,c0).remaining],
  ["too_small_population",budget(h,1000000000n,lossR,c0).remaining],
  ["too_large_record_loss",budget(h,N0,Q(1,1000000),c0).remaining]];
for(const [k,v] of controls)must(cmp(v,Q(0))<0n,k);
const result={scope:"exact sufficient budget conditional on physical record count and source-bound packet law",h:String(h),N_min:String(N0),c0:String(c0),record_loss_per_chain_level:str(lossR),gamma_upper:"1",margin_lower:str(d),margin_approx:approx(d),parts:Object.fromEntries(Object.entries(b.parts).map(([k,v])=>[k,{exact:str(v),approx:approx(v)}])),remaining:{exact:str(b.remaining),approx:approx(b.remaining)},controls:controls.map(([name,v])=>({name,rejected:true,remaining:approx(v)})),native:false,kernel:false,independent:false};
console.log(JSON.stringify(result,null,2));
