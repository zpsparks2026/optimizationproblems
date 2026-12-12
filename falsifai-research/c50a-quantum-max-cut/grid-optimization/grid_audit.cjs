function gridAudit(){
  const abs=a=>a<0n?-a:a; const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n};
  const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
  const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);const neg=a=>[-a[0],a[1]];const sub=(a,b)=>add(a,neg(b));const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);const cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0};const dot=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),Q(0));const sq=a=>mul(a,a);
  const dist=(a,b)=>a.reduce((s,x,i)=>add(s,sq(sub(x,b[i]))),Q(0));const clamp=x=>cmp(x,Q(-1))<0?Q(-1):cmp(x,Q(1))>0?Q(1):x;
  const floor=a=>a[0]>=0n?a[0]/a[1]:-((-a[0]+a[1]-1n)/a[1]);
  const upd=(x,a,r,D)=>x.map((v,i)=>Q(floor(mul(clamp(add(v,mul(div(r,Q(x.length)),a[i]))),Q(D))),D));
  const assert=(b,m)=>{if(!b)throw Error(m)};
  let seed=48371n;const rnd=n=>{seed=(1664525n*seed+1013904223n)%4294967296n;return seed%BigInt(n)};
  let checks=0,clipped=0,nontrivial=0;
  for(let d=1;d<=32;d++){
    const r=Q(1,8), D=2n**BigInt(24),dec=div(sq(r),Q(2*d));
    assert(cmp(Q(1,D),div(sq(r),Q(10*d*d)))<=0,"grid too coarse");
    for(let k=0;k<128;k++){
      const x=Array.from({length:d},()=>Q(rnd(33)-16n,16)),c=Array.from({length:d},()=>Q(rnd(33)-16n,16));
      let a=Array.from({length:d},()=>Q(rnd(33)-16n,16));const idx=Number(rnd(d));a[idx]=Q(rnd(2)?1:-1);
      if(cmp(dot(a,c.map((v,i)=>sub(v,x[i]))),r)<0){a=a.map(neg);}
      if(cmp(dot(a,c.map((v,i)=>sub(v,x[i]))),r)<0)continue;
      let p=x.map((v,i)=>add(v,mul(div(r,Q(d)),a[i])));
      if(p.some(v=>cmp(v,clamp(v))!==0))clipped++;
      if(a.filter(v=>v[0]!==0n).length>1)nontrivial++;
      let y=upd(x,a,r,D);assert(cmp(dist(y,c),sub(dist(x,c),dec))<=0,"descent failed");checks++;
    }
  }
  // Full exact rational separation: LDL/Schur negative witness on an arbitrary rational symmetric matrix.
  const witness=M=>{let n=M.length;if(!n)return null;for(let i=0;i<n;i++){if(cmp(M[i][i],Q(0))<0)return Array.from({length:n},(_,j)=>Q(i===j?1:0));}
    let i=M.findIndex((row,j)=>cmp(row[j],Q(0))>0);
    if(i<0){for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(M[a][b][0]!==0n){let v=Array.from({length:n},()=>Q(0));v[a]=Q(1);v[b]=Q(M[a][b][0]>0n?-1:1);return v;}return null;}
    const js=Array.from({length:n},(_,j)=>j).filter(j=>j!==i),p=M[i][i];let w=witness(js.map(j=>js.map(k=>sub(M[j][k],div(mul(M[j][i],M[i][k]),p)))));if(!w)return null;
    let v=Array.from({length:n},()=>Q(0));js.forEach((j,k)=>v[j]=w[k]);v[i]=neg(div(dot(js.map(j=>M[i][j]),w),p));return v;};
  const energy=s=>div(sub(Q(1),mul(Q(3),s)),Q(2));
  const normalize=a=>{let max=Q(0);for(let z of a){let u=Q(abs(z[0]),z[1]);if(cmp(u,max)>0)max=u}assert(max[0]!==0n,"zero normal");return a.map(z=>div(z,max));};
  const solve=(n,edges,threshold,r,limit)=>{
    let pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);let m=pairs.length,d=2*m;let idx=(i,j)=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
    const vec=()=>Array.from({length:d},()=>Q(0)),aSingle=(i,v)=>{let a=vec();a[i]=Q(v);return a};
    let cuts={linear:0,psd:0,objective:0},D=1n;while(cmp(Q(1,D),div(sq(r),Q(10*d*d)))>0)D*=2n;
    let x=Array.from({length:d},(_,i)=>i<m?Q(0):Q(1,4*n));x=x.map(v=>Q(floor(mul(v,Q(D))),D));
    let weights=Array.from({length:m},()=>Q(0));for(let [i,j] of edges)weights[idx(i,j)]=Q(1,edges.length);
    const obj=x=>dot(weights,x.slice(0,m).map(energy));
    const sep=x=>{
      for(let k=0;k<m;k++){
        if(cmp(x[k],Q(-1))<0)return ["linear",aSingle(k,1)];
        if(cmp(x[k],Q(1,3))>0)return ["linear",aSingle(k,-1)];
        if(cmp(x[m+k],Q(0))<0)return ["linear",aSingle(m+k,1)];
        if(cmp(x[m+k],sub(energy(x[k]),Q(1)))<0){let a=vec();a[k]=Q(3,2);a[m+k]=Q(1);return ["linear",a]}
      }
      for(let i=0;i<n;i++){let a=vec(),sum=Q(0);for(let k=0;k<m;k++)if(pairs[k].includes(i)){a[m+k]=Q(-1);sum=add(sum,x[m+k]);}if(cmp(sum,Q(1))>0)return ["linear",a];}
      for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){let ids=[idx(i,j),idx(i,k),idx(j,k)];if(cmp(ids.reduce((s,id)=>add(s,x[id]),Q(0)),Q(-1))<0){let a=vec();ids.forEach(id=>a[id]=Q(1));return ["linear",a]}}
      for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let rest=Array.from({length:n},(_,k)=>k).filter(k=>k!==i&&k!==j);for(let a=0;a<rest.length;a++)for(let b=a+1;b<rest.length;b++)for(let c=b+1;c<rest.length;c++){let ids=[rest[a],rest[b],rest[c]].flatMap(k=>[idx(i,k),idx(j,k)]),k0=idx(i,j);let lhs=add(ids.reduce((s,k)=>add(s,energy(x[k])),Q(0)),mul(Q(5,2),energy(x[k0])));if(cmp(lhs,Q(8))>0){let v=vec();ids.forEach(k=>v[k]=Q(3,2));v[k0]=Q(15,4);return ["linear",v];}}}
      const S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?Q(1):x[idx(i,j)]));let v=witness(S);
      if(v){assert(cmp(dot(v,S.map(row=>dot(row,v))),Q(0))<0,"PSD witness invalid");let a=vec();pairs.forEach(([i,j],k)=>a[k]=mul(Q(2),mul(v[i],v[j])));return ["psd",a];}
      if(cmp(obj(x),threshold)<0){let a=vec();weights.forEach((w,k)=>a[k]=neg(mul(Q(3,2),w)));return ["objective",a];}
      return null;
    };
    for(let k=0;k<=limit;k++){let cut=sep(x);if(!cut)return {n,threshold:threshold.join("/"),iterations:k,grid:D.toString(),cuts,objective:obj(x).join("/"),feasible:true};if(k===limit)break;cuts[cut[0]]++;x=upd(x,normalize(cut[1]),r,D);}
    return {n,threshold:threshold.join("/"),limit,cuts,feasible:false,scope:"diagnostic iteration cap, not mathematical infeasibility"};
  };
  let cases=[solve(2,[[0,1]],Q(3,2),Q(1,40),1000),solve(3,[[0,1],[0,2],[1,2]],Q(9,10),Q(1,40),1500),solve(5,[[0,2],[0,3],[0,4],[1,2],[1,3],[1,4]],Q(11,10),Q(1,20),3000),solve(3,[[0,1],[0,2],[1,2]],Q(11,10),Q(1,20),100)];
  assert(cases.slice(0,3).every(x=>x.feasible),"positive graph control failed");assert(!cases[3].feasible,"impossible triangle accepted");
  // Singular and indefinite matrix exact witnesses, including zero pivot.
  let M=[[Q(0),Q(1)],[Q(1),Q(0)]],v=witness(M);assert(v&&cmp(dot(v,M.map(row=>dot(row,v))),Q(0))<0,"zero pivot control");
  assert(!witness([[Q(1),Q(1)],[Q(1),Q(1)]]),"singular PSD refused");
  let coarse=upd([Q(0)],[Q(1)],Q(1,8),2n);assert(cmp(dist(coarse,[Q(1,2)]),dist([Q(0)],[Q(1,2)]))===0,"coarse negative control did not stagnate");
  return {descentChecks:checks,clippingChecks:clipped,multiCoordinateChecks:nontrivial,graphControls:cases,negativeControls:["coarse grid stagnation","infeasible triangle threshold not accepted in capped diagnostic"],singularAndIndefiniteControls:2,scope:"local exact rational controls only; no native execution or universal proof inferred from tests"};
}
console.log(JSON.stringify(gridAudit(),null,2));
