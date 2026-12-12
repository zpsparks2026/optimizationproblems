function verify(){
  const assert=(v,m)=>{if(!v)throw Error(m)};
  let seed=20261212>>>0;
  const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
  const pairs=(n)=>{const a=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a.push([i,j]);return a};
  // All h entries in hundredths. q and rhs in two-hundredths.
  const qvals=(H,a,b)=>H.map((_,k)=>k).filter(k=>k!==a&&k!==b).map(k=>({k,q:2*(H[a][k]+H[b][k]-200)+H[a][b]}));
  const sep=(H,a,b)=>{const q=qvals(H,a,b),K=q.filter(v=>v.q>0),lhs=K.reduce((s,v)=>s+v.q,0),rhs=400-2*H[a][b];return {q,K,lhs,rhs}};
  let matrices=0,pairChecks=0,subsetChecks=0,violations=0,feasible=0,empty=0,ties=0;
  for(let n=2;n<=9;n++)for(let t=0;t<60;t++){
    const H=Array.from({length:n},()=>Array(n).fill(0));
    for(const [i,j] of pairs(n))H[i][j]=H[j][i]=rng()%201;
    matrices++;
    for(const [a,b] of pairs(n)){
      const {q,K,lhs,rhs}=sep(H,a,b);
      let max=-Infinity,viol=false;
      for(let mask=0;mask<(1<<q.length);mask++){
        let sum=0,m=0,D=0;
        q.forEach((v,i)=>{if(mask&(1<<i)){sum+=v.q;m++;D+=H[a][v.k]+H[b][v.k]}});
        // 2*(D - 200*(m+1)) + (m+2)*h_ab <= 0
        const raw=2*D-400*(m+1)+(m+2)*H[a][b];
        assert(raw===sum-rhs,"affine transfer");
        max=Math.max(max,sum);viol||=raw>0;subsetChecks++;
      }
      assert(lhs===max&&viol===(lhs>rhs),"positive part separator");
      assert(K.reduce((s,v)=>s+v.q,0)===lhs,"witness");
      if(lhs>rhs)violations++;else feasible++;
      if(K.length===0)empty++;
      if(q.some(v=>v.q===0))ties++;
      pairChecks++;
    }
  }
  // Explicit old relaxation counterexample: a,b with h=1/2, five common active leaves.
  const n=7,H=Array.from({length:n},()=>Array(n).fill(0));
  for(const [i,j] of pairs(n))H[i][j]=H[j][i]=(i===0&&j===1)?50:(i<2&&j>=2)?111:0;
  let tri=0,triple=0,stars=0;
  for(let a=0;a<n;a++){assert(H[a].reduce((s,v)=>s+Math.max(v-100,0),0)<=100,"star");stars++}
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){assert(H[a][b]+H[a][c]+H[b][c]<=300,"triangle");tri++}
  for(const [a,b] of pairs(n)){
    let q=qvals(H,a,b);
    for(let i=0;i<q.length;i++)for(let j=i+1;j<q.length;j++)for(let k=j+1;k<q.length;k++){assert(q[i].q+q[j].q+q[k].q<=400-2*H[a][b],"old K23");triple++}
  }
  const s=sep(H,0,1);assert(s.lhs===470&&s.rhs===300,"new separator strict"); // units 1/200
  const common=H[0].slice(2).reduce((v,x)=>v+2*Math.max(0,x-100),0);
  assert(common===110&&common>2*(100-H[0][1]),"old common bound fails");
  assert(s.q.reduce((a,v)=>a+Math.max(0,v.q-H[0][1]),0)<=s.rhs,"negative control omit p");
  // Positive-part is essential: a negative outside term can mask a violating subset.
  const raw=[180,180,-300];assert(raw.reduce((a,b)=>a+b,0)<=200&&raw.reduce((a,b)=>a+Math.max(0,b),0)>200,"negative control no positive part");
  // m=1 generic pair inequality alone does not imply triangle.
  assert(210+120>300&&2*210+3*120<=800,"negative control omit triangle");
  // PSD of explicit witness: leaf symmetric eigenvalue 7/3, a/b symmetric eigenvalue 1,
  // cross squared = 10*(61/150)^2. Schur complement exactly positive.
  const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a};
  const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
  const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
  const neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
  const pow=(a,k)=>{let r=F(1);for(let j=0;j<k;j++)r=mul(r,a);return r};
  const show=a=>a[0]+"/"+a[1];
  const schur=sub(F(1),mul(mul(F(10),pow(F(61,150),2)),F(3,7)));
  assert(schur[0]>0n,"PSD witness");
  const lam=F(31,500),alpha=F(125139,200000),A=F(93988,100000);
  const U=[84377,8664,2827,1321].reduce((v,c,i)=>add(v,mul(F(c,100000),pow(F(1,3),2*i+1))),F(0));
  const endpoint=sub(add(F(1),mul(pow(A,2),U)),mul(F(2),alpha));
  const derivative=sub(add(F(1),mul(F(3,2),lam)),mul(F(3),alpha));
  const transfer=sub(mul(F(1,2),sub(alpha,F(62569,100000))),F(11,10000000));
  assert(endpoint[0]>0n&&derivative[0]<0n&&transfer[0]>0n,"scalar endpoint and derivative");
  for(let j=1;j<=256;j++)assert(BigInt(j)<=3n**BigInt(j-1),"derivative elementary bound");
  return {matrices,pairChecks,subsetChecks,violations,feasible,empty,ties,witness:{n,tri,triple,stars,schur:show(schur),oldCommonExcess:"11/10",requiredCommonUpper:"1",newLhs:"47/20",newRhs:"3/2"},scalar:{coarseUAtThird:show(U),endpointMargin:show(endpoint),derivativeUpper:show(derivative),normalizedEnergyMargin:show(transfer),derivativeControls:256},negativeControls:3};
}
console.log(JSON.stringify(verify(),null,2));
