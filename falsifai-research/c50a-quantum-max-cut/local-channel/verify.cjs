"use strict";
function verify(){
  const gates=[[1n,0n,1n],[4n,3n,5n],[12n,5n,13n],[24n,7n,25n],[15n,-8n,17n],[0n,1n,1n]];
  const zero=()=>[0n,0n], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], scale=(a,s)=>[a[0]*s,a[1]*s], imul=(a,s)=>[-s*a[1],s*a[0]], mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]], cj=a=>[a[0],-a[1]];
  const check=(p,m)=>{if(!p)throw Error(m)};
  const vec=(n)=>Array.from({length:1<<n},(_,i)=>[i===0?1n:0n,0n]);
  const rotate=(v,mask,g)=>v.map((z,i)=>add(scale(z,g[0]),imul(v[i^mask],g[1])));
  const mat=(fn)=>Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>fn(i,j)));
  const rho=(v)=>mat((i,j)=>mul(v[i],cj(v[j])));
  const rotRho=(R,mask,g,sign)=>{
    const [a,b]=g;const L=mat((i,j)=>add(scale(R[i][j],a),imul(R[i^mask][j],b*sign)));
    return mat((i,j)=>add(scale(L[i][j],a),imul(L[i][j^mask],-b*sign)));
  };
  const id=gates[0];
  const get=(G,a,b)=>G[Math.min(a,b)][Math.max(a,b)]??id;
  function full(G,n){
    let v=vec(n),D=1n;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let g=get(G,i,j);v=rotate(v,(1<<i)|(1<<j),g);D*=g[2]}
    return {v,D:D*D};
  }
  function channel(G,n,a,b,independent=false){
    const g=get(G,a,b);let R=rho(rotate(vec(2),3,g)),D=g[2]**2n;
    for(let k=0;k<n;k++)if(k!==a&&k!==b){
      let A=get(G,a,k),B=get(G,b,k),rs=[];
      for(const s of [1n,-1n])for(const t of (independent?[1n,-1n]:[s]))
        rs.push(rotRho(rotRho(R,1,A,s),2,B,t));
      R=mat((i,j)=>rs.reduce((z,r)=>add(z,r[i][j]),zero()));
      D*=BigInt(rs.length)*(A[2]*B[2])**2n;
    }
    return {R,D};
  }
  function reduced(F,n,a,b){
    let R=mat(()=>zero());
    for(let o=0;o<(1<<n);o++)if((o&((1<<a)|(1<<b)))===0){
      const ix=i=>o|((i&1)<<a)|(((i>>1)&1)<<b);
      for(let i=0;i<4;i++)for(let j=0;j<4;j++)R[i][j]=add(R[i][j],mul(F.v[ix(i)],cj(F.v[ix(j)])));
    }
    return {R,D:F.D};
  }
  const cs=g=>[g[0]*g[0]-g[1]*g[1],2n*g[0]*g[1],g[2]*g[2]];
  const times=(x,y)=>[x[0]*y[0],x[1]*y[1]];
  function formula(G,n,a,b){
    let [_,sin,dd]=cs(get(G,a,b));let zz=1n,yy=0n,den=1n,xy=[sin,dd],yx=[sin,dd];
    for(let k=0;k<n;k++)if(k!==a&&k!==b){
      let [ca,sa,da]=cs(get(G,a,k)),[cb,sb,db]=cs(get(G,b,k));
      [zz,yy]=[ca*cb*zz+sa*sb*yy,sa*sb*zz+ca*cb*yy];
      den*=da*db;xy=times(xy,[cb,db]);yx=times(yx,[ca,da]);
    }
    return {ZZ:[zz,den],YY:[yy,den],XY:xy,YX:yx,XX:[0n,1n],XZ:[0n,1n],ZX:[0n,1n],ZY:[0n,1n],YZ:[0n,1n]};
  }
  function expect(R,p,q){
    let out=zero();
    for(let i=0;i<4;i++){
      let j=i,z=[1n,0n];
      for(const [k,c] of [[0,p],[1,q]]){
        let b=(i>>k)&1;
        if(c==="X")j^=1<<k;
        if(c==="Y"){j^=1<<k;z=imul(z,b?-1n:1n)}
        if(c==="Z"&&b)z=scale(z,-1n);
      }
      out=add(out,mul(R[i][j],z));
    }
    check(out[1]===0n,"nonreal Pauli expectation");return out[0];
  }
  let graphCases=0,pairCases=0,densityComponents=0,pauliChecks=0,traceChecks=0,negativeControls=0;
  function audit(G,n){
    graphCases++;const F=full(G,n);
    for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
      const A=channel(G,n,a,b),B=reduced(F,n,a,b),E=formula(G,n,a,b);
      pairCases++;let tr=0n;
      for(let i=0;i<4;i++){
        tr+=A.R[i][i][0];check(A.R[i][i][1]===0n,"imaginary diagonal");
        for(let j=0;j<4;j++)for(let c=0;c<2;c++){check(A.R[i][j][c]*B.D===B.R[i][j][c]*A.D,"full reduced matrix mismatch");densityComponents++}
      }
      check(tr===A.D,"trace normalization");traceChecks++;
      for(let k of Object.keys(E)){const v=expect(A.R,k[0],k[1]);check(v*E[k][1]===E[k][0]*A.D,"Pauli recurrence "+k);pauliChecks++}
    }
  }
  for(let n=2;n<=4;n++){
    let es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
    for(let mask=0;mask<(1<<es.length);mask++){
      const G=Array.from({length:n},()=>[]);
      es.forEach(([i,j],k)=>G[i][j]=(mask>>k)&1?gates[1]:id);audit(G,n);
    }
  }
  let rng=123456789;
  function rnd(){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng}
  for(let n=3;n<=7;n++)for(let t=0;t<24;t++){
    const G=Array.from({length:n},()=>[]);
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)G[i][j]=gates[(rnd()>>>8)%gates.length];audit(G,n);
  }
  const G=[[],[],[]];G[0][1]=id;G[0][2]=gates[1];G[1][2]=gates[1];
  const A=channel(G,3,0,1),B=channel(G,3,0,1,true);
  check(expect(A.R,"Y","Y")*B.D!==expect(B.R,"Y","Y")*A.D,"shared-sign negative control not rejected");negativeControls++;
  const H=[[],[],[],[]];H[0][1]=gates[2];H[0][2]=gates[1];H[1][3]=gates[3];H[2][3]=gates[4];
  const F=full(H,4),R=reduced(F,4,0,1);H[2][3]=id;const S=reduced(full(H,4),4,0,1);
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let c=0;c<2;c++)check(R.R[i][j][c]*S.D===S.R[i][j][c]*R.D,"outside gate cancellation failed");
  const J=[[],[]];J[0][1]=gates[1];const K=channel(J,2,0,1),ex=expect(K.R,"Y","X");
  check(ex!==0n && ex!==-ex,"crossed sign control");negativeControls++;
  const L=[[],[],[]];L[0][1]=id;L[0][2]=gates[1];L[1][2]=id;const W=channel(L,3,0,1);
  check(expect(W.R,"Y","Y")===0n && expect(A.R,"Y","Y")!==0n,"nonshared neighbor control");negativeControls++;
  return {graphCases,pairCases,densityComponents,pauliChecks,traceChecks,outsideGateCancellationComponents:32,negativeControls,sharedSignYY:{numerator:String(expect(A.R,"Y","Y")),denominator:String(A.D)},independentSignYY:{numerator:String(expect(B.R,"Y","Y")),denominator:String(B.D)},crossedSignYX:{numerator:String(ex),denominator:String(K.D)},seed:123456789,execution:"exact BigInt V8; finite diagnostics only"};
}
console.log(JSON.stringify(verify(),null,2));
