function verify(){
  const abs=x=>x<0n?-x:x;
  const sum=a=>a.reduce((x,y)=>x+y,0n);
  const assert=(b,m)=>{if(!b)throw Error(m)};
  let seed=12721n;const rand=m=>{seed=(1664525n*seed+1013904223n)%4294967296n;return seed%BigInt(m)};
  let midpointCases=0,binChecks=0,normalizationCases=0,dyadicCases=0,budgetCases=0,negativeControls=0;
  // Piecewise-linear exact nonnegative unimodal densities. Integrals are stored doubled.
  for(let bins=1;bins<=24;bins++)for(let w=2;w<=10;w+=2)for(let rep=0;rep<6;rep++){
    const N=bins*w,peak=Number(rand(N+1));const v=Array(N+1).fill(0n);
    v[0]=1n+rand(10);for(let i=1;i<=N;i++)v[i]=i<=peak?v[i-1]+rand(5):v[i-1]>4n?v[i-1]-rand(5):0n;
    let p=[],q=[];for(let j=0;j<bins;j++){
      const a=j*w,b=a+w;
      let area=0n;for(let k=a;k<b;k++)area+=v[k]+v[k+1];
      const mid=2n*BigInt(w)*v[a+w/2];
      let lo=v[a],hi=v[a];for(let k=a+1;k<=b;k++){if(v[k]<lo)lo=v[k];if(v[k]>hi)hi=v[k];}
      assert(abs(area-mid)<=2n*BigInt(w)*(hi-lo),"individual midpoint bound");
      p.push(area);q.push(mid);binChecks++;
    }
    let tv=0n;for(let i=1;i<=N;i++)tv+=abs(v[i]-v[i-1]);
    let L=sum(p.map((a,i)=>abs(a-q[i])));
    assert(L<=2n*BigInt(w)*tv,"total variation quadrature");
    assert(tv<=2n*v[peak],"unimodal variation");
    midpointCases++;
    let P=sum(p),Q=sum(q);
    if(P>0n&&Q>0n){
      assert(sum(p.map((a,i)=>abs(q[i]*P-a*Q)))<=2n*Q*L,"mass normalization");
      normalizationCases++;
      let den=256n,dy=q.map(a=>a*den/Q);dy[0]+=den-sum(dy);
      assert(sum(dy)===den&&dy.every(a=>a>=0n),"dyadic mass");
      assert(sum(dy.map((a,i)=>abs(a*Q-q[i]*den)))<=2n*BigInt(bins)*Q,"dyadic TV");
      dyadicCases++;
    }
  }
  // Rational parameters for epsilon=1/q, B=3nq, e=1/(100q), h=e/(6n).
  for(const q0 of [5,10,100,1000,10000000])for(const n0 of [1,2,3,4,7,16,32,64,128,1024,1000000]){
    const q=BigInt(q0),n=BigInt(n0),B=3n*n*q,M=3600n*n*n*q*q;
    // M=2B/h exactly, h=1/(600*n*q).
    assert(M===2n*B*600n*n*q,"midpoint table size");
    // 3n*(2h+1/(50nq)+1/(100nq))=1/(10q).
    assert(3n*(2n+12n+6n)===60n,"mismatch coefficient");
    // tail union 3n/B^2 = 1/(3nq^2).
    assert(3n*n*3n*n*q*q===B*B,"tail algebra");
    // Total normalized loss <= (46/25)/q + 2/(3n q^2) < 2/q for q>=5.
    assert(46n*3n*n*q+50n<2n*25n*3n*n*q,"energy slack");
    // Original normalized alpha-target gap = 1/200000 = 50/10^7, at q=10^7.
    if(q===10000000n)assert(q>400000n,"frozen ratio safety margin");
    budgetCases++;
  }
  assert(27n*27n*3n<48n*48n,"24e frame coefficient");assert(76n<81n,"frame Frobenius");
  // A non-unimodal triangular-wave density invalidates the replacement TV<=2 max.
  const osc=[1n,0n,1n,0n,1n,0n,1n,0n,1n,0n,1n];
  let L=0n;for(let j=0;j<5;j++)L+=abs(osc[2*j]+2n*osc[2*j+1]+osc[2*j+2]-4n*osc[2*j+1]);
  assert(L>2n*2n*2n,"oscillatory negative control");negativeControls++;
  assert(!(46n*3n+50n<2n*25n*3n),"large-epsilon sufficient-budget rejection");negativeControls++;
  return {execution:"V8 author-side exact BigInt diagnostics",midpointCases,binChecks,normalizationCases,dyadicCases,budgetCases,negativeControls,endpoint:"62569/100000",epsilon:"1/10000000",loss:"<2 epsilon",remainingNormalizedMargin:">48/10000000",tableSize:"3600 n^2 q^2, q=1/epsilon",scope:"Finite tests support algebra; not native, independent, or universal proof."}
}
console.log(JSON.stringify(verify(),null,2));
