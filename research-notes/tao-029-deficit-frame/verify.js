'use strict';
function verify(){
  const assert=(b,m)=>{if(!b)throw Error(m)};
  let patterns=0,accepted=0,maxDeficit=0,witness=null,negative=0;
  function rec(a,lo){
    if(a.length===5){
      patterns++;const norm=a.reduce((s,x)=>s+x*x,0);
      if(norm<1232)return;
      accepted++;
      const deficit=a.reduce((s,x)=>s+(20-x)**2,0);
      assert(625*deficit<=949*400,"deficit bound");
      if(deficit>maxDeficit){maxDeficit=deficit;witness=a.slice();}
      return;
    }
    for(let i=lo;i<=20;i++)rec([...a,i],i);
  }
  rec([],0);
  assert(patterns===53130,"pattern count");
  assert(49*25<2*625,"sqrt lower: (7/25)^2 < 2/25");
  assert(1898<1925,"strict rational distance");
  // Exact sharpness of abstract cube estimate at L=28/9.
  const a=[0,1,3,3,3],z=[3,3,0,1,3];
  const sq=v=>v.reduce((s,x)=>s+x*x,0);
  assert(sq(a)===28&&sq(z)===28,"sharpness norms");
  assert(sq(a.map((x,i)=>x-z[i]))===26,"sharpness distance");
  // Old simple spectral criterion fails for all weights on equicorrelation 1/5.
  // G=(4I+J)/5, principal minors (4/5)^(k-1)*(k+4)/5.
  const minors=[];
  for(let k=1;k<=5;k++){
    const n=4**(k-1)*(k+4),den=5**k;
    assert(n>0&&den>0,"positive minor");
    minors.push([n,den]);
  }
  assert(4*4>3*8/2,"minimum eigen 4/5 > 77/100"); // separate exact check below
  assert(4*100>77*5,"eigen threshold");
  assert(1*100>24*4,"old weighted threshold: 1/4 > 24/100");
  // Negative control below cutoff: two disjoint deficits at L=3; distance^2=4 > L.
  const c=[0,0,1,1,1],e=[1,1,0,0,1];
  assert(sq(c)===3&&sq(e)===3&&sq(c.map((x,i)=>x-e[i]))===4,"below threshold control");negative++;
  // Strict comparison fails if threshold equality is permitted in abstract bound.
  // Rational sign test for L=77/25: (L-2)^2 < 16(L-3).
  assert(27*27<16*2*25,"strict algebraic threshold");
  return {patterns,accepted,maxDeficitNumerator:maxDeficit,denominator:400,witness,sharpAbstract:{L:"28/9",distanceSquared:"26/9"},equicorrelationPrincipalMinors:minors,strictDistanceBound:"1898/1925",negative};
}
console.log(JSON.stringify(verify(),null,2));
