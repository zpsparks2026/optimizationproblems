function verify(){
  const check=(b,m)=>{if(!b)throw Error(m)};
  let cube=0,equality=[];
  for(let a=0;a<=100;a++)for(let b=0;b<=100;b++){
    const z=a*a+b*b-a*b;check(z<=10000,"cube bound");cube++;if(z===10000)equality.push([a,b]);
  }
  check(JSON.stringify(equality)===JSON.stringify([[0,100],[100,0],[100,100]]),"equality");
  let ray=0,min=Infinity, arg=null,identity=0;
  const D=20,L=48,M=88;
  for(let p=L;p<=208;p++)for(let q=L;q<=208;q++)if(p+q>=L+M)for(let rr=10;rr<=40;rr++){
    const v=(2*D-rr)*p+3*rr*q;
    check(v>=4080,"ray bound");
    const rem=2*(2*D-rr)*(p+q-L-M)+2*(4*rr-2*D)*(q-L)+(2*rr-D)*(3*L-M);
    check(2*v-8160===rem&&rem>=0,"decomposition");identity++;ray++;
    if(v<min){min=v;arg=[p,q,rr]}
  }
  check(min===4080,"sharp relaxation");
  // Both general branches, including M>3L, checked without division.
  let cases=0;
  for(let l=1;l<=12;l++)for(let m=l;m<=48;m++)for(let p=l;p<=48;p++)for(let q=l;q<=48;q++)if(p+q>=l+m)for(let rr=1;rr<=4;rr++){
    const expr=(4-rr)*p+3*rr*q;
    const target=Math.min(3*(l+m),12*l);
    const base=(4-rr)*(p+q-l-m)+(4*rr-4)*(q-l);
    const extra=m<=3*l?(rr-1)*(3*l-m):(4-rr)*(m-3*l);
    check(expr-target===base+extra&&expr>=target,"general lower");
    cases++;
  }
  // Exact energy: d0=23/100 and s0=1/3, common denominator 300.
  // E=(d^2+(s-d)^2+s^2/3)/2 = [3d^2+3(s-d)^2+s^2]/(6*300^2).
  const d=69,s=100;const numerator=3*d*d+3*(s-d)*(s-d)+s*s;
  check(numerator===27166&&numerator>27000,"energy rational");
  check(2*d>s&&4*s>3*d,"positive gradients");
  check(173*173<3*100*100,"sqrt3 lower");
  check(1559*1559-2430000===481,"radical energy strict");
  let energy=0,energyMin=Infinity;
  for(let x=d;x<=300;x++)for(let z=s;z<=600;z++){
    let n=3*x*x+3*(z-x)*(z-x)+z*z;check(n>=numerator,"energy monotonic quadrant");energy++;energyMin=Math.min(energyMin,n);
  }
  // G=(11I-J)/10: spectrum 6/10 once, 11/10 four times.
  check(6+4*11===50&&6+11>50/3,"trace and two-spectrum");
  check(6*100<77*10,"prior min criterion not applicable");
  check(12*5>50&&51*1>50,"strict general bound"); // 6L=72/5, (3/2)(L+M)=51/5
  // Old weighted condition cannot cover this Gram: lambda <= (3/25) sum w.
  check(3*3*4<2*25,"weighted obstruction");
  // Negative controls: omit sum floor; include boundary as strict; omit old min cut.
  check(3*(48+80)<2*10*20,"insufficient spectrum control");
  check(3*(8+12)===2*10*3,"boundary strict control");
  check(5*20<108,"sum-only energy is below 1/20");
  return {cube_scalar_tests:cube,equality_patterns:equality,rayleigh_grid_tests:ray,identity_tests:identity,rayleigh_minimum_numerator:min,rayleigh_denominator:D*D,rayleigh_arg_numerators:arg,general_branch_identity_tests:cases,energy_quadrant_tests:energy,energy_minimum_numerator:energyMin,energy_denominator:540000,rational_energy:"13583/270000",radical_strict_square_margin:481,negative_controls:3,anchor_spectrum:"3/5,11/10 x4"};
}
console.log(JSON.stringify(verify(),null,2));
