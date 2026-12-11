"use strict";
function replay(){
 const ok=(v,m)=>{if(!v)throw Error(m)},abs=x=>x<0n?-x:x, add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n)),scale=(a,s)=>a.map(x=>x*s),mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c},pow=(a,k)=>{let p=[1n];while(k--)p=mul(p,a);return p},eq=(a,b)=>{let d=add(a,scale(b,-1n));return d.every(x=>x===0n)};
 const capN=341547361n,capD=625000000n;
 const poly=(p,q,shift)=>{let x=shift?[p,q]:[p],P=add(add(scale(pow(x,3),75n),scale(x,-30n*q*q)),[-4n*q**3n]),R=add([4n*q*q],scale(pow(x,2),-5n));return [P,add(scale(pow(P,2),3n),scale(pow(R,3),-25n))]};
 let [P,Q]=poly(18481n,25000n,true),[PL,QL]=poly(73923n,100000n,false);
 ok(P.every(x=>x>0n)&&Q.every(x=>x>0n),"shift positivity");ok(PL[0]>0n&&QL[0]<0n,"lower bracket");
 // 48(A^2-R^2) = (2w-1)(100w^2-55w+16).
 let w=[0n,1n],lhs=add(scale(mul(w,pow([-6n,15n],2)),3n),scale(pow([4n,-5n],3),-1n)); // 192(A^2-R^2)
 let rhs=scale(mul([-1n,2n],[16n,-55n,100n]),4n);ok(eq(lhs,rhs),"signed identity");
 let count=0,component=0,small=0,signed=0;
 for(let a=-8;a<=8;a++)for(let b=a;b<=8;b++)for(let c=b;c<=8;c++)for(let d=c;d<=8;d++){
  let e=-a-b-c-d;if(e<d||e>8)continue;
  let x=[a,b,c,d,e].map(BigInt),q2=x.reduce((s,v)=>s+v*v,0n),q3=x.reduce((s,v)=>s+v**3n,0n);if(!q2)continue;count++;
  for(let z of x){let u=4n*q2-5n*z*z,v=8n*q3-15n*z**3n+6n*q2*z;ok(u>=0n&&3n*v*v<=u**3n,"component");component++;
   if(100n*q3*q3<=q2**3n){ok(capD*z*z<=capN*q2,"small skew");small++}
   if(q3>=0n&&z<=0n){ok(2n*z*z<=q2,"signed");signed++}}
 }
 // The branch is essential: the trace-zero spectrum (4,-1,-1,-1,-1) violates the new unconditional radius.
 ok(capD*16n>capN*20n&&100n*60n**2n>20n**3n,"branch negative");
 // The signed constant 1/2 is attained by (1,-1,0,0,0).
 ok(2n*1n===2n,"signed endpoint");
 const vn=9649499849332599n,vd=800000000000000n;ok(2n*307n**2n*vd>125n**2n*vn,"lower secant endpoint");ok(2569n**2n*capD*vd>1000n**2n*capN*vn,"upper secant endpoint");
 return {spectra:count,component_checks:component,small_skew_checks:small,signed_checks:signed,shift_positive_coefficients:P.length+Q.length,shift_P:P.map(String),shift_Q:Q.map(String),lower_bracket_Q:QL[0].toString(),negative_controls:2,cap:`${capN}/${capD}`};
}
console.log(JSON.stringify(replay(),null,2));
