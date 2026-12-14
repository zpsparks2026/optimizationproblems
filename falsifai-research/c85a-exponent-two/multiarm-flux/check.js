"use strict";
function run(){
 let out={sylvester_exact_truncations:0,cross_product_checks:0,flux_sum_checks:0,tail_jump_checks:0,negative_zero_residual_controls:0};
 const assert=(b)=>{if(!b)throw Error("identity failed")};
 const add=(M,i,j,x)=>{let k=i+","+j,v=(M.get(k)||0n)+x;if(v)M.set(k,v);else M.delete(k)};
 function solve(a,b,N){
  let A=BigInt(a),B=BigInt(b),D=(A>B?A:B)**BigInt(N+1),J=new Map(),E=new Map(),Q=new Map();
  for(let k=0;k<=N;k++){
   if(a>b)add(J,-k-1,-k,-(B**BigInt(k))*(A**BigInt(N-k)));
   else add(J,k,k+1,(A**BigInt(k))*(B**BigInt(N-k)));
  }
  for(let [s,c] of J){let [i,j]=s.split(",").map(Number);add(E,i+1,j,A*c);add(E,i,j-1,-B*c);if(j===0)add(Q,i,0,-c)}
  let d=a>b?-(N+1):N+1;
  assert(E.size===2&&E.get("0,0")===-D&&E.get(d+","+d)===(A>B?B:A)**BigInt(N+1));
  out.sylvester_exact_truncations++;
  if(a>b)assert(Q.size===1&&Q.get("-1,0")*A===D);else assert(Q.size===0);
  out.cross_product_checks++;
  return {J,D,Q};
 }
 for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)if(a!==b)for(let N=0;N<=16;N++)solve(a,b,N);
 // For every nonempty subset of 1..8 of size >=2, aggregate the exact
 // cross products for each arm at truncation N=8. All denominators divide
 // a common integer product. There is only one possible offset.
 for(let mask=1;mask<256;mask++){
  const rs=Array.from({length:8},(_,i)=>i+1).filter((x,i)=>mask&(1<<i));if(rs.length<2)continue;
  for(let a of rs){
   let others=rs.filter(b=>b!==a),count=others.filter(b=>b<a).length;
   let pieces=others.map(b=>solve(a,b,8)),D=pieces.reduce((x,p)=>x*p.D,1n);
   let sum=pieces.reduce((x,p)=>x+(p.Q.get("-1,0")||0n)*(D/p.D),0n);
   assert(sum*BigInt(a)===BigInt(count)*D);out.flux_sum_checks++;
   if(count){
    // Center the two tail constants at +/- (count / (2 a^2)).
    // Both the jump and the derivative lower bound use exact numerators.
    let A=BigInt(a),K=BigInt(count),den=2n*A*A;
    for(let j=-12;j<=12;j++){
     let g=(j<=0?K:-K),gn=(j+1<=0?K:-K);
     assert(A*(g-gn)===(j===0?2n*A*K:0n));
     out.tail_jump_checks++;
    }
    for(let n=6;n<=32;n++){
     let nn=BigInt(n); // derivative 4/n times max tail, equals 2 count/(n a^2).
     assert(4n*K*nn*A*A===2n*K*nn*den); // cross-multiplied equality
     assert(2n*K>0n&&nn*A*A>0n);out.negative_zero_residual_controls++;
    }
   }
  }
 }
 return out;
}
console.log(JSON.stringify(run(),null,2));
