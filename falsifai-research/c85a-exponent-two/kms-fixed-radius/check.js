const checker = function checker(){
 const gcd=(a,b)=>{while(b){let c=a%b;a=b;b=c}return a<0n?-a:a};
 const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), neg=x=>F(-x[0],x[1]), sub=(x,y)=>add(x,neg(y)), mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]), div=(x,y)=>F(x[0]*y[1],x[1]*y[0]), le=(x,y)=>x[0]*y[1]<=y[0]*x[1], lt=(x,y)=>!le(y,x), pow=(x,n)=>{let o=F(1);for(let i=0;i<n;i++)o=mul(o,x);return o}, sq=x=>mul(x,x), one=F(1), a=F(1,4);
 let counts={universal_scalar_inequalities:0,degree_determinant_checks:0,geometric_sum_checks:0,consumption_checks:0,negative_controls:0};
 const ck=(ok,k)=>{if(!ok)throw Error(k);counts[k]++};
 const rows=[];
 for(let [R,r,L] of [[3,F(21,20),18],[4,F(9,8),22],[8,F(5,4),38]]){
  let W=add(F(1,6),F(R,3)), b=add(F(3,4),F(1,4*R)), s2=add(a,b), Q=mul(sq(r),mul(F(27,16),sq(div(W,F(R)))));
  let rhs=d=>mul(sub(one,pow(a,2*d)),sub(one,pow(b,2*d)));
  ck(lt(Q,rhs(1)),"universal_scalar_inequalities");ck(lt(mul(Q,sq(s2)),rhs(2)),"universal_scalar_inequalities");ck(le(add(mul(b,s2),sq(a)),s2),"universal_scalar_inequalities");
  let S=one;
  for(let d=1;d<=128;d++){
    ck(le(mul(Q,sq(S)),rhs(d)),"degree_determinant_checks");
    if(d>=2)ck(le(S,s2),"geometric_sum_checks");
    S=add(mul(b,S),pow(a,d));
  }
  let C2=add(sq(add(F(21,16),F(R))),sq(F(3,4)));
  ck(lt(mul(F(16),C2),F(L*L)),"consumption_checks");
  let bad=mul(F(4),mul(F(27,16),sq(div(W,F(R)))));
  ck(!le(bad,rhs(1)),"negative_controls");
  rows.push({R,W:W.map(String),radius:r.map(String),L,Q:Q.map(String),d1_threshold:rhs(1).map(String),d2_threshold:rhs(2).map(String),C_squared:C2.map(String)});
 }
 return {counts,rows,scope:"same-agent exact scalar controls; universal operator-word argument in PROOF.md; not native or independent"};
};
console.log(JSON.stringify(checker(), null, 2));
