function balanceCheck(){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let r=a%b;a=b;b=r}return a||1n}
 function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("denom");let g=gcd(a,b);return [a/g,b/g]}
 const add=(a,b)=>q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]), neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],le=(a,b)=>a[0]*b[1]<=b[0]*a[1],abs=a=>[a[0]<0n?-a[0]:a[0],a[1]],zero=q(0),one=q(1),sum=a=>a.reduce(add,zero);
 let counts={nonuniform_stars:0,nonuniform_leaf_formula_terms:0,leaf_sum_cancellations:0,sign_controls:0,threshold_exact:0,growth_inductions:0,negative_exact_matching:0};
 for(let m=2;m<=30;m++)for(let s of [-1,1])for(let tnum of [-3,-1,0,1,3]){
  let t=q(tnum,4),M=q(m,m-1),alpha=q(s,m-1),alpha0=neg(mul(q(s),M)),g=Array.from({length:m},(_,i)=>q(s*(i+1)**2,m*m+1)),S=sum(g.map(x=>div(alpha,x)));
  assert(le(M,S),"S min");let leaf=g.map((x,j)=>add(mul(alpha,sum(g.map((y,i)=>i===j?zero:div(alpha,sub(x,y))))),div(mul(alpha,sub(alpha0,t)),x)));counts.nonuniform_leaf_formula_terms+=m*(m-1);
  let leafsum=sum(leaf),center=neg(mul(add(alpha0,t),S));assert(eq(leafsum,mul(sub(alpha0,t),S)),"leaf sum");assert(eq(add(leafsum,center),neg(mul(mul(q(2),t),S))),"trace derivative");counts.leaf_sum_cancellations+=2;
  assert(center[0]*BigInt(s)>0n&&leafsum[0]*BigInt(s)<0n,"sign");counts.sign_controls+=2;
  let c=sub(M,abs(t)),e=c; // D=1, sharp necessary threshold of scalar lower-bound recursion
  assert(eq(div(mul(q(m),e),c),mul(q(m-1),M)),"threshold");counts.threshold_exact++;
  // Take any strict subthreshold error, exact lower-bound bootstrap diverges.
  let eSmall=mul(q(99,100),e),step=div(mul(q(m),eSmall),c),L=M;
  for(let depth=0;depth<12;depth++){let next=sub(mul(q(m),L),step);assert(!le(next,L),"strict growth");L=next;counts.growth_inductions++}
  // Zero-error constant S violates the child-sum equation.
  assert(!eq(M,mul(q(m),M)),"exact matching impossible for constant S");counts.negative_exact_matching++;
  counts.nonuniform_stars++;
 }
 return counts
}
console.log(JSON.stringify(balanceCheck(), null, 2));
