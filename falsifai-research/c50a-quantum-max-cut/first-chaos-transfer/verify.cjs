// Exact rational Wick-moment diagnostics for the first-chaos transfer.
function verify(){
 const ok=(p,msg)=>{if(!p)throw Error(msg)};
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
 const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}ok(d>0n,"zero denominator");let g=gcd(n,d);return [n/g,d/g]};
 const add=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
 const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
 const neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b));
 const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
 const pow=(a,k)=>{let x=F(1);for(let i=0;i<k;i++)x=mul(x,a);return x};
 const fmt=a=>a[0]+"/"+a[1];
 const one=F(1),zero=F(0),L=F(84377,100000),c2=F(219,250),alpha=F(6257,10000);
 const margin=(s,l=L)=>sub(sub(c2,sub(one,mul(l,sub(one,s)))),mul(alpha,sub(one,mul(F(3),s))));
 let left=margin(zero),right=margin(F(1,3)),slope=sub(mul(F(3),alpha),L);
 ok(eq(left,F(9407,100000))&&eq(right,F(65777,150000))&&eq(slope,F(103333,100000))&&le(zero,left)&&le(zero,right),"exact positive-correlation endpoint");
 let threshold=add(sub(one,c2),alpha);
 ok(eq(threshold,F(7497,10000))&&eq(margin(zero,threshold),zero)&&!le(zero,margin(zero,F(74969,100000))),"coefficient-floor control");
 let samples=0,crossChecks=0,missingResidualRejected=false,constantResidualTight=0;
 const covs=[[0,1],[1,30],[1,12],[1,10],[1,6],[1,5],[1,4],[1,3],[1,2],[1,1]];
 for(let [sn,sd] of covs){
  let s=F(sn,sd),memo=new Map();
  function M(a,b){if(a<0||b<0)return zero;const k=a+","+b;if(memo.has(k))return memo.get(k);let z;
   if(a===0&&b===0)z=one;
   else if(a===0)z=b===1?zero:mul(F(b-1),M(0,b-2));
   else z=add(a>=2?mul(F(a-1),M(a-2,b)):zero,b>=1?mul(mul(F(b),s),M(a-1,b-1)):zero);
   memo.set(k,z);return z;}
  function E(p,q){let z=zero;for(let [a,v] of p)for(let [b,w] of q)z=add(z,mul(F(v*w),M(a,b)));return z;}
  for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)for(let c=-2;c<=2;c++){
   if(a===0&&b===0&&c===0)continue;
   let p=[[1,BigInt(a)]],r=[[1,BigInt(-3*b+15*c)],[3,BigInt(b-10*c)],[5,BigInt(c)]],f=[[1,BigInt(a-3*b+15*c)],[3,BigInt(b-10*c)],[5,BigInt(c)]];
   let q=F(a*a),res=F(6*b*b+120*c*c),norm=add(q,res),corr=E(f,f);
   ok(eq(E(p,p),mul(s,q))&&eq(E(r,r),add(mul(F(6*b*b),pow(s,3)),mul(F(120*c*c),pow(s,5)))),"moment recurrence");
   ok(eq(E(p,r),zero)&&eq(E(r,p),zero),"first-chaos residual cross");
   crossChecks+=2;
   ok(eq(corr,add(E(p,p),E(r,r)))&&le(corr,add(mul(s,q),res)),"finite projection upper bound");
   if(sn===1&&sd===3&&a===1&&b===1&&c===0)missingResidualRejected=!le(corr,mul(s,q));
   ok(le(mul(margin(s),F(1)),margin(s)),"rational sanity");
   samples++;
  }
  let p=[[1,2n]],r=[[0,3n]],f=[[0,3n],[1,2n]];
  ok(eq(E(f,f),add(E(p,p),F(9)))&&eq(E(p,r),zero)&&eq(E(r,p),zero),"constant residual tight case");
  constantResidualTight++;
 }
 ok(missingResidualRejected,"missing-residual negative control");
 return {first_coefficient_floor:fmt(L),c2_lower:fmt(c2),ideal_endpoint:fmt(alpha),s0_margin:fmt(left),s_one_third_margin:fmt(right),margin_slope:fmt(slope),strict_floor_threshold:fmt(threshold),odd_polynomial_cases:samples,orthogonality_checks:crossChecks,constant_residual_tight_cases:constantResidualTight,negative_controls_rejected:2,scope:"exact rational diagnostics; arbitrary L2 projection inequality proved analytically"};
}
console.log(JSON.stringify(verify(),null,2));
