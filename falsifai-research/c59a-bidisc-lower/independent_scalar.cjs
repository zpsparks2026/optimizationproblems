function scalar(){
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a};
 function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(b===0n)throw Error("zero denominator");let g=gcd(a,b);return [a/g,b/g]}
 const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>Q(x[0]**BigInt(n),x[1]**BigInt(n)),cmp=(x,y)=>{let a=x[0]*y[1]-y[0]*x[1];return a<0n?-1:a>0n?1:0};
 const one=Q(1n),two=Q(2n),r0=Q(4192n,13843n),B=Q(140734806867031n,140737488355328n),S=10n**60n;
 function isqrt(x){if(x<0n)throw Error("sqrt");if(x<2n)return x;let z=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let y=(z+x/z)/2n;if(y>=z)return z;z=y}}
 function sqrtUp(n){let x=BigInt(n)*S*S,a=isqrt(x);if(!(a*a<=x&&x<(a+1n)*(a+1n)))throw Error("sqrt check");return Q(a*a===x?a:a+1n,S)}
 function floor(x){return x[0]>=0n?x[0]/x[1]:-((-x[0]+x[1]-1n)/x[1])}
 function grid(x,n=30){let s=10n**BigInt(n),lo=floor(mul(x,Q(s)));return [lo.toString(),(lo+1n).toString(),s.toString()]}
 function calc(r,B1=B){
  let t=div(r,r0);if(cmp(t,one)<0)throw Error("transfer requires r>=r0");
  let weighted=mul(t,B1);
  for(let n=2;n<=10;n++)weighted=add(weighted,mul(mul(mul(two,sqrtUp(n)),pow(r0,n)),sub(pow(t,n),t)));
  let tail=Q(0n);for(let n=11;n<=51;n++)tail=add(tail,mul(mul(two,sqrtUp(n)),pow(r,n)));
  tail=add(tail,div(mul(mul(two,pow(r,52)),sub(Q(53n),mul(Q(52n),r))),pow(sub(one,r),2)));
  let budget=add(weighted,tail),slack=sub(one,budget);
  return {r:r.map(String),weighted_upper_grid:grid(weighted),tail_upper_grid:grid(tail),slack_grid:grid(slack),slack_sign:cmp(slack,Q(0n)),strict_improvement:cmp(r,r0)>0};
 }
 let candidate=calc(Q(302824534795n,10n**12n)),above=calc(Q(302824534796n,10n**12n)),inflated=calc(Q(302824534795n,10n**12n),add(B,Q(1n,10n**10n)));
 if(candidate.slack_sign!==1||!candidate.strict_improvement||above.slack_sign!==-1||inflated.slack_sign!==-1)throw Error("controls");
 return {sqrt_grid:S.toString(),candidate,controls:{next_grid_radius:above,inflated_truncation_budget:inflated},gain:sub(Q(302824534795n,10n**12n),r0).map(String)}
}
console.log(JSON.stringify(scalar(),null,2));
