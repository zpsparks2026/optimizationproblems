"use strict";
function checkMixed(){
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 const F=(a,b=1)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>F(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),sq=x=>mul(x,x),gt=(x,y)=>x[0]*y[1]>y[0]*x[1],eq=(x,y)=>!gt(x,y)&&!gt(y,x),show=x=>`${x[0]}/${x[1]}`;
 let checks=0;const assert=x=>{if(!x)throw Error("failed "+checks);checks++};
 const e=F(1,11000),d=F(7,4125),qa=sub(sub(F(269,288),mul(F(3),e)),d),one=F(1),half=F(1,2);
 assert(eq(add(add(F(1,4),F(7,18)),F(31,36)),F(3,2)));assert(eq(qa,F(73819,79200)));
 const out=[];for(const [h,k,expected] of [[F(5,12),3,F(115237,20418750)],[F(427,1000),2,F(43163441,20418750000)]]){
  const qb=sub(mul(F(8,3),sq(h)),d),c=sub(sub(sub(mul(F(3,2),h),mul(F(28),e)),d),half),v=sub(F(k*(k+1),2),mul(F(k*k),qb)),gap=sub(mul(F(k*k),sq(c)),mul(sub(one,qa),v));
  assert(gt(c,F(0)));assert(gt(v,F(0)));assert(gt(gap,F(0)));assert(eq(gap,expected));out.push({h:show(h),k,qb:show(qb),c:show(c),gap:show(gap)});
 }
 const t2=sub(F(29,54),F(9,38)),weakPair=add(F(25,54),sub(F(9,19),F(29,54)));assert(gt(t2,F(0)));assert(eq(weakPair,F(205,513)));assert(gt(half,weakPair));assert(eq(sub(F(5,8),F(1,8)),half));
 const h=F(427,1000),det=sub(mul(F(19,288),sub(one,mul(F(8,3),sq(h)))),sq(F(3,20))),dot=sub(mul(F(3,2),h),F(3,20));assert(eq(det,F(1230749,108000000)));assert(gt(det,F(0)));assert(eq(dot,F(981,2000)));assert(gt(half,dot));
 const low=F(213,500),qlo=sub(mul(F(8,3),sq(low)),d),clo=sub(sub(sub(mul(F(3,2),low),mul(F(28),e)),d),half);assert(gt(F(0),sub(mul(F(4),sq(clo)),mul(sub(one,qa),sub(F(3),mul(F(4),qlo))))));
 return {checks,qa:show(qa),cases:out,weakPair:show(weakPair),mixedPair:show(dot),mixedResidualDet:show(det)};
}
console.log(JSON.stringify(checkMixed(),null,2));
