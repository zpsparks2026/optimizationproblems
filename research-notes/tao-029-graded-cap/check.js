"use strict";
function check(){
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 const F=(a,b=1)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), neg=x=>F(-x[0],x[1]), sub=(x,y)=>add(x,neg(y)), mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]), div=(x,y)=>F(x[0]*y[1],x[1]*y[0]), gt=(x,y)=>x[0]*y[1]>y[0]*x[1], eq=(x,y)=>!gt(x,y)&&!gt(y,x), sq=x=>mul(x,x), show=x=>`${x[0]}/${x[1]}`, sum=a=>a.reduce(add,F(0));
 let count=0;const assert=x=>{if(!x)throw Error("check "+count);count++};
 const J=[[F(14,3),F(4),F(2,3)],[F(4),F(40,9),F(4,9)],[F(2,3),F(4,9),F(10,9)]],G=[[F(1),F(-7,8),F(-1,4)],[F(-7,8),F(1),F(1,8)],[F(-1,4),F(1,8),F(1)]];
 const dot=(x,y)=>sum(x.map((a,i)=>mul(a,y[i]))), mv=(M,x)=>M.map(row=>dot(row,x)), Q=t=>dot(t,mv(J,t));
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)assert(eq(dot(G[i],J.map(row=>row[j])),F(i===j?1:0)));
 const e=F(1,11000),d=F(7,4125),one=F(1),half=F(1,2),h=F(5,12);
 const q=mul(F(8,3),sq(h)),alpha=sub(mul(F(16,3),h),F(2)),beta=sub(mul(F(4,3),h),mul(F(4,9),sub(half,h))),T=sub(add(half,d),q),s=div(T,alpha);
 assert(gt(alpha,F(0)));assert(gt(beta,alpha));assert(eq(s,F(719,4125)));
 let U=F(0);const vertices=[];for(const [a,c] of [[F(0),F(0)],[s,F(0)],[F(0),s]])for(const w of [F(0),sub(half,h)]){const v=add(Q([neg(add(h,a)),add(h,w),neg(add(h,c))]),d);vertices.push(show(v));if(gt(v,U))U=v;}
 assert(eq(U,F(27228761,34031250)));assert(gt(sub(one,U),F(0)));const gap=sub(div(sub(one,U),F(4)),T);assert(eq(gap,F(4589467,408375000)));assert(gt(gap,F(0)));
 const medium=F(217,500),qM=mul(F(8,3),sq(medium)),gapM=sub(sub(qM,d),half);assert(eq(gapM,F(302,515625)));assert(gt(gapM,F(0)));
 const a0=[F(-3,8),half,F(-3,4)],ja=mv(J,a0);assert(ja.every((x,i)=>eq(x,[F(-1,4),F(7,18),F(-31,36)][i])));assert(eq(Q(a0),F(269,288)));
 const hm=F(43,100),qA=sub(sub(Q(a0),mul(F(56),e)),d),qB=sub(mul(F(8,3),sq(hm)),d),c=sub(sub(sub(mul(F(3,2),hm),mul(F(28),e)),d),half),gapAB=sub(mul(F(4),sq(c)),mul(sub(one,qA),sub(F(3),mul(F(4),qB))));
 assert(gt(c,F(0)));assert(gt(gapAB,F(0)));assert(eq(gapAB,F(32497769,8167500000)));
 // Exact sharpness from the explicitly realized residual Gram matrices.
 assert(gt(half,q));assert(gt(one,q));assert(gt(half,mul(F(8,3),sq(hm))));assert(gt(half,sub(qM,div(sub(one,qM),F(2)))));
 const cross=sub(mul(F(3,2),hm),F(3,20)),det=sub(mul(sub(one,Q(a0)),sub(one,mul(F(8,3),sq(hm)))),sq(F(3,20)));assert(eq(cross,F(99,200)));assert(gt(half,cross));assert(eq(det,F(11819,1080000)));assert(gt(det,F(0)));
 // Non-transfer controls: h=.43 cannot have cap3 (square witness), h=.425 mixed scalar proof loses positivity, 6D square is not needed.
 const hl=F(17,40),ql=sub(mul(F(8,3),sq(hl)),d),cl=sub(sub(sub(mul(F(3,2),hl),mul(F(28),e)),d),half);assert(gt(F(0),sub(mul(F(4),sq(cl)),mul(sub(one,qA),sub(F(3),mul(F(4),ql))))));
 return {checks:count,vertices,weak:{h:show(h),q:show(q),T:show(T),s:show(s),U:show(U),gap:show(gap)},medium:{h:show(medium),gap:show(gapM)},mixed:{h:show(hm),qA:show(qA),qB:show(qB),c:show(c),gap:show(gapAB),witness_cross:show(cross),witness_residual_det:show(det)}};
}
console.log(JSON.stringify(check(),null,2));
