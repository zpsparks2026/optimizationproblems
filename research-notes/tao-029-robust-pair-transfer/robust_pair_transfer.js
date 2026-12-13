'use strict';
// All certificate decisions below are exact integer/rational comparisons.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
const add=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>F(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cmp=(a,b)=>{let x=a[0]*b[1]-a[1]*b[0];return x<0n?-1:x>0n?1:0},abs=a=>a[0]<0n?neg(a):a,str=a=>a.join('/'),sum=a=>a.reduce(add,F(0)),dot=(a,b)=>sum(a.map((v,i)=>mul(v,b[i]))),scale=(v,a)=>v.map(x=>mul(x,a)),vecadd=(a,b)=>a.map((v,i)=>add(v,b[i]));
const half=F(1,2),one=F(1),zero=F(0),check=(p,m)=>{if(!p)throw Error(m)};
function mixedOK(d,r){ // r >= (sqrt(1-d)+sqrt(3d))/2, 0<=d<=3/4
 check(cmp(d,zero)>=0&&cmp(d,F(3,4))<=0&&cmp(r,zero)>=0,'domain');
 let v=sub(mul(F(4),sq(r)),add(one,mul(F(2),d)));
 return cmp(v,zero)>=0&&cmp(sq(v),mul(F(12),mul(d,sub(one,d))))>=0;
}
function upper(d,D=1000000n){let l=0n,h=D;while(l<h){let m=(l+h)/2n;if(mixedOK(d,F(m,D)))h=m;else l=m+1n}return l;}
const rows=[];
for(const c of [870,900,950,970,990,995,1000]){
 let d=F(1000-c,2000),u=upper(d),r=F(u,1000000n),pp=div(add(half,d),sub(one,d));
 check(mixedOK(d,r)&&!mixedOK(d,F(u-1n,1000000n)),'minimal upper');
 let averages=[3,6,10,18,21].map(m=>({m,cap:str(div(add(half,div(d,F(m-1))),sub(one,d)))}));
 rows.push({negativeInnerProductThreshold:c+'/1000',midpointNormSquaredMax:str(d),mixedUpper:str(r),mixedLowerGrid:str(F(u-1n,1000000n)),pairedUpper:str(pp),averages});
}
// Rational local vector controls: midpoint h and half-difference alpha chosen by rational circle parameter.
// Use standard basis, with arbitrary midpoint signs and perpendicular axes; retain only physical code cases.
const basis=i=>Array.from({length:5},(_,k)=>F(k===i?1:0));
let pairChecks=0,mixedChecks=0,aggregateChecks=0,validConfigs=0,invalidConfigs=0;
for(const den of [20,30,40,50,80,100]){
 let r=F(1,den),h=div(mul(F(2),r),add(one,sq(r))),a=div(sub(one,sq(r)),add(one,sq(r)));
 check(cmp(add(sq(a),sq(h)),one)===0,'unit decomposition');
 for(let m=2;m<=4;m++)for(let mask=0;mask<(1<<m);mask++){
  let C=[],U=[],P=[],Z=[basis(4)];
  for(let i=0;i<m;i++){let c=scale(basis(4),mask>>i&1?h:neg(h)),u=basis(i);C.push(c);U.push(u);P.push([vecadd(c,scale(u,a)),vecadd(c,scale(u,neg(a)))]);}
  let pts=P.flat().concat(Z),valid=true;for(let i=0;i<pts.length;i++){check(cmp(dot(pts[i],pts[i]),one)===0,'unit');for(let j=0;j<i;j++)if(cmp(dot(pts[i],pts[j]),half)>0)valid=false}
  if(!valid){invalidConfigs++;continue}validConfigs++;
  let Csum=C.reduce(vecadd,basis(0).map(()=>zero)),zsum=Z.reduce(vecadd,basis(0).map(()=>zero)),left=zero, cross=zero;
  for(let i=0;i<m;i++){
   for(let j=0;j<i;j++){let v=mul(sq(a),abs(dot(U[i],U[j])));check(cmp(add(v,dot(C[i],C[j])),half)<=0,'pair bound');left=add(left,v);pairChecks++}
   for(const z of Z){let v=mul(a,abs(dot(U[i],z)));check(cmp(add(v,dot(C[i],z)),half)<=0,'mixed bound');cross=add(cross,v);mixedChecks++}
  }
  let rhs=add(mul(half,F(m*(m-1)/2)),mul(half,sub(mul(F(m),sq(h)),dot(Csum,Csum))));
  check(cmp(left,rhs)<=0,'global pair sum');check(cmp(add(cross,dot(Csum,zsum)),mul(half,F(m*Z.length)))<=0,'global mixed sum');aggregateChecks+=2;
 }
}
// Sharp local paired/paired endpoint: u,v unit, u.v = (1/2+h^2)/(1-h^2),
// midpoints +/-h e3, with e3 perpendicular to both. 4-point Gram in R^3.
let sharpPair=0,sharpMixed=0,negative=0;
for(const n of [4,10,20,30,50,100,1000]){
 let r=F(1,n),h=div(mul(F(2),r),add(one,sq(r))),a=div(sub(one,sq(r)),add(one,sq(r))),d=sq(h);
 let uv=div(add(half,d),sq(a));if(cmp(uv,one)<0){
  let same=sub(mul(sq(a),uv),d),opposite=neg(add(mul(sq(a),uv),d)),within=sub(mul(F(2),d),one);
  check(cmp(same,half)===0&&cmp(opposite,half)<=0&&cmp(opposite,neg(one))>=0&&cmp(within,half)<=0&&cmp(within,neg(one))>=0,'sharp physical Gram');
  check(cmp(uv,half)>0,'symmetrization violates original threshold');sharpPair++;negative++;
 }
 // Mixed sharp construction in span(a,b): z=1/2 a - sqrt(3)/2 w,
 // w=-h u+alpha e; b.z = 1/2(-1+2d)-sqrt(3) h alpha <=1/2.
 // Prove z.u equals alpha/2+sqrt(3)h/2 >1/2 for 0<d<3/4.
 check(cmp(d,zero)>0&&cmp(d,F(3,4))<0,'mixed range');
 check(cmp(mul(F(12),mul(d,sub(one,d))),sq(mul(F(2),d)))>0,'radical comparison');
 check(!mixedOK(d,half),'mixed no unchanged threshold');sharpMixed++;negative++;
}
// Pairwise interval is not a substitute for subset-sum inequality: 3 abstract symmetrized lines
// with all off-diagonal 201/400 satisfy local .995 cap but violate average cap (s+d/2)/(1-d).
const d=F(1,400),v=F(503,1000),pp=div(add(half,d),sub(one,d)),avg=div(add(half,div(d,F(2))),sub(one,d));
check(cmp(v,pp)<0&&cmp(v,avg)>0&&cmp(v,one)<0,'aggregate excludes feasible Gram of 3 symmetrized lines');negative++;
console.log(JSON.stringify({rows,validConfigs,invalidConfigs,pairChecks,mixedChecks,aggregateChecks,sharpPair,sharpMixed,negative},null,2));
