// Exact rational controls for uniform terminal power and natural-coordinate probe.
const assert=require('node:assert/strict');
const abs=x=>x<0n?-x:x;
const gcd=(x,y)=>y===0n?abs(x):gcd(y,x%y);
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b}const d=gcd(a,b);return [a/d,b/d]};
const add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>q(-x[0],x[1]), sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>q(x[0]*y[0],x[1]*y[1]);
const div=(x,y)=>q(x[0]*y[1],x[1]*y[0]);
const lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
const le=(x,y)=>!lt(y,x);
const fmt=x=>x.map(String).join('/');
let checks=0, negative=0;
function ok(x){assert(x);checks++}
function reject(x){assert(!x);negative++}
const Z=q(515,64), B=q(1449,256), one=q(1), four=q(4), a=q(4,3);
ok(le(div(add(mul(q(3),q(161,8)),four),q(8)),Z));
ok(le(mul(mul(q(3,4),q(3,8)),q(161,8)),B));
let radii=[four];for(let i=0;i<4;i++)radii.push(add(one,mul(a,sub(radii.at(-1),one))));
let R=div(one,sub(radii[4],Z)); const levels=[{r:fmt(radii[4]),M:fmt(R)}];
for(let i=3;i>=0;i--){const V=div(four,sub(mul(four,radii[i]),Z));ok(lt(q(0),sub(mul(four,radii[i]),Z)));R=add(mul(mul(a,add(one,mul(B,V))),R),V);levels.push({r:fmt(radii[i]),M:fmt(R)});}
ok(lt(R,q(82)));reject(le(R,q(81)));
const V=q(328), beta=q(2500);
ok(lt(mul(a,add(one,mul(B,V))),beta));
ok(le(add(V,one),beta));
ok(lt(beta,q(4n**28n,3n**28n)));reject(le(beta,q(4n**27n,3n**27n)));
const t=q(5,8), E=mul(q(2,3),t), J=add(mul(q(2,3),t),div(mul(q(2,9),mul(t,t)),sub(one,E)));
ok(lt(E,one));ok(le(J,q(95,168)));ok(lt(J,q(4,7)));reject(le(J,q(5,9)));
const Q=div(add(one,q(4,7)),sub(one,mul(q(2,3),t)));
const diff=div(add(q(4,7),mul(q(2,3),t)),sub(one,mul(q(2,3),t)));
ok(le(Q,q(132,49)));ok(le(diff,q(83,49)));ok(lt(mul(q(1,2),diff),one));
for(let m=0;m<=128;m++){let x=q(BigInt(m+2),BigInt(m+1));let p=one;for(let j=0;j<m+1;j++)p=mul(p,x);ok(lt(p,q(3)));}
console.log(JSON.stringify({checks,negative,levels,M4:fmt(R),beta:fmt(beta),powerExponent:28,Jmajorant:fmt(J),Q:fmt(Q),diff:fmt(diff),scope:'same-agent exact scalar controls; no native or independent verification'},null,2));
