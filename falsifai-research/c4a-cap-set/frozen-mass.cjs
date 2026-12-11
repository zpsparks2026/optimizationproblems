'use strict';
// Independently authored integer checker for corrected frozen mixed rays.
// Does not check Appendix C or infer a physical cap from algebra alone.
const assert=require('node:assert/strict');
const rays=[{b:144,u:138,v:6,s:135,t:7,rate:328092514121n},{b:182,u:6,v:176,s:3,t:177,rate:328035264355n}];
const E=313436531305n,R=1000000000000n;
const P=(n,z,d)=>({n,z,d});const unit=P(1n,0n,1n);
function tensor(a,b){return P(a.n*b.n,a.z*b.n+a.n*b.z,a.d*b.d)}
function rate(a,B){return P(E*a.z,B*a.n,R*a.d)}
function fold(xs){return xs.reduce(tensor,unit)}
function list(a,b,u,v){return [...Array(u).fill(a),...Array(v).fill(b)]}
function block(a,b,u,v){let U=BigInt(u),V=BigInt(v),n=a.n**U*b.n**V,z=(u?U*a.z*a.n**(U-1n)*b.n**V:0n)+(v?V*b.z*a.n**U*b.n**(V-1n):0n);return P(n,z,a.d**U*b.d**V)}
function graphStep(r,a,b,p){let bot=rate(fold(list(a,b,r.u,r.v)),r.rate);return rate(fold([bot,p,...list(a,b,r.s,r.t)]),r.rate)}
function matrix(r,a,b){let bot=rate(block(a,b,r.u,r.v),r.rate),f=block(a,b,r.s,r.t);return {a:E*(bot.z*f.n+bot.n*f.z),b:E*bot.n*f.n,c:r.rate*bot.n*f.n,d:R*bot.d*f.d}}
function apply(m,p){return P(m.a*p.n+m.b*p.z,m.c*p.n,m.d*p.d)}
function equal(a,b){return a.n===b.n&&a.z===b.z&&a.d===b.d}
function equiv(a,b){return a.n*b.d===b.n*a.d&&a.z*b.d===b.z*a.d}
let checks=0,blockChecks=0,depthChecks=0,normalizedChecks=0,controls=0;
// Include zero numerator, zero zero-mass, nonunit denominators, unequal signs
// (sign masses are already aggregated), and asymmetric previous root pair.
for(const r of rays){assert.equal(r.u+r.v,r.b);assert.equal(r.s+r.t+2,r.b);assert.equal(r.u+r.s,r.b===144?273:9);assert.equal(r.v+r.t,r.b===144?13:353);
 for(let i=0;i<40;i++){
  let a=P(BigInt(i%7),BigInt((i*11)%17),BigInt(1+i%5)),b=P(BigInt((i*3)%11),BigInt((i*7)%13),BigInt(1+i%9));
  for(const [u,v] of [[r.u,r.v],[r.s,r.t]]){assert(equal(fold(list(a,b,u,v)),block(a,b,u,v)));blockChecks++}
  let p=P(BigInt(1+i%4),BigInt(i%3),BigInt(1+i%6)),m=matrix(r,a,b);
  assert(equal(graphStep(r,a,b,p),apply(m,p)));checks++;
  let g=unit,h=unit;for(let d=1;d<=4;d++){g=graphStep(r,a,b,g);h=apply(m,h);assert(equal(g,h));depthChecks++}
  // normalized inputs with a.n/a.d=b.n/b.d=1, x=a.z/a.d,y=b.z/b.d.
  a=P(BigInt(1+i%5),BigInt(1+i%17),BigInt(1+i%5));b=P(BigInt(1+i%9),BigInt(i%13),BigInt(1+i%9));
  let A=a.d,B=b.d,L=A*B,t0=BigInt(r.u)*a.z*B+BigInt(r.v)*b.z*A,t1=BigInt(r.s)*a.z*B+BigInt(r.t)*b.z*A;
  // independently cleared-denominator version of beta-free normalized matrix.
  let closed={a:E*(E*t0*t1+r.rate*L*L),b:E*E*t0*L,c:r.rate*E*t0*L,d:R*R*L*L};
  assert(equiv(apply(matrix(r,a,b),p),apply(closed,p)));normalizedChecks++;
 }
 const a=P(3n,7n,3n),b=P(5n,2n,5n),p=P(13n,11n,17n),good=graphStep(r,a,b,p);
 const mutations=[{...r,u:r.u-1,v:r.v+1},{...r,s:r.s+1,t:r.t-1},{...r,rate:r.rate+1n}];
 for(const m of mutations){assert(!equiv(graphStep(m,a,b,p),good));controls++}
 assert(!equiv(graphStep(r,a,b,P(1n,1n,1n)),graphStep(r,a,b,unit)));controls++;
 // For normalized leaves and one node factor beta=z/3, the bottom factor
 // is present once and main factor once. Extra beta must change nonzero mass.
 const q=graphStep(r,a,b,unit);let correct=P(q.n*4n,q.z*4n,q.d*9n),extra=P(q.n*8n,q.z*8n,q.d*27n);assert(!equiv(correct,extra));controls++;
}
console.log(JSON.stringify({scope:'integer mass algebra for corrected frozen graph; no rate admission or physical witness',rays:rays.map(({rate,...x})=>({...x,rate:String(rate)})),blockChecks,checks,depthChecks,normalizedChecks,controls},null,2));
