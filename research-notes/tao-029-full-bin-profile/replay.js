'use strict';
const assert=require('node:assert/strict');
const engine=require('./full_profile_price.js'),fiber=require('./fiber.js'),cap=require('./full_count_cap.js'),cross=require('./cross_moment_replay.js'),gcheck=require('./graph_replay.js');
const inherited=require('./inherited_coefficients.json'),weak=require('./weak_coefficients.json'),graph=require('./graph_certificate.json');
const e=engine(inherited,weak),cut=fiber.buildCuts({inherited,weak});
let matches=0;for(let i=0;i<87;i++){let x=e.rows[i],y=cut[i];assert.equal(BigInt(x.U)*y.U.d,y.U.n*e.D);matches++;for(let j=0;j<8;j++){assert.equal(BigInt(x.w[j])*y.ww[j].d,y.ww[j].n*e.D);matches++}}
assert.equal(matches,783);
let bad=JSON.parse(JSON.stringify(inherited));bad.single[0][3]+=1000000;let rejected=false;try{fiber.buildCuts({inherited:bad,weak})}catch{rejected=true}assert.equal(rejected,true);
const c=cap(inherited,weak);assert.equal(c.jointProfiles,6554900);assert.equal(c.strictCaps,5865380);assert.equal(c.branches[4].removed,1242392);
const x=cross.replay(),g=gcheck(graph.matrix,graph.cycle5);assert.equal(x.quartets,91495);assert.equal(x.identities,128);assert.equal(g.pathTraceNumerator,'-81376');
const lin=e.linearCheck();assert.equal(lin.branches[4].full.score,6449291160);
const D=e.D,DN=Number(D);let quad=0;for(let a=-3;a<=3;a++)for(let b=-8;b<=8;b++)for(let l=0;l<=3;l++)for(let u=l;u<=5;u++){let x=e.bestQuadratic(2n,BigInt(a),BigInt(b),l*DN,u*DN);for(let t=0;t<=16;t++){let qn=BigInt(l*16+(u-l)*t),qd=16n,v=2n*qd*qd+BigInt(a)*qn*qn+BigInt(b)*qn*qd;assert.equal(v*x.d>=x.n*qd*qd,true);quad++}}
function brute(N,beta,branch){beta=beta.map(BigInt);let best=null,count=0;const dot=(a,b)=>a.reduce((s,x,i)=>s+BigInt(x)*b[i],0n);
e.graph(N,(K,B,W,T)=>e.types(B,m=>{const C=m[4]+m[5]+m[6];if(C<branch.cl||C>branch.ch)return;count++;let mm=[...m];for(let i=0;i<7;i++)for(let j=i;j<7;j++)mm.push(m[i]*m[j]);let a=beta[12],b=dot([1,K,B,C],[beta[11],beta[13],beta[14],beta[15]])+dot(m,beta.slice(58)),c=dot([K,B,W,T,K*K,K*B,B*B,C,K*C,B*C,C*C],beta.slice(0,11))+dot(mm,beta.slice(16,51))+dot(m.map(x=>x*K),beta.slice(51,58));const L=BigInt(branch.l),U=BigInt(branch.u);let candidates=[[L,D],[U,D]];if(a>0n&&-b*D>=2n*a*L&&-b*D<=2n*a*U)candidates.push([-b,2n*a]);for(let [q,d] of candidates){let x={n:c*d*d+a*q*q+b*q*d,d:d*d};if(!best||x.n*best.d<best.n*x.d)best=x}}));return {best,count}}
let counts=0,tests=0;for(let N of [6,8,10])for(let j=0;j<8;j++){let beta=Array.from({length:65},(_,i)=>((i+2)*(j+7)*13)%17-8),b={l:j%2?DN/2:0,u:3*DN,cl:j%3===0?1:0,ch:5},a=e.price(beta,b,false,N,true),z=brute(N,beta,b);assert.equal(a.best.n*z.best.d,z.best.n*a.best.d);counts+=z.count;tests++}
const beta=Array(65).fill(0);beta[11]=-DN;beta[22]=-412232810;const b={l:9*DN,u:6032359920,cl:0,ch:5};const p=e.price(beta,b,false),q=e.price(beta,b,true);assert.equal(p.best.n,-6449291160n*p.best.d);assert.equal(q.best.n,-6753654683n*q.best.d);
console.log(JSON.stringify({matches,bernsteinLeaves:cut.reduce((s,x)=>s+x.leaves,0),bernsteinCoefficients:cut.reduce((s,x)=>s+x.coeff,0),rejected,graph:g,cap:c,cross:{quartets:x.quartets,identities:x.identities,overlap:x.overlap},quad,tests,bruteProfiles:counts,b4:{full:p.visited,coarse:q.visited,fullScore:6449291160,coarseScore:6753654683}},null,2));
