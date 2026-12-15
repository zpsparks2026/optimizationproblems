// Zach Sparks, falsIF.ai; GPT-6.2. Exact BigInt pair-occupancy verifier, adapted from pinned af5a83aeb18f85e4b83ac390048a7f3a66e47021 and a36a8ff2ce1238f7ae4a68d8c0ceae9585688a7b.
function multi(reps){
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
const S=R.filter(v=>v[0]===1&&v.every(x=>x>=0)),dot=(a,b)=>{let z=a.reduce((s,x,i)=>s+BigInt(x)*BigInt(b[i]),0n),n=Number(z);if(!Number.isSafeInteger(n)||BigInt(n)!==z)throw Error('unsafe dot');return n},key=v=>v.join(),assert=(x,m)=>{if(!x)throw Error(m)};
function oldRank(rows){rows=rows.map(x=>x.slice());let k=0;for(let j=0;j<5;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];for(let l=k+1;l<rows.length;l++)if(rows[l][j]){let a=rows[k][j],b=rows[l][j];rows[l]=rows[l].map((x,z)=>a*x-b*rows[k][z])}k++}return k}
function rank(rows){rows=rows.map(x=>x.map(BigInt));let k=0;for(let j=0;j<5;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]!==0n);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];for(let l=k+1;l<rows.length;l++)if(rows[l][j]){let a=rows[k][j],b=rows[l][j];rows[l]=rows[l].map((x,z)=>a*x-b*rows[k][z])}k++}return k}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function norm(n,d){if(d<0){d=-d;n=n.map(x=>-x)}let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;n=n.map(x=>x/g);return {n,d,q:dot(n,n)}}
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const P=perm([0,1,2,3,4]),types=[],V=new Map();
function tup(v,lo){if(v.length===5){let bad=R.filter(r=>dot(r,v)>2),active=R.filter(r=>dot(r,v)===2);if(bad.length<=10&&rank(active)===5)types.push(v);return}for(let i=lo;i<=8;i++)tup([...v,i],i)}tup([],0);
for(let v of types)for(let p of P)for(let b=0;b<32;b++){let n=p.map((i,j)=>v[i]*(b&(1<<j)?1:-1));let w=norm(n,2),k=[...w.n,w.d].join();if(!V.has(k)){w.bad=R.filter(r=>dot(r,w.n)>w.d).map(key);w.act=R.filter(r=>dot(r,w.n)===w.d);V.set(k,w)}}
function centers(D){let a=[];for(let i=0;i<5;i++)for(let s of [-1,1]){let I=[0,1,2,3,4].filter(j=>j!==i),opts=I.map(j=>[-1,1].filter(t=>D.some(v=>v[i]===s&&v[j]===t)));if(opts.some(x=>!x.length))continue;let free=I.filter((_,k)=>opts[k].length===2),q=free.length,h=[2,3,4,5,8][q];if(q===0||q===1){let fixed=I.filter(j=>!free.includes(j)),sign=j=>opts[I.indexOf(j)][0],has=(j,k,t,u)=>D.some(v=>v[j]===t&&v[k]===u);let sat=false;for(let j of fixed)for(let k of fixed)if(j<k&&has(j,k,sign(j),sign(k))){let rest=fixed.filter(l=>l!==j&&l!==k);if(q===0&&has(rest[0],rest[1],sign(rest[0]),sign(rest[1])))sat=true;if(q===1&&has(rest[0],free[0],sign(rest[0]),1)&&has(rest[0],free[0],sign(rest[0]),-1))sat=true}if(!sat)h=q+1;}if(q===2||q===3){let leaf=D.filter(v=>v[i]===0&&v.every((x,j)=>!x||free.includes(j)));if(q===3&&free.every(j=>!leaf.some(v=>v[j]===1)||!leaf.some(v=>v[j]===-1)))h=4;if(leaf.length<2||(leaf.length===2&&!leaf[0].every((x,j)=>x===-leaf[1][j])))h=4}let row=Array(5).fill(0);row[i]=s;a.push({row,rhs:1,strict:true,h,i,s,q})}return a}
function kcuts(D){let a=[],keys=new Set(D.map(key));for(let z=0;z<5;z++)for(let b=0;b<16;b++){let I=[0,1,2,3,4].filter(i=>i!==z),p=Array(5).fill(0);I.forEach((i,j)=>p[i]=b&(1<<j)?1:-1);let good=true;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let v=Array(5).fill(0);v[I[i]]=p[I[i]];v[I[j]]=p[I[j]];if(!keys.has(key(v)))good=false}if(good)a.push({row:p,rhs:2,strict:false,h:5})}return a}
function bd(a,b){return a.reduce((s,x,i)=>s+BigInt(x)*BigInt(b[i]),0n)}
function ab(a){return a<0n?-a:a}
function bg(a,b){a=ab(a);b=ab(b);while(b){[a,b]=[b,a%b]}return a}
function toSafe(a){let n=Number(a);assert(Number.isSafeInteger(n)&&BigInt(n)===a,"unsafe integer");return n}
function bn(n,d){if(d<0n){d=-d;n=n.map(x=>-x)}let g=n.reduce((a,x)=>bg(a,x),d);d=toSafe(d/g);n=n.map(x=>toSafe(x/g));return {n,d,q:dot(n,n)}}
function clip(vs,rows,c){let m=new Map(),add=v=>m.set([...v.n,v.d].join(),v);
const side=vs.map(v=>BigInt(c.rhs)*BigInt(v.d)-bd(c.row,v.n));for(let i=0;i<vs.length;i++)if(side[i]>=0n)add(vs[i]);
let act=vs.map(v=>rows.map((r,i)=>bd(r.row,v.n)===BigInt(r.rhs)*BigInt(v.d)?i:-1).filter(i=>i>=0));
for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++){if(side[i]*side[j]>=0n)continue;let common=act[i].filter(k=>act[j].includes(k));if(common.length<4||rank(common.map(k=>rows[k].row))<4)continue;
let v=vs[i],w=vs[j],a=ab(side[i]),b=ab(side[j]);add(bn(v.n.map((x,k)=>b*BigInt(x)+a*BigInt(w.n[k])),b*BigInt(v.d)+a*BigInt(w.d)));}
let out=[...m.values()];assert(out.every(v=>bd(c.row,v.n)<=BigInt(c.rhs)*BigInt(v.d)&&rows.every(r=>bd(r.row,v.n)<=BigInt(r.rhs)*BigInt(v.d))),"clipped feasibility");return out}
function capList(vs,D,cuts){let low=vs.filter(v=>v.q>=2*v.d*v.d&&!R.some(r=>r.every((x,i)=>x*v.d===v.n[i]))&&!(v.q===2*v.d*v.d&&cuts.some(c=>c.strict&&dot(c.row,v.n)===c.rhs*v.d)));let out=[];for(let v of low){if(v.q===2*v.d*v.d&&low.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;let z=v.q>=4*v.d*v.d?13:Math.floor(v.q/(4*v.d*v.d-v.q));if(v.q===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){const tri=[0,1,2,3,4].filter(i=>v.n[i]),outs=[0,1,2,3,4].filter(i=>!v.n[i]);let safe=outs.every(i=>[-1,1].filter(s=>{let missing=tri.filter(j=>D.some(r=>r[i]===s&&r[j]*v.n[j]===v.d));return missing.length>1||(missing.length===1&&!cuts.some(c=>c.strict&&c.row[missing[0]]*v.n[missing[0]]===v.d))}).length<=1);if(safe)z=2}out.push({...v,h:Math.min(z,13),low:true})}for(let c of cuts){let n=c.row.map(x=>2*x);out.push({...norm(n,c.rhs),h:c.h,cut:c})}return out}
const SCALE=10000n;
function ceilSqrt(n){let a=0n,b=1n;while(b*b<n)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m>=n)b=m;else a=m}return n===0n?0n:b}
function floorDiv(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
function meanBound(p,v,k){let A=bd(p,v.n),P=bd(p,p),Q=bd(v.n,v.n),d=BigInt(v.d),K=BigInt(k);if(A<0n)return null;let N=P*Q-A*A,L=(K+1n)*Q-4n*d*d*K;assert(N>=0n,"Cauchy");if(L<0n)return {impossible:true};let root=ceilSqrt((N*L*SCALE*SCALE+K-1n)/K);let t=floorDiv(2n*d*A*SCALE-root,Q);let U=2n*d*A*SCALE-t*Q;assert(U>=0n&&K*U*U>=N*L*SCALE*SCALE,"mean lower bound");return {t}}
function pairMean(u,v,k,l){let p=u.n.map((x,j)=>Math.round(100*(k*2*u.d*x/u.q+l*2*v.d*v.n[j]/v.q)));for(let a of [p,u.n,v.n]){if(!bd(a,a))continue;let x=meanBound(a,u,k),y=meanBound(a,v,l);if(!x||!y)continue;if(x.impossible||y.impossible)return {impossible:true};let T=BigInt(k)*x.t+BigInt(l)*y.t,K=BigInt(k+l);if(T>0n&&T*T>bd(a,a)*K*(K+1n)*SCALE*SCALE)return {p:a,t:[x.t.toString(),y.t.toString()],T:T.toString(),K:k+l};}return null}
function cross(A,B){return A.every(a=>B.every(b=>bd(a.n,b.n)>BigInt(a.d)*BigInt(b.d)))}
let out=[],tests=0,eligible=0,patterns=0,mean=0,poly=0;
for(let rep of reps){let D=[...S,...rep.extra],dk=new Set(D.map(key)),rows=R.filter(r=>!dk.has(key(r))).map(r=>({row:r,rhs:1})),vs=[...V.values()].filter(v=>v.bad.every(k=>dk.has(k))&&rank(v.act.filter(r=>!dk.has(key(r))))===5),all=[...centers(D),...kcuts(D)],best=null;
for(let m=0;m<(1<<all.length);m++){let cuts=all.filter((_,i)=>m&(1<<i)),w=vs,rs=rows.slice();for(let c of cuts){w=clip(w,rs,c);rs.push(c)}let caps=capList(w,D,cuts);
let sum=caps.reduce((s,v)=>s+v.h,0);tests++;if(sum>14)continue;
let regions=caps.map(v=>clip(v.low?w:vs,v.low?rs:rows,{row:v.n.map(x=>-x),rhs:-2*v.d}));let conflicts=new Set();
for(let i=0;i<caps.length;i++){if(!regions[i].length)caps[i].h=0;else if(caps[i].h>1&&cross(regions[i],regions[i]))caps[i].h=1;for(let j=0;j<i;j++)if(cross(regions[i],regions[j]))conflicts.add(j+","+i)}
let capacity=caps.reduce((s,v)=>s+v.h,0);eligible++;
let certs=[],ks=Array(caps.length).fill(0),count=0;
function rec(i,left){if(i===caps.length){if(left!==0)return true;count++;for(let j=0;j<ks.length;j++)if(ks[j])for(let k=j+1;k<ks.length;k++)if(ks[k]){if(conflicts.has(j+","+k)){certs.push({ks:ks.slice(),pair:[j,k],poly:true});return true}let x=pairMean(caps[j],caps[k],ks[j],ks[k]);if(x){certs.push({ks:ks.slice(),pair:[j,k],mean:x});return true}}return false}for(let k=0;k<=Math.min(left,caps[i].h);k++){ks[i]=k;if(!rec(i+1,left-k))return false}ks[i]=0;return true}
if(rec(0,13)){best={m,cuts,caps,capacity,certs,count,regions:regions.map(r=>r.length)};patterns+=count;mean+=certs.filter(c=>c.mean).length;poly+=certs.filter(c=>c.poly).length;break}}
out.push({extra:rep.extra,count:rep.count,best})}
return {tests,eligible,patterns,mean,poly,closed:out.filter(v=>v.best).length,normalizedClosed:out.filter(v=>v.best).reduce((a,v)=>a+v.count,0),out}
}
function run(reps){if(reps.length!==176||reps.reduce((a,v)=>a+v.count,0)!==11510)throw Error("wrong input");let x=multi(reps),indices=x.out.map((v,i)=>v.best?i:-1).filter(i=>i>=0),summary={tests:x.tests,eligible:x.eligible,patterns:x.patterns,mean:x.mean,poly:x.poly,closed:x.closed,normalizedClosed:x.normalizedClosed,remain:reps.length-x.closed,remainingMasks:reps.reduce((a,v)=>a+v.count,0)-x.normalizedClosed,closedIndices:indices};if(summary.closed!==19||summary.remain!==157||summary.remainingMasks!==10482||summary.patterns!==30)throw Error("wrong output");return {summary,residual:reps.filter((_,i)=>!indices.includes(i)),certificates:indices.map(i=>({index:i,...x.out[i]}))}}
const fs=require('fs'); console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2]||'RESIDUAL_176.json','utf8')))));
