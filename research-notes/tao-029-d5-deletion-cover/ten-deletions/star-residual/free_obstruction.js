// Zach Sparks, falsIF.ai; GPT-6.2. Adapted from pinned saturation.js at b355df0ddbee961bd3ea80c605671cea1bf0da75.
function multi(reps){
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
const S=R.filter(v=>v[0]===1&&v.every(x=>x>=0)),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),key=v=>v.join(),assert=(x,m)=>{if(!x)throw Error(m)};
function rank(rows){rows=rows.map(x=>x.slice());let k=0;for(let j=0;j<5;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];for(let l=k+1;l<rows.length;l++)if(rows[l][j]){let a=rows[k][j],b=rows[l][j];rows[l]=rows[l].map((x,z)=>a*x-b*rows[k][z])}k++}return k}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function norm(n,d){if(d<0){d=-d;n=n.map(x=>-x)}let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;n=n.map(x=>x/g);return {n,d,q:dot(n,n)}}
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const P=perm([0,1,2,3,4]),types=[],V=new Map();
function tup(v,lo){if(v.length===5){let bad=R.filter(r=>dot(r,v)>2),active=R.filter(r=>dot(r,v)===2);if(bad.length<=10&&rank(active)===5)types.push(v);return}for(let i=lo;i<=8;i++)tup([...v,i],i)}tup([],0);
for(let v of types)for(let p of P)for(let b=0;b<32;b++){let n=p.map((i,j)=>v[i]*(b&(1<<j)?1:-1));let w=norm(n,2),k=[...w.n,w.d].join();if(!V.has(k)){w.bad=R.filter(r=>dot(r,w.n)>w.d).map(key);w.act=R.filter(r=>dot(r,w.n)===w.d);V.set(k,w)}}
function centers(D){let a=[];for(let i=0;i<5;i++)for(let s of [-1,1]){let I=[0,1,2,3,4].filter(j=>j!==i),opts=I.map(j=>[-1,1].filter(t=>D.some(v=>v[i]===s&&v[j]===t)));if(opts.some(x=>!x.length))continue;let free=I.filter((_,k)=>opts[k].length===2),q=free.length,h=[2,3,4,5,8][q];if(q===0||q===1){let fixed=I.filter(j=>!free.includes(j)),sign=j=>opts[I.indexOf(j)][0],has=(j,k,t,u)=>D.some(v=>v[j]===t&&v[k]===u);let sat=false;for(let j of fixed)for(let k of fixed)if(j<k&&has(j,k,sign(j),sign(k))){let rest=fixed.filter(l=>l!==j&&l!==k);if(q===0&&has(rest[0],rest[1],sign(rest[0]),sign(rest[1])))sat=true;if(q===1&&has(rest[0],free[0],sign(rest[0]),1)&&has(rest[0],free[0],sign(rest[0]),-1))sat=true}if(!sat)h=q+1;}if(q===2||q===3){let leaf=D.filter(v=>v[i]===0&&v.every((x,j)=>!x||free.includes(j)));if(q===3&&free.every(j=>!leaf.some(v=>v[j]===1)||!leaf.some(v=>v[j]===-1)))h=4;if(leaf.length<2||(leaf.length===2&&!leaf[0].every((x,j)=>x===-leaf[1][j])))h=4}let row=Array(5).fill(0);row[i]=s;a.push({row,rhs:1,strict:true,h,i,s,q})}return a}
function kcuts(D){let a=[],keys=new Set(D.map(key));for(let z=0;z<5;z++)for(let b=0;b<16;b++){let I=[0,1,2,3,4].filter(i=>i!==z),p=Array(5).fill(0);I.forEach((i,j)=>p[i]=b&(1<<j)?1:-1);let good=true;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let v=Array(5).fill(0);v[I[i]]=p[I[i]];v[I[j]]=p[I[j]];if(!keys.has(key(v)))good=false}if(good)a.push({row:p,rhs:2,strict:false,h:5})}return a}
function clip(vs,rows,c){let m=new Map(),add=v=>m.set([...v.n,v.d].join(),v);
const side=vs.map(v=>c.rhs*v.d-dot(c.row,v.n));for(let i=0;i<vs.length;i++)if(side[i]>=0)add(vs[i]);
let act=vs.map(v=>rows.map((r,i)=>dot(r.row,v.n)===r.rhs*v.d?i:-1).filter(i=>i>=0));
for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++){if(side[i]*side[j]>=0)continue;let common=act[i].filter(k=>act[j].includes(k));if(common.length<4||rank(common.map(k=>rows[k].row))<4)continue;
let v=vs[i],w=vs[j],a=Math.abs(side[i]),b=Math.abs(side[j]);add(norm(v.n.map((x,k)=>b*x+a*w.n[k]),b*v.d+a*w.d));}
let out=[...m.values()];assert(out.every(v=>dot(c.row,v.n)<=c.rhs*v.d&&rows.every(r=>dot(r.row,v.n)<=r.rhs*v.d)),"clipped feasibility");return out}
function cap(vs,D,cuts){let low=vs.filter(v=>v.q>=2*v.d*v.d&&!R.some(r=>r.every((x,i)=>x*v.d===v.n[i]))&&!(v.q===2*v.d*v.d&&cuts.some(c=>c.strict&&dot(c.row,v.n)===c.rhs*v.d)));
let sum=0;for(let v of low){if(v.q===2*v.d*v.d&&low.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;if(v.q>=4*v.d*v.d){sum+=100;continue}let z=Math.floor(v.q/(4*v.d*v.d-v.q));if(v.q===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){const tri=[0,1,2,3,4].filter(i=>v.n[i]),outs=[0,1,2,3,4].filter(i=>!v.n[i]);let safe=outs.every(i=>[-1,1].filter(s=>{let missing=tri.filter(j=>D.some(r=>r[i]===s&&r[j]*v.n[j]===v.d));return missing.length>1||(missing.length===1&&!cuts.some(c=>c.strict&&c.row[missing[0]]*v.n[missing[0]]===v.d))}).length<=1);if(safe)z=2}sum+=z}
return {sum,low:low.length}}
let out=[],nclosed=0,normalizedClosed=0,tests=0;
for(let rep of reps){let D=[...S,...rep.extra],dk=new Set(D.map(key)),rows=R.filter(r=>!dk.has(key(r))).map(r=>({row:r,rhs:1})),vs=[...V.values()].filter(v=>v.bad.every(k=>dk.has(k))&&rank(v.act.filter(r=>!dk.has(key(r))))===5),C=centers(D),K=kcuts(D),best=null;
let all=[...C,...K];for(let m=1;m<(1<<all.length);m++){let cuts=all.filter((_,i)=>m&(1<<i));let h=cuts.reduce((s,c)=>s+c.h,0);if(h>12)continue;let w=vs,rs=rows.slice();for(let c of cuts){w=clip(w,rs,c);rs.push(c)}let q=cap(w,D,cuts),total=h+q.sum;tests++;if(!best||total<best.total)best={total,high:h,low:q.sum,vertices:q.low,cuts:cuts.map(c=>({row:c.row,rhs:c.rhs,h:c.h,strict:c.strict}))};}
let closed=best&&best.total<=12;if(closed){nclosed++;normalizedClosed+=rep.count}out.push({count:rep.count,extra:rep.extra,centers:C.length,k:K.length,originalVertices:vs.length,best,closed:!!closed})}
return {types,globalVertices:V.size,tests,nclosed,normalizedClosed,remainingOrbits:out.length-nclosed,remainingNormalized:reps.reduce((s,x)=>s+x.count,0)-normalizedClosed,orbits:out}
}

function run(reps){if(reps.length!==185||reps.reduce((a,v)=>a+v.count,0)!==11956)throw Error("wrong input");let y=multi(reps);let summary={input:reps.length,tests:y.tests,closed:y.nclosed,masks:y.normalizedClosed,remain:y.remainingOrbits,residualMasks:y.remainingNormalized};if(summary.closed!==9||summary.remain!==176||summary.residualMasks!==11510)throw Error("wrong output");return {summary,residual:y.orbits.filter(v=>!v.closed)};}
const fs=require('fs'); console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2]||'RESIDUAL_185.json','utf8')))));
