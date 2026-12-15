function multi(reps){
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;R.push(v)}
const S=R.filter(v=>v[0]===1&&v.every(x=>x>=0)),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),key=v=>v.join(),assert=(x,m)=>{if(!x)throw Error(m)};
function oldRank(rows){rows=rows.map(x=>x.slice());let k=0;for(let j=0;j<5;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];for(let l=k+1;l<rows.length;l++)if(rows[l][j]){let a=rows[k][j],b=rows[l][j];rows[l]=rows[l].map((x,z)=>a*x-b*rows[k][z])}k++}return k}
function rank(rows){rows=rows.map(x=>x.map(BigInt));let k=0;for(let j=0;j<5;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]!==0n);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];for(let l=k+1;l<rows.length;l++)if(rows[l][j]){let a=rows[k][j],b=rows[l][j];rows[l]=rows[l].map((x,z)=>a*x-b*rows[k][z])}k++}return k}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function norm(n,d){if(d<0){d=-d;n=n.map(x=>-x)}let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;n=n.map(x=>x/g);return {n,d,q:dot(n,n)}}
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const P=perm([0,1,2,3,4]),types=[],V=new Map();
function tup(v,lo){if(v.length===5){let bad=R.filter(r=>dot(r,v)>2),active=R.filter(r=>dot(r,v)===2);if(bad.length<=9&&rank(active)===5)types.push(v);return}for(let i=lo;i<=8;i++)tup([...v,i],i)}tup([],0);
for(let v of types)for(let p of P)for(let b=0;b<32;b++){let n=p.map((i,j)=>v[i]*(b&(1<<j)?1:-1));let w=norm(n,2),k=[...w.n,w.d].join();if(!V.has(k)){w.bad=R.filter(r=>dot(r,w.n)>w.d).map(key);w.act=R.filter(r=>dot(r,w.n)===w.d);V.set(k,w)}}
function centers(D){let a=[];for(let i=0;i<5;i++)for(let s of [-1,1]){let I=[0,1,2,3,4].filter(j=>j!==i),opts=I.map(j=>[-1,1].filter(t=>D.some(v=>v[i]===s&&v[j]===t)));if(opts.some(x=>!x.length))continue;let free=I.filter((_,k)=>opts[k].length===2),q=free.length,h=[2,3,5,5,8][q];if(q===2||q===3){let leaf=D.filter(v=>v[i]===0&&v.every((x,j)=>!x||free.includes(j)));if(leaf.length<2||(leaf.length===2&&!leaf[0].every((x,j)=>x===-leaf[1][j])))h=4}let q2Rule=null;
if(q===2){
let leaf=D.filter(v=>v[i]===0),pure=leaf.filter(v=>v.every((x,j)=>!x||free.includes(j))),constrained=I.filter(j=>!free.includes(j));
if(pure.length<=1){
let common=free.flatMap(j=>[-1,1].filter(t=>leaf.every(v=>v[j]===t)).map(t=>[j,t]));
if(common.length){h=Math.min(h,3);q2Rule={type:'commonSignedFree',free,pure,leaf,common}}
else if(pure.length===0){let clean=constrained.filter(j=>leaf.every(v=>!v[j]||v.some((x,k)=>x&&k!==j&&!free.includes(k))));if(clean.length){h=Math.min(h,3);q2Rule={type:'cleanConstrainedLeaf',free,pure,leaf,clean}}}
}}
let row=Array(5).fill(0);row[i]=s;a.push({row,rhs:1,strict:true,h,i,s,q,q2Rule})}return a}
function kcuts(D){let a=[],keys=new Set(D.map(key));for(let z=0;z<5;z++)for(let b=0;b<16;b++){let I=[0,1,2,3,4].filter(i=>i!==z),p=Array(5).fill(0);I.forEach((i,j)=>p[i]=b&(1<<j)?1:-1);let good=true;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let v=Array(5).fill(0);v[I[i]]=p[I[i]];v[I[j]]=p[I[j]];if(!keys.has(key(v)))good=false}if(good)a.push({row:p,rhs:2,strict:false,h:5})}return a}
function clip(vs,rows,c){let m=new Map(),add=v=>m.set([...v.n,v.d].join(),v);
const side=vs.map(v=>c.rhs*v.d-dot(c.row,v.n));for(let i=0;i<vs.length;i++)if(side[i]>=0)add(vs[i]);
let act=vs.map(v=>rows.map((r,i)=>dot(r.row,v.n)===r.rhs*v.d?i:-1).filter(i=>i>=0));
for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++){if(side[i]*side[j]>=0)continue;let common=act[i].filter(k=>act[j].includes(k));if(common.length<4||rank(common.map(k=>rows[k].row))<4)continue;
let v=vs[i],w=vs[j],a=Math.abs(side[i]),b=Math.abs(side[j]);add(norm(v.n.map((x,k)=>b*x+a*w.n[k]),b*v.d+a*w.d));}
let out=[...m.values()];assert(out.every(v=>dot(c.row,v.n)<=c.rhs*v.d&&rows.every(r=>dot(r.row,v.n)<=r.rhs*v.d)),"clipped feasibility");return out}
function capList(vs,D,cuts){let low=vs.filter(v=>v.q>=2*v.d*v.d&&!R.some(r=>r.every((x,i)=>x*v.d===v.n[i]))&&!(v.q===2*v.d*v.d&&cuts.some(c=>c.strict&&dot(c.row,v.n)===c.rhs*v.d)));let out=[];for(let v of low){if(v.q===2*v.d*v.d&&low.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;let z=v.q>=4*v.d*v.d?12:Math.floor(v.q/(4*v.d*v.d-v.q));if(v.q===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){const tri=[0,1,2,3,4].filter(i=>v.n[i]),outs=[0,1,2,3,4].filter(i=>!v.n[i]);let safe=outs.every(i=>[-1,1].filter(s=>{let missing=tri.filter(j=>D.some(r=>r[i]===s&&r[j]*v.n[j]===v.d));return missing.length>1||(missing.length===1&&!cuts.some(c=>c.strict&&c.row[missing[0]]*v.n[missing[0]]===v.d))}).length<=1);if(safe)z=2}out.push({...v,h:Math.min(z,12),low:true})}let removed=[];out=out.filter(v=>{
let centers=[0,1,2,3,4].filter(i=>Math.abs(v.n[i])===v.d),leaves=[0,1,2,3,4].filter(i=>2*Math.abs(v.n[i])===v.d);
if(centers.length!==2||leaves.length!==3)return true;
let s=v.n.map(Math.sign),root=(i,j,t,u)=>Array.from({length:5},(_,k)=>k===i?t:k===j?u:0),deleted=r=>D.some(x=>x.every((z,k)=>z===r[k]));
if(!centers.every(i=>cuts.some(c=>c.strict&&c.row[i]===s[i]&&c.row.every((z,j)=>j===i||z===0))))return true;
if(!leaves.every(j=>out.some(w=>w.n.every((z,k)=>z===w.d*(centers.includes(k)||j===k?s[k]:0)))))return true;
if(!leaves.every(j=>centers.some(i=>!deleted(root(i,j,s[i],-s[j])))))return true;
if(!leaves.every((i,j)=>leaves.slice(j+1).every(k=>!deleted(root(i,k,s[i],s[k])))))return true;
removed.push({n:v.n,d:v.d,centers,leaves,signs:s});return false});
for(let c of cuts){let n=c.row.map(x=>2*x);out.push({...norm(n,c.rhs),h:c.h,cut:c})}out.redundant=removed;return out}
const scale=10000,Bi=BigInt;
function bound(p,v,k){let a=dot(p,v.n),P=dot(p,p),q=v.q,d=v.d; if(a<0)return null;let N=P*q-a*a,L=(k+1)*q-4*d*d*k;if(L<0)return {impossible:true};let t=Math.floor(scale*(2*d*a/q-Math.sqrt(N*L/k)/q))-1;let A=Bi(2*d*a)*Bi(scale)-Bi(t)*Bi(q);if(A<0n||A*A*Bi(k)<Bi(N)*Bi(L)*Bi(scale)**2n)throw Error("round proof");return t}
function cutFor(caps,ks){let K=ks.reduce((s,k)=>s+k,0);let p=Array(5).fill(0);caps.forEach((v,i)=>v.n.forEach((x,j)=>p[j]+=ks[i]*2*v.d*x/v.q));let dirs=[p.map(x=>Math.round(x*100)),...caps.map(v=>v.n)];for(let u of dirs){if(!dot(u,u))continue;let T=0,valid=true;for(let i=0;i<caps.length;i++){let t=bound(u,caps[i],ks[i]);if(t===null){valid=false;break}if(t?.impossible)return {impossible:true};T+=ks[i]*t}if(valid&&T>0&&Bi(T)**2n>Bi(dot(u,u))*Bi(K*(K+1))*Bi(scale)**2n)return {p:u,T,K}}return null}

function partitionRegions(caps,vs,w,rows,rs){
const B=BigInt,dotB=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),gcdB=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a};
function normB(n,d){if(d<0n){d=-d;n=n.map(x=>-x)}let g=n.reduce((g,x)=>gcdB(g,x),d);return {n:n.map(x=>x/g),d:d/g}}
function clipB(vs,rows,c){
let m=new Map(),add=v=>m.set([...v.n,v.d].join(),v),side=vs.map(v=>c.rhs*v.d-dotB(c.row,v.n));
for(let i=0;i<vs.length;i++)if(side[i]>=0n)add(vs[i]);
let act=vs.map(v=>rows.map((r,i)=>dotB(r.row,v.n)===r.rhs*v.d?i:-1).filter(i=>i>=0));
for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++){if(side[i]*side[j]>=0n)continue;let common=act[i].filter(k=>act[j].includes(k));if(common.length<4||rank(common.map(k=>rows[k].row))<4)continue;let a=side[i]<0n?-side[i]:side[i],b=side[j]<0n?-side[j]:side[j],v=vs[i],z=vs[j];let u=normB(v.n.map((x,k)=>b*x+a*z.n[k]),b*v.d+a*z.d);assert(dotB(c.row,u.n)===c.rhs*u.d,"intersection plane");add(u)}
let out=[...m.values()];assert(out.every(v=>dotB(c.row,v.n)<=c.rhs*v.d&&rows.every(r=>dotB(r.row,v.n)<=r.rhs*v.d)),"partition clipping feasibility");return out}
function cv(r){return {row:r.row.map(B),rhs:B(r.rhs)}}
let result=[];
for(let i=0;i<caps.length;i++){let v=caps[i],rr=(v.low?rs:rows).map(cv),vv=(v.low?w:vs).map(u=>({n:u.n.map(B),d:B(u.d)})),cc=[{row:v.n.map(x=>-B(x)),rhs:-2n*B(v.d)}];
if(v.low){for(let j=0;j<caps.length;j++){let u=caps[j];if(j!==i&&u.low)cc.push({row:u.n.map((x,z)=>B(x)*B(v.d)-B(v.n[z])*B(u.d)),rhs:0n})}}
else{for(let j=0;j<i;j++)if(caps[j].cut)cc.push(cv(caps[j].cut))}
for(let c of cc){vv=clipB(vv,rr,c);rr.push(c)}
let h=0n;for(let u of vv){let q=dotB(u.n,u.n),d2=u.d*u.d;if(q<2n*d2)continue;if(q===2n*d2&&R.some(r=>r.every((x,z)=>B(x)*u.d===u.n[z])))continue;if(q>=4n*d2){h=12n;break}h+=q/(4n*d2-q);if(h>=12n){h=12n;break}}
let old=v.h;v.h=Math.min(v.h,Number(h));let converted=vv.map(u=>{assert(u.d<1000000n&&u.n.every(x=>x<1000000n&&x> -1000000n),"safe conversion bound");return {n:u.n.map(Number),d:Number(u.d)}});v.partitionAudit={old,cellCapacity:Number(h),new:v.h,vertices:converted};
let q0=B(v.q),d0=B(v.d),den=4n*d0*d0-q0;
if(v.low&&den>0n&&q0%den===0n&&B(v.h)===q0/den&&v.h>1){
let c={row:v.n.map(B),rhs:2n*d0},sl=clipB(vv,rr,c),cap=0n,types=[];
for(let u of sl){let Q=dotB(u.n,u.n),D=u.d*u.d;if(Q<2n*D)continue;
if(Q===2n*D&&(R.some(r=>r.every((x,z)=>B(x)*u.d===u.n[z]))||rs.some(row=>row.strict&&dotB(row.row.map(B),u.n)===B(row.rhs)*u.d)))continue;
types.push({n:u.n.map(String),d:String(u.d),q:String(Q)});
if(Q>=4n*D){cap=12n;break}cap+=Q/(4n*D-Q)}
let meanOK=rr.every(row=>2n*d0*dotB(row.row,v.n.map(B))<=row.rhs*q0);
v.partitionAudit.saturation={h:v.h,cap:Number(cap),meanOK,types,vertices:sl.map(u=>({n:u.n.map(String),d:String(u.d)}))};
if(!meanOK||cap<B(v.h))v.h--;
}
result.push(converted)
}return result
}
function auditCartesian(caps,poly){
let patterns=[],ks=Array(caps.length).fill(0),controls=0;
function visit(i,left){if(i===caps.length){if(left)return;let ids=ks.map((k,i)=>k?i:-1).filter(i=>i>=0),counts=ids.map(i=>ks[i]),proof=null;for(let j=0;j<ids.length&&!proof;j++)for(let l=0;l<j&&!proof;l++){if(poly.conflicts.has(ids[l]+","+ids[j]))proof={pairPoly:[ids[l],ids[j]]};else{let c=cutFor([caps[ids[l]],caps[ids[j]]],[counts[l],counts[j]]);if(c)proof={pairMean:c}}}if(!proof){let s=poly.sat.find(s=>ks[s.i]===s.h&&s.forbidden.every(f=>f.some(j=>ids.includes(j))));proof=s?{saturation:s.i}:supportCut(caps,poly,ids,counts)||cutFor(ids.map(i=>caps[i]),counts)}assert(proof,"unclosed independent Cartesian occupancy");patterns.push({ks:ks.slice(),proof});return}for(let k=0;k<=Math.min(caps[i].h,left);k++){ks[i]=k;visit(i+1,left-k)}ks[i]=0}
visit(0,12);
for(let v of caps){let a=v.partitionAudit, total=0n;for(let u of a.vertices){let D=BigInt(u.d),Q=u.n.reduce((s,x)=>s+BigInt(x)**2n,0n),z=D*D;if(Q<2n*z)continue;if(Q===2n*z&&u.n.filter(x=>x!==0).length===2&&u.n.filter(x=>x!==0).every(x=>BigInt(Math.abs(x))===D))continue;let n=0n;while(n<12n&&(n+1n)*(4n*z-Q)<=Q)n++;total+=n}if(total>12n)total=12n;assert(Number(total)===a.cellCapacity,"independent integer cap count");assert(a.new===Math.min(a.old,Number(total)),"recorded cell capacity");if(a.new>0){assert(a.new-1!==Math.min(a.old,Number(total)),"understated capacity negative control");controls++}}
return {patterns,controls};
}

function pairPoly(caps,vs,w,rows,rs,D){let regions=partitionRegions(caps,vs,w,rows,rs);let conflicts=new Set(),changed=[];function cross(A,B){if(!A.length||!B.length)return true;for(let a of A)for(let b of B){let d=a.d*b.d,prod=dot(a.n,b.n);if(prod<=d)return false}return true}for(let i=0;i<caps.length;i++){if(!regions[i].length){caps[i].h=0;changed.push([i,0])}else if(caps[i].h>1&&cross(regions[i],regions[i])){caps[i].h=1;changed.push([i,1])}for(let j=0;j<i;j++)if(cross(regions[i],regions[j]))conflicts.add(j+","+i)}let sat=[];for(let i=0;i<caps.length;i++){let c=caps[i].cut;if(!c||!c.strict||c.q>1)continue;let L=[];for(let j=0;j<5;j++){if(j===c.i)continue;let signs=[-1,1].filter(t=>D.some(v=>v[c.i]===c.s&&v[j]===t));if(signs.length===1)L.push([j,signs[0]])}assert(L.length===4-c.q,"leaf count");let match=[];if(c.q===0){for(let j=1;j<4;j++)match.push([[L[0],L[j]],L.filter((_,k)=>k!==0&&k!==j)])}else for(let j=0;j<3;j++)for(let k=j+1;k<3;k++)match.push([[L[j],L[k]]]);let forbidden=match.map(pairs=>caps.map((v,j)=>v.low&&pairs.some(pair=>pair.every(([k,t])=>regions[j].every(x=>c.s*x.n[c.i]+t*x.n[k]>=x.d)))?j:-1).filter(j=>j>=0));sat.push({i,h:c.h,match,forbidden})}return {conflicts,changed,sat,D,rows,sizes:regions.map(x=>x.length)}}
function supportCut(caps,poly,ids,ks){
const B=BigInt,M=1000n,active=ids.map((i,j)=>({i,k:ks[j],v:caps[i]})),high=poly.sat.filter(s=>ks[ids.indexOf(s.i)]===s.h);
if(!high.length)return null;
function boundRow(v,k){let q=B(v.q),d=B(v.d),K=B(k),L=(K+1n)*q-4n*d*d*K;if(L<0n)return null;if(L===0n)return [2n*d,q];let ok=t=>{let a=2n*d*t-q*M,rad=2n*q*M*M-t*t;return a>0n&&rad>=0n&&K*a*a>rad*L};let lo=0n,hi=B(Math.floor(1000*Math.sqrt(2*v.q)));while(hi*hi>2n*q*M*M)hi--;while((hi+1n)**2n<=2n*q*M*M)hi++;if(!ok(hi))return null;while(hi-lo>1n){let m=(hi+lo)/2n;if(ok(m))hi=m;else lo=m}return [M,hi]}
function polygon(c,pair,source){let [j,t]=pair[0],[k,u]=pair[1],rows=[[-1n,0n,0n],[0n,-1n,0n],[1n,0n,1n],[0n,1n,1n]];for(let r of poly.rows)rows.push([B(r.row[j]*t),B(r.row[k]*u),B(r.rhs-r.row[c.i]*c.s)]);for(let {v,k:count} of source){let b=boundRow(v,count);if(!b)continue;let [a,e]=b;rows.push([a*B(v.n[j]*t),a*B(v.n[k]*u),e-a*B(v.n[c.i]*c.s)])}
if(rows.some(([a,b,e])=>a===0n&&b===0n&&e<0n))return null;let vs=[],possible=false;for(let m=0;m<rows.length;m++)for(let l=m+1;l<rows.length;l++){let [a,b,e]=rows[m],[f,g,h]=rows[l],d=a*g-b*f,x=e*g-b*h,y=a*h-e*f;if(!d)continue;if(d<0n){d=-d;x=-x;y=-y}if(!rows.every(([a,b,e])=>a*x+b*y<=e*d))continue;let q=x*x+y*y;if(q>d*d||q===d*d&&x>0n&&y>0n)possible=true;let n=[0n,0n,0n,0n,0n];n[c.i]=B(c.s)*d;n[j]=B(t)*x;n[k]=B(u)*y;vs.push({n,d})}return possible?vs:null}
function cross(a,b){return a.every(x=>b.every(y=>x.n.reduce((s,z,j)=>s+z*y.n[j],0n)>x.d*y.d))}
let groups=[];for(let h of high){let c=caps[h.i].cut,source=active.filter(z=>z.i!==h.i),opts=[];for(let m=0;m<h.match.length;m++){if(h.forbidden[m].some(j=>ids.includes(j)))continue;let pairs=h.match[m].slice();if(c.q===1){let known=pairs[0].map(x=>x[0]),free=-1,remaining=null;for(let j=0;j<5;j++)if(j!==c.i&&!known.includes(j)){let signs=[-1,1].filter(t=>poly.D.some(v=>v[c.i]===c.s&&v[j]===t));if(signs.length===2)free=j;else if(signs.length===1)remaining=[j,signs[0]]}assert(free>=0&&remaining,"support partition");pairs.push([remaining,[free,-1]],[remaining,[free,1]])}let polys=pairs.map(p=>polygon(c,p,source));if(polys.some(x=>!x))continue;if(polys.some((p,i)=>polys.slice(0,i).some(q=>cross(p,q))))continue;opts.push({m,polys})}groups.push({i:h.i,opts})}
let possible=false;function rec(i,prior){if(i===groups.length){possible=true;return}for(let z of groups[i].opts){if(z.polys.some(p=>prior.some(q=>cross(p,q))))continue;rec(i+1,prior.concat(z.polys));if(possible)return}}rec(0,[]);if(!possible)return {jointMeanSupport:{groups:groups.map(g=>({i:g.i,options:g.opts.map(z=>z.m)}))}};return null}
function solve(caps,poly){let count=0,prune=0,certs=[],fail=null;let suffix=Array(caps.length+1).fill(0);for(let i=caps.length-1;i>=0;i--)suffix[i]=suffix[i+1]+caps[i].h;if(suffix[0]<12)return {closed:true,count,prune,certs,capacity:suffix[0]};let a=[],ks=[];function rec(i,k){if(k>12||k+suffix[i]<12)return true;if(k===12){count++;let ids=a.map(v=>caps.indexOf(v)),sc=poly.sat.find(s=>ks[ids.indexOf(s.i)]===s.h&&s.forbidden.every(f=>f.some(j=>ids.includes(j))));let cut=sc?{saturation:sc.i}:supportCut(caps,poly,ids,ks)||cutFor(a,ks);if(cut){prune++;certs.push({ks:ks.slice(),ids:a.map(v=>caps.indexOf(v)),cut});return true}fail={ids:a.map(v=>caps.indexOf(v)),ks:ks.slice()};return false}if(i===caps.length)return true;for(let j=Math.min(caps[i].h,12-k);j>=0;j--){if(j){a.push(caps[i]);ks.push(j);let pair=false;for(let z=0;z<a.length-1;z++){let cut=poly.conflicts.has(caps.indexOf(a[z])+','+i)?{poly:true}:cutFor([a[z],caps[i]],[ks[z],j]);if(cut){pair=true;prune++;certs.push({ids:[caps.indexOf(a[z]),i],ks:[ks[z],j],cut});break}}if(!pair&&!rec(i+1,k+j))return false;a.pop();ks.pop()}else if(!rec(i+1,k))return false}return true}let closed=rec(0,0);return {closed,count,prune,certs:closed?certs:[],capacity:suffix[0],fail}}
let out=[],tests=0;for(let rep of reps){let D=[...S,...rep.extra],dk=new Set(D.map(key)),rows=R.filter(r=>!dk.has(key(r))).map(r=>({row:r,rhs:1})),vs=[...V.values()].filter(v=>v.bad.every(k=>dk.has(k))&&rank(v.act.filter(r=>!dk.has(key(r))))===5),all=[...centers(D),...kcuts(D)],best=null;let trials=[];for(let m=0;m<(1<<all.length);m++){let cuts=all.filter((_,i)=>m&(1<<i));let w=vs,rs=rows.slice();for(let c of cuts){w=clip(w,rs,c);rs.push(c)}let caps=capList(w,D,cuts);let poly=pairPoly(caps,vs,w,rows,rs,D),z=solve(caps,poly);tests++;trials.push({m,redundant:caps.redundant,capacity:z.capacity,fail:z.fail,prune:z.prune,changed:poly.changed,conflicts:poly.conflicts.size});if(z.closed){let audit=auditCartesian(caps,poly);best={m,cuts,caps,redundant:caps.redundant,audit,poly:{conflicts:[...poly.conflicts],changed:poly.changed,sat:poly.sat,sizes:poly.sizes},...z};break}}out.push({previousIndex:rep.previousIndex,extra:rep.extra,count:rep.normalizedCount,best,trials})}return {tests,closed:out.filter(x=>x.best).length,normalizedClosed:out.filter(x=>x.best).reduce((s,x)=>s+x.count,0),out}
}




module.exports=multi;
