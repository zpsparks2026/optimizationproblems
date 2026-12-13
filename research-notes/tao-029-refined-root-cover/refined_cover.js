'use strict';
// Exact independent refined categorical cover. Input order in PINS.json.
function run(data,extra=[2000,2500]){
 const D=10000,Db=10000n,E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],Tidx=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]],ck=(x,s)=>{if(!x)throw Error(s)};
 const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]],V=perms([0,1,2,3]),edge=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),G=V.map(p=>E.map(([a,b])=>edge(p[a],p[b])));
 const cuts0=[-10000,-9950,-9900,-9700,-9500,-9000,-8700,-8624,-5000,-4900,0,4000,5000],cuts=[...new Set([...cuts0,...extra])].sort((a,b)=>a-b),slots=[];
 ck(cuts.every(x=>Number.isInteger(x)&&x>=-D&&x<=D/2),"cuts");
 function add(l,h,s){let flags=cuts.map(t=>+(s<=2*t)).join(''),oldflags=cuts0.map(t=>+(s<=2*t)).join(''),c=s<=-17400?2:s<=-17248?1:0,last=slots.at(-1),parents=data[0].slots.flatMap((v,i)=>v.flags===oldflags?[i]:[]);ck(parents.length===1,"parent flags");let parent=parents[0],old=data[0].slots[parent];ck(old.l<=l&&h<=old.h&&old.c===c,"parent containment");if(last&&last.flags===flags&&last.h>=l){ck(last.parent===parent&&last.c===c,"merge");last.h=h}else slots.push({l,h,flags,parent,c})}
 for(let i=0;i<cuts.length;i++){add(cuts[i],cuts[i],2*cuts[i]);if(i+1<cuts.length)add(cuts[i],cuts[i+1],cuts[i]+cuts[i+1])}
 const S=slots.length,key=v=>v.reduce((s,i)=>s*S+i,0),act=(v,g)=>g.map(i=>v[i]),groups=[0,1,2].map(c=>slots.flatMap((s,i)=>s.c===c?[i]:[]));
 // Independent symmetric angle-interval test: lower_i <= upper_j+upper_k, sum lower<=2pi.
 function tooSmall(x,y,z){x=BigInt(x);y=BigInt(y);z=BigInt(z);let t=z*Db-x*y;return t<0n&&t*t>(Db*Db-x*x)*(Db*Db-y*y)}
 function tri(a,b,c){const B=[a,b,c];for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;if(B[j].l+B[k].l>0&&tooSmall(B[j].l,B[k].l,B[i].h))return false;}return !(a.h+b.h<0&&tooSmall(a.h,b.h,c.h))}
 // Independent comparison against prior asymmetric implementation on all slot triples.
 function oldtri(a,b,c){function outside(x,y,z,sgn){x=BigInt(x);y=BigInt(y);z=BigInt(z);let t=z*Db-x*y;return (sgn>0?t>0n:t<0n)&&t*t>(Db*Db-x*x)*(Db*Db-y*y)}return !(a.l>b.h&&outside(a.l,b.h,c.l,1)||b.l>a.h&&outside(a.h,b.l,c.l,1)||a.l+b.l>0&&outside(a.l,b.l,c.h,-1)||a.h+b.h<0&&outside(a.h,b.h,c.h,-1))}
 let triangleChecks=0;const T=slots.map(a=>slots.map(b=>slots.map(c=>{let z=tri(a,b,c);ck(z===oldtri(a,b,c),"triangle disagreement");triangleChecks++;return z})));
 function graph(v){let deg=[0,0,0,0],strong=[0,0,0,0];for(let i=0;i<6;i++)if(v[i])for(let k of E[i]){deg[k]++;strong[k]+=+(v[i]===2)}return !deg.some((d,i)=>d>2||(strong[i]&&d>1))&&v.filter(Boolean).length<4&&!Tidx.some(t=>t.every(i=>v[i]))}
 let patterns=[];for(let n=0;n<729;n++){let v=E.map((_,k)=>Math.floor(n/3**k)%3);if(graph(v))patterns.push(v)}ck(patterns.length===49,"graphs");
 function trace(B,V){V=V.map(v=>v.map(BigInt));let u=Db*V.flat().reduce((s,x)=>s+x*x,0n);for(let i=0;i<6;i++){let [a,b]=E[i],c=2n*V.reduce((s,v)=>s+v[a]*v[b],0n);u+=c*BigInt(c>=0n?B[i].h:B[i].l)}return u}
 function anti(B,i){if(B[i].l!==-D||B[i].h!==-D)return false;let [a,b]=E[i],[c,d]=[0,1,2,3].filter(x=>x!==a&&x!==b),inter=(x,y)=>({l:Math.max(x.l,-y.h),h:Math.min(x.h,-y.l)}),x=inter(B[edge(a,c)],B[edge(b,c)]),y=inter(B[edge(a,d)],B[edge(b,d)]);return x.l>x.h||y.l>y.h||!tri(x,y,B[edge(c,d)])}
 const oldSlots=data[0].slots,lookup=new Map();let oldTrace=0,oldAnti=0;
 for(let i=1;i<data.length;i++)for(let r of data[i].removed){let B=r.v.map(k=>oldSlots[k]);let vv=r.z?[r.z]:r.f?[r.f,r.g]:null;if(vv){ck(trace(B,vv)===BigInt(r.upper)&&BigInt(r.upper)<0n,"old trace");oldTrace++}else{ck(anti(B,r.edge),"old anti");oldAnti++}let set=new Set();for(let j=0;j<24;j++){let k=act(r.v,G[j]).join(',');set.add(k);if(!lookup.has(k))lookup.set(k,{vv:vv?vv.map(v=>V[j].map(i=>v[i])):null,edge:vv?null:G[j].indexOf(r.edge)})}ck(set.size===r.size,"old orbit")}
 ck(oldTrace===527&&oldAnti===1&&lookup.size===9468,"old corpus");
 let raw=0,accepted=0,reps=[],fixed=Array(24).fill(0),seen=new Set(),comparisons=0;
 for(let p of patterns){let row=[];function visit(i){if(i===6){accepted++;let k=key(row);ck(!seen.has(k),"duplicate state");seen.add(k);let orbit=new Set(),m=k;for(let j=0;j<24;j++){let t=key(act(row,G[j]));m=Math.min(m,t);orbit.add(t);fixed[j]+=+(k===t);comparisons++}if(k===m)reps.push({v:row.slice(),size:orbit.size});return}for(let a of groups[p[i]]){row[i]=a;if(i===3&&!T[row[0]][row[1]][a])continue;if(i===4&&!T[row[0]][row[2]][a])continue;if(i===5&&(!T[row[1]][row[2]][a]||!T[row[3]][row[4]][a]))continue;visit(i+1)}}raw+=p.reduce((n,c)=>n*groups[c].length,1);visit(0)}
 const burnside=fixed.reduce((a,b)=>a+b,0)/24;ck(burnside===reps.length&&reps.reduce((s,r)=>s+r.size,0)===accepted,"coverage");
 for(let r of reps)for(let g of G)ck(seen.has(key(act(r.v,g))),"orbit escape");
 function det3(m){return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])}
 const minor=(M,i,j)=>det3(M.filter((_,a)=>a!==i).map(row=>row.filter((_,b)=>b!==j))),gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 let orthants=0,singular=0;
 function rankone(B){for(let t=0;t<8;t++){let sign=[1n,...[0,1,2].map(i=>t&(1<<i)?-1n:1n)],M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?Db:0n));for(let k=0;k<6;k++){let [i,j]=E[k];M[i][j]=M[j][i]=sign[i]===sign[j]?BigInt(B[k].h):-BigInt(B[k].l)}let adj=Array.from({length:4},()=>Array(4).fill(0n));for(let i=0;i<4;i++)for(let j=i;j<4;j++)adj[i][j]=adj[j][i]=((i+j)%2?-1n:1n)*minor(M,i,j);let det=M[0].reduce((s,x,j)=>s+x*adj[j][0],0n);orthants++;if(!det){singular++;continue}let nums=adj.map(row=>-row.reduce((s,x)=>s+x,0n));if(!nums.every(n=>n*det>0n))continue;for(let i=0;i<4;i++)ck(M[i].reduce((s,x,j)=>s+x*nums[j],0n)===-det,"adjugate identity");let z=nums.map((n,i)=>sign[i]*(det>0n?n:-n)),g=z.reduce(gcd,0n);z=z.map(x=>x/g);let upper=trace(B,[z]);ck(upper<0n,"fresh trace");return {z:z.map(String),upper:String(upper)}}return null}
 let inherited=0,inheritedLabelled=0,fresh=0,freshLabelled=0,antipodal=0,antipodalLabelled=0,remaining=[],witnesses=[];
 for(let r of reps){let B=r.v.map(k=>slots[k]),old=r.v.map(k=>slots[k].parent).join(','),w=lookup.get(old);if(w){ck(w.vv?trace(B,w.vv)<0n:anti(B,w.edge),"inherited transfer");inherited++;inheritedLabelled+=r.size;continue}let i=B.findIndex((_,i)=>anti(B,i));if(i>=0){antipodal++;antipodalLabelled+=r.size;witnesses.push({...r,edge:i});continue}let q=rankone(B);if(q){fresh++;freshLabelled+=r.size;witnesses.push({...r,...q});continue}remaining.push(r)}
 const remainingLabelled=remaining.reduce((s,r)=>s+r.size,0);ck(inherited+fresh+antipodal+remaining.length===reps.length&&inheritedLabelled+freshLabelled+antipodalLabelled+remainingLabelled===accepted,"partition");
 // Controls: identity, real singular box, and forbidden equicorrelation.
 ck(!rankone(Array(6).fill({l:0,h:0}))&&!rankone(Array(6).fill({l:-D/4,h:-D/4}))&&rankone(Array(6).fill({l:-D/2,h:-D/2})),"rankone controls");
 return {summary:{cuts,slotCount:S,graphPatterns:patterns.length,triangleChecks,raw,accepted,orbits:reps.length,burnside,exactActionComparisons:comparisons,inherited,inheritedLabelled,newAntipodal:antipodal,newAntipodalLabelled:antipodalLabelled,newRankOne:fresh,newRankOneLabelled:freshLabelled,orthants,singular,remainingOrbits:remaining.length,remainingLabelled,oldTrace,oldAnti,within4096:remaining.length<=4096,controls:3},slots,witnesses,remaining};
}
module.exports={run};
if(require.main===module){const fs=require('fs');const input=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));console.log(JSON.stringify(run(input),null,2));}
