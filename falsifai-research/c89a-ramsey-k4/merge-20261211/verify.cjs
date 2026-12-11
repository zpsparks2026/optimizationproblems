/* Independent sparse exact evaluator, December 11, 2026. Node >=18. */
function replay(R,books,rounds){
const n=R.length,D=1048576,BD=BigInt(D);let modes=books.flatMap(b=>b.map(m=>[[m.a,m.b,m.x],...m.tips.flatMap(([c,u,v])=>[[m.a,c,u],[m.b,c,v]])].filter(e=>e[2])));
for(const round of rounds){let used=new Set,removed=new Set,newModes=new Map;
for(const {a,b,shared,mask} of round.chosen){if(used.has(a)||used.has(b)||a===b)throw Error("overlap");used.add(a);used.add(b);
let A=new Set(modes[a].flatMap(e=>e.slice(0,2))), B=new Set(modes[b].flatMap(e=>e.slice(0,2))),S=[...A].filter(i=>B.has(i)).sort((a,b)=>a-b);if(JSON.stringify(S)!==JSON.stringify(shared)||mask<0||mask>=2**(S.length-1))throw Error("gauge");
const g=new Map(S.map((v,i)=>[v,i===0?1:(mask>>(i-1)&1)?-1:1])),E=new Map;
const add=(a,b,x)=>{let k=Math.min(a,b)*n+Math.max(a,b);E.set(k,(E.get(k)||0)+x)};
for(let [i,j,x] of modes[a])add(i,j,x);for(let [i,j,x] of modes[b])add(i,j,x*(g.get(i)||1)*(g.get(j)||1));
newModes.set(a,[...E].filter(([k,v])=>v!==0).map(([k,v])=>[Math.floor(k/n),k%n,v]));removed.add(b);}
modes=modes.flatMap((m,i)=>removed.has(i)?[]:[newModes.get(i)||m]);if(modes.length!==round.remainingModes)throw Error("count");}
let load=new Map,cache=new Map,qTerms=0,qControls=0,triangles=0,pathPairs=0,all3=0n,all4=0n,modeTotals=[];
const checkQ=(a,b,c)=>{let sum=0n;for(let l=0;l<n;l++)sum+=BigInt(a[l])*BigInt(b[l])*BigInt(c[l])-BigInt(D-a[l])*BigInt(D-b[l])*BigInt(D-c[l]);return sum;};
function q(i,j,k){let S=[i,j,k].sort((a,b)=>a-b),key=(S[0]*n+S[1])*n+S[2];if(cache.has(key))return cache.get(key);let a=R[i],b=R[j],c=R[k],hi=0,lo=0;for(let l=0;l<n;l++){let x=a[l]*b[l],y=(D-a[l])*(D-b[l]),xh=Math.floor(x/D),yh=Math.floor(y/D);hi+=xh*c[l]-yh*(D-c[l]);lo+=(x-xh*D)*c[l]-(y-yh*D)*(D-c[l]);}
if(!Number.isSafeInteger(hi)||!Number.isSafeInteger(lo))throw Error("unsafe sum");let res=BigInt(hi)*BD+BigInt(lo);if(cache.size%401===0){if(res!==checkQ(a,b,c))throw Error("q mismatch");qControls++}cache.set(key,res);qTerms+=n;return res;}
const C=(i,k,j,l)=>BigInt(R[i][k]*R[j][l]+(D-R[i][k])*(D-R[j][l]));
for(const es of modes){let adj=new Map();for(const [i,j,x] of es){if(i===j||!Number.isSafeInteger(x)||!x)throw Error("invalid edge");let key=Math.min(i,j)*n+Math.max(i,j);load.set(key,(load.get(key)||0)+Math.abs(x));if(!adj.has(i))adj.set(i,new Map);if(!adj.has(j))adj.set(j,new Map);if(adj.get(i).has(j))throw Error("duplicate");adj.get(i).set(j,BigInt(x));adj.get(j).set(i,BigInt(x));}
let t=0n,u=0n;for(let [i,N] of adj)for(let [j,x] of N)if(i<j)for(let [k,y] of adj.get(j))if(j<k&&N.has(k)){t+=24n*x*y*N.get(k)*q(i,j,k);triangles++}
let paths=new Map;for(let [j,N] of adj){let vs=[...N].sort((a,b)=>a[0]-b[0]);for(let a=0;a<vs.length;a++)for(let b=a;b<vs.length;b++){let [i,x]=vs[a],[k,y]=vs[b],key=i*n+k;if(!paths.has(key))paths.set(key,[]);paths.get(key).push([j,x*y]);}}
for(let [key,P] of paths){let i=Math.floor(key/n),k=key%n,v=0n;for(let a=0;a<P.length;a++)for(let b=a;b<P.length;b++){let [j,x]=P[a],[l,y]=P[b];v+=(a===b?1n:2n)*x*y*C(i,k,j,l);pathPairs++;}u+=3n*(i===k?1n:2n)*v;}
all3+=t;all4+=u;modeTotals.push({cubic:String(t),quartic:String(u)});}
let minSlack=Infinity,tight=0;for(let [key,v] of load){let i=Math.floor(key/n),j=key%n,s=Math.min(R[i][j],D-R[i][j])-v;if(s<0)throw Error("capacity");minSlack=Math.min(minSlack,s);if(!s)tight++}
return {modes:modes.length,capacityKeys:load.size,minSlack,tight,triangles,qKeys:cache.size,qTerms,qControls,pathPairs,cubic:String(all3),quartic:String(all4),delta:String(all3+all4),modeTotals};}

const fs=require('fs'),path=require('path'),zlib=require('zlib'),crypto=require('crypto');
function need(x,m){if(!x)throw Error(m);}
const [matrix,bookDir,scheduleFile,baseResult]=process.argv.slice(2);
const raw=fs.readFileSync(matrix), hash=x=>crypto.createHash('sha256').update(x).digest('hex');
const basePin='c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e';
need(hash(raw)===basePin,'base SHA256');
const W=JSON.parse(zlib.gunzipSync(raw)),R=W.red_probability_numerators;
need(W.edge_probability_denominator===1048576&&W.block_weights.length===3840&&W.block_weights.every(x=>x===1)&&R.length===3840&&R.every(r=>r.length===3840),'base geometry');
for(let i=0;i<3840;i++)for(let j=0;j<3840;j++)need(Number.isSafeInteger(R[i][j])&&R[i][j]>=0&&R[i][j]<=1048576&&R[i][j]===R[j][i],'base symmetry/range');
const pins=["f2ccb3fad23deb839ec0f3a39300686e254b2fbec0a4b17e33d05e8e492bfde6","9e886958ce5c6fc9be475533aae38649c19458479a61e5aecab280485955bceb","35955ecde9303b077af30f9218d9000d1f4b71310f56d872e61b8372d0d47213","9be39ec7e955d1cd6a7235d947ea1e7bb5a85c4b40bc3d6b00fb547e81fe14fe","868246556670185bef5138655be87b628fbf92aa4c203d1790c13aa358d209a2","2dda1dc8a349885a0ec5cd5c3ea29bc47dae5ecc54b1aa02671d4f6cbcc24272","e6122b3d67cd3767e31e9d672d22cc71dd053ae0c5f7ecc5aaecafd3f053b714","ec322e08687d529b6f50c161fee7ab3684bb686405a5b023ee89558daee79d31"];
const books=Array.from({length:8},(_,i)=>{const b=fs.readFileSync(path.join(bookDir,'book_witness_'+i+'.json'));need(hash(b)===pins[i],'book hash '+i);return JSON.parse(b);});
const schedule=JSON.parse(fs.readFileSync(scheduleFile));need(schedule.length===4,'round count');
const result=replay(R,books,schedule);
const base=JSON.parse(fs.readFileSync(baseResult)), H=3840n**4n*1048576n**6n;
need(base.base_sha256===basePin&&base.aut_sha256==='37826c5a19b345c332c3c7c570da2d58328b0b78f8bd0b426af63463ad1d4fa7'&&BigInt(base.H)===H,'base result provenance');
let S=0n;for(let color of ['red','blue']){let rows=base[color].per_orbit;need(rows.length===128&&new Set(rows.map(r=>r[0])).size===128&&rows.reduce((s,r)=>s+r[1],0)===3840,'base orbit coverage');let t=rows.reduce((s,r)=>s+BigInt(r[1])*BigInt(r[2]),0n);need(t===BigInt(base[color].S),'base orbit total');S+=t;}
const N=S+BigInt(result.delta);need(result.modes===216&&result.capacityKeys===47320&&result.cubic==='-227527027408866611598176321001402051877440'&&result.quartic==='31562854890760262805374067738511238577744'&&N===8710655458626912557398826228537091205669028464144n,'endpoint mismatch');
console.log(JSON.stringify({...result,numerator:String(N),denominator:String(H)},null,2));
