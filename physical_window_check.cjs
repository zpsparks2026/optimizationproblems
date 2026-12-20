// Replay: node physical_window_check.cjs TABLES.json CERT.json
// Obtain original files independently at the pinned upstream commit. Do not redistribute.
const fs=require('fs'),crypto=require('crypto');
const read=(p,sha)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha256').update(b).digest('hex')!==sha)throw Error('source digest');return JSON.parse(b)};
const t=read(process.argv[2],"d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f"),c=read(process.argv[3],"7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17");
const pop=n=>n.toString(2).replace(/0/g,"").length;
const E=new Map();for(const [i,[side,s,arms]] of t.stars.entries())for(const d of arms){const p=s-side*(1<<d);if(E.has(`${p}:${d}`))throw Error("duplicate");E.set(`${p}:${d}`,i)}for(const [s,d,i,j,w] of c.extra_base){if(E.has(`${s}:${d}`))throw Error("duplicate extra");E.set(`${s}:${d}`,`${i}/${j}`)}
const lookup=(P,d)=>{const a=[...P].sort((a,b)=>a-b);const start=a.length===4?0:a[a.length-5]+1;const tail=a.slice(-4);if(d<start||d>=start+9||tail.some(v=>v>=start+9))return null;const s=tail.reduce((u,v)=>u+(1<<(v-start)),0);return E.get(`${s}:${d-start}`)??null};
const range=n=>Array.from({length:n},(_,i)=>i);
const expected=[["R",-4,-3,18,null],["R",-3,-2,16,null],["R",-2,1,1,null],["L",-2,-1,18,null],["L",-1,0,64,null],["L",0,3,69,null]];
const results=[];for(const k of [8,9,10,12,16,24]){let ans=[];for(const mode of ["R","L"]){const P=new Set(mode==="R"?[...range(k-1),k+1]:[...range(k-2),k+1,k+4]);const vals=mode==="R"?[...P]:range(k+10).filter(a=>!P.has(a));for(const a of vals)for(const b of vals)if(a<b){let A=mode==="R"?new Set([...P].filter(v=>v!==a&&v!==b)):new Set([...P,a]);let B=mode==="R"?A:new Set([...P,b]);const one=lookup(A,mode==="R"?a:b),two=lookup(B,mode==="R"?b:a);if(one!==null)ans.push([mode,a-k,b-k,one,two]);}}if(JSON.stringify(ans)!==JSON.stringify(expected))throw Error('intersection');results.push({k,ans})}
const L=t.layers.map(ls=>ls.map(([p,d,h])=>({p,d,h,q:p|(1<<d)})));let errs=[];const sum=L.flat().reduce((s,x)=>s+(1n<<BigInt(40-x.h)),0n);for(const ls of L){if(new Set(ls.map(x=>x.p)).size!==ls.length||new Set(ls.map(x=>x.q)).size!==ls.length)errs.push("endpoint");for(const x of ls){const rows=range(14).filter(i=>x.p&(1<<i));const h=rows.reduce((s,v,i)=>s+v-i,0)+x.d+1-pop(x.p&((1<<x.d)-1));if(h!==x.h)errs.push("weight");for(const y of ls)if((y.p&x.q)===y.p)for(const z of ls)if((z.p&y.q)===z.p&&(x.p&z.q)===x.p&&(x!==y||y!==z))errs.push("cycle")}}
let adjacent=0;for(const lo of L[0])for(const hi of L[1]){let p=(hi.p<<1)|1,d=hi.d+1;if(lo.q===p)errs.push("adjacent upper");if((lo.p&p)===lo.p){adjacent++;const a=Math.log2(p^lo.p);if(d>=a)errs.push("adjacent added row")}}
if(E.size!==423||errs.length||adjacent!==129||sum!==95437n*(1n<<24n))throw Error("guard");
console.log(JSON.stringify({edges:E.size,intersections:results,guard:{errors:errs,adjacent,dyadicWeightEqual:true}},null,2));
