// Conditional, source-linked exact component reconstruction. No upstream raw arrays in this package.
import {readFileSync,writeFileSync,mkdirSync,appendFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {execFileSync} from "node:child_process";
import {join} from "node:path";
const reconstruct=function(src,extractor,compact,dispatch,witnesses){
 const req=(v,m)=>{if(!v)throw Error(m)};
 const dec=new Function(extractor.replace("export {extractR3};","return {extractR3,b85,inflateZlib};"))();
 const profiles=dec.extractR3(src),i=src.indexOf("\nPRICE_DATA = ("),j=src.indexOf("\n)",i);req(i>=0&&j>i,"source recipe section");
 const groups=JSON.parse(dec.inflateZlib(dec.b85(Array.from(src.slice(i,j).matchAll(/b"([^"]*)"/g),m=>m[1]).join(""))));
 const c=JSON.parse(compact.match(/^const compact=(\{.*\});$/m)[1]),changes=new Map(c.changes.map(x=>[[x.group,x.index,x.id].join("/"),x]));
 let entries=[],analyticEntries=new Map(),screens={};
 for(const [route,keys] of Object.entries(dispatch.routes))for(const key of keys){const [group,index,profile]=key.split("/").map(Number),g=groups[group];req(g?.nodes[index]&&profiles[profile]?.parent_source===group,"source key "+key);entries.push({key,group,index,profile,grid:[g.step,g.nt],donor:route==="donor"?changes.get(key)?.donor:null})}
 for(const w of witnesses){const rows=w.rows.map(x=>{const pr=profiles[x.id],key=[x.group,x.index,x.id].join("/"),[node,cap]=pr.nodes[x.index];req(w.keys.includes(key)&&dispatch.routes.analytic.includes(key),"analytic selection");const ek=[x.group,x.index].join("/");if(!analyticEntries.has(ek))analyticEntries.set(ek,{group:x.group,index:x.index,prices:[]});analyticEntries.get(ek).prices.push({id:x.id,node,cap,penalty:pr.transfer?"0.74":"0.7414"});/* Negative selection sentinels, not measured margins. The exact driver establishes the margin. */return {...x,s:node,node,cap,gap:-1,gapWithTaylor:-1}});screens[w.screenOrigin]=w.fn==="exactTaylor"?{results:rows}:{result:rows}}
 return {manifest:{candidate:dispatch.candidate,entries},analyticManifest:{entries:[...analyticEntries.values()]},screens};
};
const [source,publicRepo,out,mode]=process.argv.slice(2);
const req=(v,m)=>{if(!v)throw Error(m)};
req(process.argv.length===6&&(mode==="--preflight"||mode==="--analytic"||mode==="--execute-all"||mode.startsWith("--keys=")),"usage: node reconstruct.mjs /lawful/verify_r3.py /public-checkout /new-output --preflight");
const hash=(b,a)=>createHash(a).update(b).digest("hex"),blob=b=>hash(Buffer.concat([Buffer.from("blob "+b.length+"\0"),b]),"sha1"),checked=(b,sha)=>{req(blob(b)===sha,"blob "+sha);return b};
const load=(name,sha)=>JSON.parse(checked(readFileSync(new URL(name,import.meta.url)),sha).toString("utf8"));
const A=load("./authored-components.json","5c17c14398715d5c8c3bd2bc1960404988422ae3"),B=load("./analytic-components.json","83f8bc9fc2ea820cc448a43916a851cfd62cd815");
const bytes=checked(readFileSync(source),A.sourceBlob);req(hash(bytes,"sha256")===A.sourceSHA256,"source SHA256");const src=bytes.toString("utf8");
for(const x of [...Object.values(A.code),...B.witnesses.map(w=>w.driver)])checked(Buffer.from(x.text),x.sha);
const code=Object.fromEntries(Object.entries(A.code).map(([k,v])=>[k,v.text])),dispatch=JSON.parse(code.dispatch);
const publicBlob=sha=>checked(execFileSync("git",["-C",publicRepo,"show",sha],{maxBuffer:32*1024*1024}),sha);
const publicPins={"prepare.mjs":"62215dcff82df7748bb56e9f6e7dc66cee6f1097","build-plan.mjs":"63dfe0501e1b964694f2f6c0a62e06e762f0b492","PINS.json":"9351fd99038f43df9f9eaf535baa2086ea30ddf4","moment_transfer.py":"76638d9d761ecfa3efa9327721281aeb5c216cd2"};
const compact=publicBlob(publicPins["prepare.mjs"]).toString("utf8");
const rec=reconstruct(src,code.extractor,compact,dispatch,B.witnesses);
const bridge=new Function(code.bridge.replace("export {bindPlan,replayBridge};","return {bindPlan,replayBridge};"))(),plan=bridge.bindPlan(src,code.extractor,compact,dispatch,rec.manifest);
const specs=B.witnesses.map(w=>({driver:w.driver.sha,screen:w.screenOrigin,fn:w.fn,keys:w.keys,precision:w.precision})),adapter="const specs="+JSON.stringify(specs)+";\nconst expected="+JSON.stringify(B.expected)+";\nconst key=";
const bind=new Function(code.analyticBinding.replace("export {bindAnalytic};","return bindAnalytic;"))(),analytic=bind(plan,adapter,rec.analyticManifest,rec.screens);
mkdirSync(out);const tmp=join(out,"cover-driver");mkdirSync(tmp);for(const [name,sha] of Object.entries(publicPins))writeFileSync(join(tmp,name),publicBlob(sha),{flag:"wx"});
const cover=JSON.parse(execFileSync(process.execPath,[join(tmp,"prepare.mjs"),source,publicRepo,publicRepo],{maxBuffer:32*1024*1024}));
req(cover.candidate==="4378/3125"&&cover.minStrictSlack==="445731151101451/21890000000000000000000000"&&cover.rows.length===2206,"cover scope");
const map=new Map(cover.rows.map(x=>[x.key,x]));req(map.size===2206,"cover duplicate");
for(const r of plan.rows){const c=map.get(r.key);req(c&&c.group===r.group&&c.index===r.index&&c.profile===r.profile&&c.point===r.node&&c.cap===r.cap&&c.originalCap===r.originalCap&&c.originalScale===r.originalScale&&c.scale===r.lambda&&c.weightGroup===r.weightGroup&&c.weightIndex===r.weightIndex&&c.route===(r.route==="donor"?"donor":"original"),"cover/root mismatch "+r.key);map.delete(r.key)}
req(map.size===0&&analytic.roots===16&&plan.counts.weightTasks===938,"full plan");
const report={stage:"C",candidate:"4378/3125",mode,counts:plan.counts,coverPlanMatched:true,fullTheorem:false,nativeReceipt:null};
writeFileSync(join(out,"PREFLIGHT.json"),JSON.stringify(report,null,2),{flag:"wx"});
if(mode==="--preflight"){console.log(JSON.stringify(report));process.exit(0)}
const seen=new Set(),cache=new Map();let physicalCells=0,positiveMinors=0,dominance=0;
if(mode!=="--analytic"){const gate=new Function(code.gate.replace("export {commonCap};","return commonCap;"))(),physical=plan.rows.filter(r=>r.route!=="analytic"),keys=mode==="--execute-all"?physical.map(r=>r.key):mode.slice(7).split(",");req(keys.length>0&&new Set(keys).size===keys.length&&keys.every(k=>physical.some(r=>r.key===k)),"physical selection");for(const k of keys){const r=physical.find(x=>x.key===k),v=bridge.replayBridge(code.engine,plan.groups,plan.profiles,r,gate,cache);req(v.key===k&&!seen.has(k)&&v.loweredCapRefuted,"physical gate");seen.add(k);if(v.fresh)physicalCells+=v.cells;positiveMinors+=v.positiveMinors;dominance+=v.dominance;appendFileSync(join(out,"PRICE-RESULTS.jsonl"),JSON.stringify(v)+"\n")}}
let analyticCount=0,momentExecuted=false;
if(mode==="--analytic"||mode==="--execute-all"){const key=x=>[x.group,x.index,x.id].join("/"),scaled=(s,ceil)=>{const [n,d]=s.split("/").map(BigInt),v=n*10n**15n;req(n>=0n&&d>0n,"margin");return ((v+(ceil?d-1n:0n))/d).toString()};let rows=[];for(const w of B.witnesses){const mark="export {"+w.fn+"};",f=new Function(w.driver.text.replace(mark,"return "+w.fn+";"))(),screen=rec.screens[w.screenOrigin];const result=w.precision?f(code.extractor,src,rec.analyticManifest,screen,w.keys.map(k=>k.split("/").map(Number)),w.precision):f(code.extractor,src,rec.analyticManifest,screen);req(result.evenTaylorRed,"even Taylor control");for(const x of result.results){const [lo,hi]=x.margin15??(x.marginFloor15!==undefined?[x.marginFloor15,x.marginCeil15]:[scaled(x.marginInterval[0],false),scaled(x.marginInterval[1],true)]);rows.push({key:key(x),lo,hi,pass:x.pass,red:x.red})}}req(rows.length===16&&new Set(rows.map(x=>x.key)).size===16,"analytic coverage");for(const x of B.expected){const y=rows.find(z=>z.key===x.key);req(y&&y.pass&&y.red&&BigInt(y.lo)>0n&&y.lo===x.lo&&y.hi===x.hi&&!seen.has(x.key),"analytic result "+x.key);seen.add(x.key)}analyticCount=16;writeFileSync(join(out,"ANALYTIC-RESULTS.json"),JSON.stringify(rows,null,2),{flag:"wx"})}
if(mode==="--execute-all"){req(seen.size===2206&&cache.size===938&&plan.rows.every(r=>seen.has(r.key)),"full selected route coverage");const stdout=execFileSync("python3",["-I","-B",join(tmp,"moment_transfer.py")],{maxBuffer:32*1024*1024});writeFileSync(join(out,"MOMENT-STDOUT.txt"),stdout,{flag:"wx"});momentExecuted=true}
const result={...report,allSelectedPriceChecks:seen.size===2206,weightTasks:cache.size,physicalCells,positiveMinors,dominance,analyticCount,momentExecuted};writeFileSync(join(out,"RESULT.json"),JSON.stringify(result,null,2),{flag:"wx"});console.log(JSON.stringify(result));
