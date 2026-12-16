// Source-linked orchestration only; not a proof or native receipt.
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {execFileSync} from "node:child_process";
import {join} from "node:path";
function planShards(src,A,B,compact){
 const ok=(x,m)=>{if(!x)throw Error(m)};
 const d=new Function(A.code.extractor.text.replace("export {extractR3};","return {extractR3,b85,inflateZlib};"))(),i=src.indexOf("\nPRICE_DATA = ("),j=src.indexOf("\n)",i);ok(i>=0&&j>i,"source");
 const groups=JSON.parse(d.inflateZlib(d.b85(Array.from(src.slice(i,j).matchAll(/b"([^"]*)"/g),m=>m[1]).join("")))),profiles=d.extractR3(src),D=JSON.parse(A.code.dispatch.text),C=JSON.parse(compact.match(/^const compact=(\{.*\});$/m)[1]);
 ok(D.candidate==="4378/3125"&&C.candidate===D.candidate&&groups.length===10&&profiles.length===28,"scope");
 const edits=new Map(C.changes.map(x=>[[x.group,x.index,x.id].join("/"),x])),expected=new Map(B.expected.map(x=>[x.key,x])),seen=new Set(),tasks=new Map(),analytic=[];
 function cellCount(g){let m=String(g.step).match(/^(\d*)(?:\.(\d+))?$/);ok(m,"step");let a=BigInt((m[1]||"0")+(m[2]||"")),b=10n**BigInt((m[2]||"").length),nt=Number(g.nt);ok(a>0n&&8n*b%a===0n&&Number.isSafeInteger(nt)&&nt>0&&nt%2===0,"grid");return Number(8n*b/a)*nt}
 for(let [route,count] of Object.entries({direct:1957,reflected:231,analytic:16,donor:2})){ok(D.routes[route].length===count,"count");for(let key of D.routes[route]){
  ok(/^\d+\/\d+\/\d+$/.test(key)&&!seen.has(key),"key");seen.add(key);let [g,i,p]=key.split("/").map(Number);ok(groups[g]?.nodes[i]&&profiles[p]?.parent_source===g&&profiles[p]?.nodes[i],"source identity");
  if(route==="analytic"){ok(expected.has(key)&&!edits.has(key),"analytic identity");analytic.push(expected.get(key));continue}
  let wg=g,wi=i;if(route==="donor"){let l=edits.get(key)?.donor;ok(/^\d+:\d+$/.test(l||""),"donor");[wg,wi]=l.split(":").map(Number)}
  ok(groups[wg]?.nodes[wi]&&(route!=="reflected"||g===7),"weight locator");let task=(route==="reflected"?"reflected":"direct")+"/"+wg+"/"+wi,cells=cellCount(groups[wg]);if(!tasks.has(task))tasks.set(task,{task,cells,roots:[]});tasks.get(task).roots.push({key,route,task,cells});
 }}
 ok(seen.size===2206&&tasks.size===938&&analytic.length===16&&expected.size===16,"union");
 const N=Math.ceil(tasks.size/24),shards=Array.from({length:N},(_,i)=>({id:"shard-"+String(i+1).padStart(2,"0"),tasks:[],cells:0,roots:[]}));
 for(const t of [...tasks.values()].sort((a,b)=>b.cells-a.cells||(a.task<b.task?-1:1))){let s=shards.filter(s=>s.tasks.length<24).sort((a,b)=>a.cells-b.cells||a.tasks.length-b.tasks.length||(a.id<b.id?-1:1))[0];ok(s,"capacity");s.tasks.push(t.task);s.cells+=t.cells;s.roots.push(...t.roots)}
 for(const s of shards){s.mode="--keys="+s.roots.map(r=>r.key).join(",");s.minors=13*s.roots.length;s.dominance=6*s.roots.length}
 ok(new Set(shards.flatMap(s=>s.tasks)).size===938&&shards.flatMap(s=>s.roots).length===2190,"partition");
 return {stage:"C",candidate:D.candidate,sourceBlob:A.sourceBlob,sourceSHA256:A.sourceSHA256,physicalRoots:2190,analyticRoots:16,weightTasks:938,totalCells:shards.reduce((a,s)=>a+s.cells,0),shards,analytic}
}
function audit(plan,physical,analytic){
 const ok=(v,m)=>{if(!v)throw Error(m)},pos=s=>typeof s==="string"&&/^[1-9]\d*$/.test(s);
 const pre=(r,m)=>ok(r&&r.stage==="C"&&r.candidate===plan.candidate&&r.mode===m&&r.counts?.roots===2206&&r.counts.increases===7&&r.counts.decreases===2&&r.counts.analytic===16&&r.counts.weightTasks===938&&r.coverPlanMatched===true&&r.fullTheorem===false&&r.nativeReceipt===null,"preflight scope");
 ok(physical.length===plan.shards.length,"shard count");let roots=new Set(),tasks=new Set(),cells=0,minors=0,dominance=0;
 for(const s of plan.shards){let matches=physical.filter(x=>x.id===s.id);ok(matches.length===1,"shard identity");let x=matches[0];pre(x.preflight,s.mode);pre(x.result,s.mode);ok(x.rows.length===s.roots.length,"row count");let local=new Set(),c=0;
  for(let i=0;i<s.roots.length;i++){let r=x.rows[i],e=s.roots[i];ok(r.key===e.key&&r.route===e.route&&r.task===e.task&&r.cells===e.cells&&!roots.has(r.key),"root identity");ok(r.positiveMinors===13&&r.dominance===6&&r.strictNoAllowance===true&&r.loweredCapRefuted===true&&pos(r.finalMinor),"reported gate");let fresh=!local.has(r.task);ok(r.fresh===fresh,"fresh identity");if(fresh){ok(!tasks.has(r.task),"duplicate task");local.add(r.task);tasks.add(r.task);c+=r.cells}roots.add(r.key)}
  ok(local.size===s.tasks.length&&s.tasks.every(t=>local.has(t))&&c===s.cells,"task coverage");let z=x.result;ok(z.allSelectedPriceChecks===false&&z.weightTasks===s.tasks.length&&z.physicalCells===c&&z.positiveMinors===s.minors&&z.dominance===s.dominance&&z.analyticCount===0&&z.momentExecuted===false,"summary");cells+=c;minors+=s.minors;dominance+=s.dominance
 }
 pre(analytic.preflight,"--analytic");pre(analytic.result,"--analytic");ok(analytic.rows.length===16&&new Set(analytic.rows.map(r=>r.key)).size===16,"analytic count");
 for(let e of plan.analytic){let r=analytic.rows.find(r=>r.key===e.key);ok(r&&r.lo===e.lo&&r.hi===e.hi&&pos(r.lo)&&pos(r.hi)&&BigInt(r.lo)<=BigInt(r.hi)&&r.pass===true&&r.red===true&&!roots.has(r.key),"analytic identity");roots.add(r.key)}
 let z=analytic.result;ok(z.allSelectedPriceChecks===false&&z.weightTasks===0&&z.physicalCells===0&&z.positiveMinors===0&&z.dominance===0&&z.analyticCount===16&&z.momentExecuted===false,"analytic summary");
 ok(roots.size===2206&&tasks.size===938&&cells===plan.totalCells&&minors===2190*13&&dominance===2190*6,"union");return {stage:"C",candidate:plan.candidate,receiptStructureOnly:true,physicalRoots:2190,analyticRoots:16,weightTasks:938,physicalCells:cells,positiveMinorsReported:minors,dominanceReported:dominance,shards:plan.shards.length,fullTheorem:false,nativeReceipt:null,warning:"Receipt structure only; not authentication of actual process execution or independent arithmetic verification."}
}
const [mode,source,publicRepo,resultsDir]=process.argv.slice(2);
if(!["--plan","--audit"].includes(mode)||!source||!publicRepo||(mode==="--audit"&&!resultsDir))throw Error("usage: node shard-receipts.mjs --plan|--audit /lawful/verify_r3.py /public-checkout [/results]");
const hash=(b,a)=>createHash(a).update(b).digest("hex"),blob=b=>hash(Buffer.concat([Buffer.from("blob "+b.length+"\0"),b]),"sha1");
const ck=(b,h)=>{if(blob(b)!==h)throw Error("blob mismatch "+h);return b};
const p=join(publicRepo,"research-artifacts/falsifai-10b/strong/composition/s154-public");
const A=JSON.parse(ck(readFileSync(join(p,"authored-components.json")),"5c17c14398715d5c8c3bd2bc1960404988422ae3"));
const B=JSON.parse(ck(readFileSync(join(p,"analytic-components.json")),"83f8bc9fc2ea820cc448a43916a851cfd62cd815"));
const bytes=ck(readFileSync(source),"7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc");
if(hash(bytes,"sha256")!=="c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2")throw Error("source digest");
const compact=ck(execFileSync("git",["-C",publicRepo,"show","62215dcff82df7748bb56e9f6e7dc66cee6f1097"],{maxBuffer:32*1024*1024}),"62215dcff82df7748bb56e9f6e7dc66cee6f1097").toString("utf8");
const plan=planShards(bytes.toString("utf8"),A,B,compact);
if(mode==="--plan")console.log(JSON.stringify(plan,null,2));
else{const json=(id,f)=>JSON.parse(readFileSync(join(resultsDir,id,f),"utf8")),read=id=>({id,preflight:json(id,"PREFLIGHT.json"),result:json(id,"RESULT.json"),rows:id==="analytic"?json(id,"ANALYTIC-RESULTS.json"):readFileSync(join(resultsDir,id,"PRICE-RESULTS.jsonl"),"utf8").trim().split("\n").map(JSON.parse)});console.log(JSON.stringify(audit(plan,plan.shards.map(s=>read(s.id)),read("analytic")),null,2))}
