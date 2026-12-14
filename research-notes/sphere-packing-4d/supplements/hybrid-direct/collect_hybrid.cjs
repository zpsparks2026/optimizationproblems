'use strict';
// Integrated ordinary computational collector, not a native admission or proof by itself.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),{execFileSync}=require('node:child_process');
const [mode,pkg0,up0,receipts0,out0]=process.argv.slice(2);
const need=(x,m)=>{if(!x)throw Error(m)};
need(['plan','verify'].includes(mode)&&pkg0&&up0,'usage: node collect_hybrid.cjs plan PUBLIC_PACKAGE UPSTREAM | verify PUBLIC_PACKAGE UPSTREAM COMMON_REPORTS NEW_OUTPUT_DIRECTORY');
const pkg=path.resolve(pkg0),up=path.resolve(up0),git=(d,...args)=>execFileSync('git',['-C',d,...args],{encoding:'utf8'}).trim();
const sha=b=>crypto.createHash('sha256').update(b).digest('hex'),blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const file=(p,h)=>{let b=fs.readFileSync(p);if(h)need(blob(b)===h,'blob mismatch '+p);return b};
const baseCommit='c7200f14eeb8d680df424b5a56ffc81bc6f5b5e1';
need(git(pkg,'rev-parse','HEAD')===baseCommit&&!git(pkg,'status','--porcelain','--untracked-files=no','--','.'),'base checkout');
let pins=JSON.parse(file(path.join(pkg,'SOURCE_PINS.json'),'8503d21ed59bd6a2688a7070ba2f2805a6cac99a'));
need(git(up,'rev-parse','HEAD')===pins.revision,'upstream pin');
const originals=require(path.join(pkg,'replay_shards.cjs'));file(path.join(pkg,'replay_shards.cjs'),'f8541f8de0b723e061ce28289fe1aba2ccaaa1d2');
const omit=['pair-large','exterior','typed-binding','typed-extension','assembly'];
const tasks=originals.plan(pins).filter(t=>!omit.includes(t.key));
need(tasks.length===37&&tasks.reduce((n,t)=>n+(t.count||0),0)===192,'retained scope');
const scripts={"verify_geometry_signs.cjs":"ab7b296410e90008ceb4b314855f273382fea701","reconstruct_geometry.cjs":"4deaecfc866f524c23352909c801b3c065f139d6","reconstruct_direct.cjs":"9e0596aca5bc8ead81c3b0f5ac1b72e026519a3d","verify_correlated_chord.cjs":"13667a138cb2acdd3224dcb53dcb00dfb3bf6723"};
for(let [f,h] of Object.entries(scripts))file(path.join(__dirname,f),h);
if(mode==='plan'){console.log(JSON.stringify({tasks,omitted:omit,positiveUniform:7,angular:33,ordinary:1,replacements:3,scope:'Plan only, no execution.'},null,2));process.exit(0)}
need(receipts0&&out0,'verify needs common report and fresh output paths');
const reports=path.resolve(receipts0),out=path.resolve(out0);
need(!fs.existsSync(out)&&!out.startsWith(pkg+path.sep)&&out!==pkg,'fresh output outside base package');
const manifest=fs.readFileSync(path.join(pkg,'PACKAGE_FILES.json'));
for(let [name,h] of Object.entries(JSON.parse(manifest)))file(path.join(pkg,name),h);
const ctx={source:pins.revision,commit:baseCommit,manifest:sha(manifest),dispatcher:sha(file(path.join(pkg,'replay_all.cjs'))),collector:sha(file(path.join(pkg,'replay_shards.cjs')))};
let counts={shards:0,typedSigns:0,pairNodes:0,typedNodes:0};
for(let t of tasks){let read=s=>file(path.join(reports,t.key+s)),m=JSON.parse(read('.receipt.json')),v=originals.checkMeta(m,t,ctx,read('.stdout.json'),read('.stderr.log'));counts.shards++;for(let [k,n] of Object.entries(v))counts[k]+=n}
need(counts.shards===37&&counts.typedSigns===192,'common receipt count');
const unused=fs.readdirSync(reports).filter(x=>x.endsWith('.receipt.json')).map(x=>x.slice(0,-13)).filter(k=>!tasks.some(t=>t.key===k));
fs.mkdirSync(out,{recursive:false});
const run=(name,args,filename)=>{let raw=execFileSync(process.execPath,[path.join(__dirname,name),...args],{maxBuffer:128*1024*1024});fs.writeFileSync(path.join(out,filename),raw,{flag:'wx'});return {value:JSON.parse(raw),sha256:sha(raw)}};
const signs=run('verify_geometry_signs.cjs',[pkg,up,'verify'],'geometry-signs.json');
need(signs.value.counts.uniform===7&&signs.value.counts.angular===33,'geometry signs');
const geom=run('reconstruct_geometry.cjs',['verify',up,path.join(out,'geometry')],'geometry-stdout.json');
need(geom.value.ordinary.certified&&!geom.value.ordinary.unresolved,'ordinary closure');
const direct=run('reconstruct_direct.cjs',[pkg,up,path.join(out,'geometry','uniform.json'),path.join(out,'geometry','ordinary-result.json')],'direct.json');
need(direct.value.result.L==='278863530999534667/85899345920000000'&&direct.value.result.strip===15485,'finite assembly');
console.log(JSON.stringify({context:ctx,counts,unused,geometrySigns:signs.value.counts,geometrySha256:geom.sha256,signSha256:signs.sha256,directSha256:direct.sha256,endpoint:direct.value.result.density,scope:'Ordinary computational receipt consistency and fresh positive geometry and replacement/finite replay. Not native receipt, human catalogue review, or Governor release.'},null,2));
