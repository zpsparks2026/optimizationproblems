'use strict';
// Ordinary computational replay logistics; this is not a proof or native receipt.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {execFileSync,spawnSync}=require('node:child_process');
const here=__dirname,sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const need=(v,m)=>{if(!v)throw Error(m)};
const exact=(a,b,m)=>need(a===b,m);
const L='3655185507559476189842074227/1125899906842624000000000000';
const density='68093257921590106517501171717303432524038999786879392919136849933915199488/108459113804000275874133590596824685032963906082645421489568660241669921875';
const exterior='568960969752114499312534261/1348086439617897110040000000000';
const upper='627824214429/1000000000000';
const wmargin='687187820156070049996022701327335667975398303077221/6871947673600000000000000000000000000000000000000000000000000000';
const pairKeys=['far','low','inner','large','blend'];
function plan(pins){
 const tasks=['psd','diagonal','onebody','assembly','exterior'].map(stage=>({key:stage,stage,filter:null}));
 for(const filter of pairKeys)tasks.push({key:'pair-'+filter,stage:'pair',filter});
 need(pins.families.length===30,'30 typed families');
 for(const {family,scope} of pins.families){
  need(/^[A-Za-z0-9_.-]+$/.test(family)&&scope[1]+scope[2]===scope[0],'typed scope');
  const [n,a,w]=scope;need([25,26].includes(n)&&Number.isInteger(a)&&Number.isInteger(w)&&a>=0&&w>=0,'typed cardinality');
  let count=0;for(const k of [2,3])for(let i=0;i<=k;i++)if(i<=a&&k-i<=w)count++;
  tasks.push({key:'typed-'+family,stage:'typed',filter:family,count});
 }
 for(const filter of ['binding','extension'])tasks.push({key:'typed-'+filter,stage:'typed',filter,count:7});
 need(tasks.length===42&&new Set(tasks.map(t=>t.key)).size===42,'42 distinct shards');
 need(tasks.reduce((a,t)=>a+(t.count||0),0)===206,'206 typed signs');return tasks;
}
function result(t,j,revision){
 exact(j.source,revision,'source revision');exact(j.stage,t.stage,'stage');exact(j.filter,t.filter,'filter');
 need(j.results&&Object.keys(j.results).length===1&&Object.hasOwn(j.results,t.stage),'result scope');
 let x=j.results[t.stage];need(x&&typeof x==='object','result object');
 const eq=(k,v)=>exact(x[k],v,t.key+' '+k),posint=v=>Number.isSafeInteger(v)&&v>0;
 if(t.stage==='psd'){eq('blocks',69);eq('positiveMinors',2875)}
 if(t.stage==='diagonal'){eq('original',10);eq('tight',4);eq('total',14)}
 if(t.stage==='onebody'){eq('families',38);eq('endpoints',152);eq('minimumMargin',wmargin)}
 if(t.stage==='assembly'){eq('L',L);eq('density',density);eq('checks',32316);eq('strip',15485)}
 if(t.stage==='exterior'){eq('q',exterior);eq('upper',upper);eq('checks',50)}
 if(t.stage==='pair'){
  need(Object.keys(x).length===1&&Object.hasOwn(x,t.filter),'pair family');let z=x[t.filter];
  need(posint(z.visited)&&posint(z.leaves)&&z.visited===2*z.leaves-1,'closed pair accounting');
  need(typeof z.minMargin==='string'&&/^\d+$/.test(z.minMargin),'nonnegative pair margin');return {pairNodes:z.visited};
 }
 if(t.stage==='typed'){eq('count',t.count);need(posint(x.nodes)&&x.nodes>=t.count,'typed nodes');return {typedSigns:x.count,typedNodes:x.nodes}}
 return {};
}
const git=(dir,args)=>execFileSync('git',['-C',dir,...args],{encoding:'utf8'}).trim();
function context(upstream,pins){
 const source=git(upstream,['rev-parse','HEAD']);exact(source,pins.revision,'upstream checkout HEAD');
 const commit=git(here,['rev-parse','HEAD']);need(!git(here,['status','--porcelain','--untracked-files=no','--','.']),'dirty package');
 return {source,commit,manifest:sha(fs.readFileSync(path.join(here,'PACKAGE_FILES.json'))),dispatcher:sha(fs.readFileSync(path.join(here,'replay_all.cjs'))),collector:sha(fs.readFileSync(__filename)),node:process.version,git:execFileSync('git',['--version'],{encoding:'utf8'}).trim()};
}
function checkMeta(m,t,ctx,stdout,stderr){
 for(const k of ['source','commit','manifest','dispatcher','collector'])exact(m[k],ctx[k],'receipt '+k);
 exact(m.key,t.key,'receipt key');exact(m.stage,t.stage,'receipt stage');exact(m.filter,t.filter,'receipt filter');
 exact(m.exit,0,'exit code');exact(m.signal,null,'signal');exact(m.stdoutSha256,sha(stdout),'stdout hash');exact(m.stderrSha256,sha(stderr),'stderr hash');
 need(typeof m.node==='string'&&typeof m.git==='string'&&typeof m.started==='string'&&typeof m.finished==='string','environment/times');
 need(Number.isFinite(Date.parse(m.started))&&Number.isFinite(Date.parse(m.finished))&&Date.parse(m.finished)>=Date.parse(m.started),'receipt chronology');
 return result(t,JSON.parse(stdout.toString('utf8')),ctx.source);
}
function fixture(t,revision){
 let x={};if(t.stage==='psd')x={blocks:69,positiveMinors:2875};if(t.stage==='diagonal')x={original:10,tight:4,total:14};
 if(t.stage==='onebody')x={families:38,endpoints:152,minimumMargin:wmargin};if(t.stage==='assembly')x={L,density,checks:32316,strip:15485};if(t.stage==='exterior')x={q:exterior,upper,checks:50};
 if(t.stage==='pair')x={[t.filter]:{visited:3,leaves:2,minMargin:'0'}};if(t.stage==='typed')x={count:t.count,nodes:t.count};
 return {source:revision,stage:t.stage,filter:t.filter,results:{[t.stage]:x}};
}
function selftest(pins){
 const ts=plan(pins),ctx={source:pins.revision,commit:'test-commit',manifest:'test-manifest',dispatcher:'test-dispatcher',collector:'test-collector',node:'test-node',git:'test-git'};let ok=0,bad=0;
 const negative=fn=>{let rejected=false;try{fn()}catch{rejected=true}need(rejected,'mutation accepted');bad++};
 for(const t of ts){const j=fixture(t,ctx.source),out=Buffer.from(JSON.stringify(j)),err=Buffer.from('synthetic');const m={...ctx,key:t.key,stage:t.stage,filter:t.filter,exit:0,signal:null,stdoutSha256:sha(out),stderrSha256:sha(err),started:'2026-12-12T00:00:00Z',finished:'2026-12-12T00:00:01Z'};checkMeta(m,t,ctx,out,err);ok++;
  negative(()=>checkMeta({...m,exit:1},t,ctx,out,err));negative(()=>checkMeta({...m,source:'bad'},t,ctx,out,err));negative(()=>checkMeta(m,t,ctx,Buffer.concat([out,Buffer.from(' ')]),err));negative(()=>result(t,{...j,filter:'wrong'},ctx.source));negative(()=>result(t,{...j,results:{}},ctx.source));
 }
 const a=ts.find(t=>t.stage==='assembly');negative(()=>{let j=fixture(a,ctx.source);j.results.assembly.density='0';result(a,j,ctx.source)});
 const p=ts.find(t=>t.stage==='pair');negative(()=>{let j=fixture(p,ctx.source);j.results.pair[p.filter].leaves=1;result(p,j,ctx.source)});
 const y=ts.find(t=>t.stage==='typed');negative(()=>{let j=fixture(y,ctx.source);j.results.typed.count++;result(y,j,ctx.source)});
 console.log(JSON.stringify({syntheticFixtures:ok,mutationsRejected:bad,scope:'collector consistency tests ONLY; no mathematical or native execution'},null,2));
}
function main(){
 const pins=require('./SOURCE_PINS.json'),ts=plan(pins),[mode,upstream,outdir,key]=process.argv.slice(2);
 if(mode==='plan'){console.log(JSON.stringify(ts,null,2));return}if(mode==='selftest'){selftest(pins);return}
 need(['run','verify'].includes(mode)&&upstream&&outdir,'usage: node replay_shards.cjs plan|selftest|run UPSTREAM OUTDIR KEY|verify UPSTREAM OUTDIR');
 const ctx=context(upstream,pins),dir=path.resolve(outdir);need(dir!==here&&!dir.startsWith(here+path.sep),'store reports outside package');
 const file=(t,suffix)=>path.join(dir,t.key+suffix);
 if(mode==='run'){
  const t=ts.find(x=>x.key===key);need(t,'unknown shard');fs.mkdirSync(dir,{recursive:true});
  const o=file(t,'.stdout.json'),e=file(t,'.stderr.log'),m=file(t,'.receipt.json');
  need(![o,e,m].some(fs.existsSync),'existing output: preserve it; use a new attempt directory or reconcile explicitly');
  const stdout=fs.openSync(o,'wx'),stderr=fs.openSync(e,'wx');let r,started=new Date().toISOString();
  try{r=spawnSync(process.execPath,[path.join(here,'replay_all.cjs'),path.resolve(upstream),t.stage,...(t.filter?[t.filter]:[])],{stdio:['ignore',stdout,stderr]})}finally{fs.closeSync(stdout);fs.closeSync(stderr)}
  const meta={...ctx,key:t.key,stage:t.stage,filter:t.filter,exit:r.status,signal:r.signal??null,error:r.error?.message??null,started,finished:new Date().toISOString(),stdoutSha256:sha(fs.readFileSync(o)),stderrSha256:sha(fs.readFileSync(e))};
  fs.writeFileSync(m,JSON.stringify(meta,null,2)+'\n',{flag:'wx'});checkMeta(meta,t,ctx,fs.readFileSync(o),fs.readFileSync(e));console.log(JSON.stringify(meta,null,2));return;
 }
 const receipts=fs.readdirSync(dir).filter(x=>x.endsWith('.receipt.json'));need(receipts.length===ts.length,'missing or extra shard receipts');
 let sums={shards:0,pairNodes:0,typedSigns:0,typedNodes:0};for(const t of ts){let m=JSON.parse(fs.readFileSync(file(t,'.receipt.json'),'utf8')),v=checkMeta(m,t,ctx,fs.readFileSync(file(t,'.stdout.json')),fs.readFileSync(file(t,'.stderr.log')));sums.shards++;for(const [k,n] of Object.entries(v))sums[k]+=n}
 need(sums.shards===42&&sums.typedSigns===206,'coverage');console.log(JSON.stringify({context:ctx,...sums,L,density,exterior,upper,scope:'sharded report integrity and exact expected-output checks; not independent proof, native admission, Governor disposition, or execution provenance authentication'},null,2));
}
if(require.main===module)main();
module.exports={plan,result,checkMeta,selftest};
