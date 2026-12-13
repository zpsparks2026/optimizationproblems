'use strict';
// Reconstruct inputs from a local checkout of the original source; do not bundle them.
const fs=require('node:fs'),path=require('node:path'),os=require('node:os'),crypto=require('node:crypto');
const {execFileSync}=require('node:child_process');
const here=__dirname, pins=require('./SOURCE_PINS.json'), wPins=require('./W_SOURCE_PINS.json');
const insist=(condition,message)=>{if(!condition)throw Error(message)};
const blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const manifest=require('./PACKAGE_FILES.json');
for(const [name,sha] of Object.entries(manifest)){
 const f=path.join(here,name);insist(blob(fs.readFileSync(f))===sha,'package blob mismatch: '+name);
 if(name.endsWith('.cjs'))execFileSync(process.execPath,['--check',f]);
}
const checkout=process.argv[2],stage=process.argv[3]||'all',filter=process.argv[4];
const stages=['psd','diagonal','onebody','pair','typed','assembly','exterior'];
if(stage==='check'){console.log(JSON.stringify({scope:'package byte and syntax checks only',files:Object.keys(manifest).length}));process.exit(0)}
insist(checkout,'usage: node replay_all.cjs UPSTREAM_CHECKOUT [check|all|psd|diagonal|onebody|pair|typed|assembly|exterior] [family or scalar key]');
insist(stage==='all'||stages.includes(stage),'unknown stage');
insist(!filter||stage==='typed'||stage==='pair','filter only with typed/pair');
const root=fs.mkdtempSync(path.join(os.tmpdir(),'tao36-'));
const run=(name,args=[])=>execFileSync(process.execPath,[path.join(here,name),...args],{encoding:'utf8',maxBuffer:128*1024*1024});
const json=(name,args)=>JSON.parse(run(name,args));
function source(p,sha){const raw=execFileSync('git',['-C',checkout,'show',pins.revision+':'+p],{maxBuffer:64*1024*1024});insist(blob(raw)===sha,'source mismatch: '+p);return raw}
function store(name,raw){const file=path.join(root,name);fs.writeFileSync(file,raw);return file}
const scalarKeys=['far','low','inner','large','blend'];
let sf={},results={};
function scalar(key){insist(scalarKeys.includes(key),'unknown scalar key');if(!sf[key]){let [p,s]=pins.sources[key];sf[key]=store(key+'.json',source(pins.root+p,s))}return sf[key]}
const readJSON=f=>JSON.parse(fs.readFileSync(f,'utf8'));
function checkPSD(){let list=scalarKeys.map(key=>({path:pins.sources[key][0],blob:pins.sources[key][1],data:readJSON(scalar(key))}));let v=json('scalar_psd.cjs',[store('psd-input.json',JSON.stringify(list))]);insist(v.result.length===5&&v.result.every((x,i)=>x.blob===list[i].blob&&x.zero===0&&x.neg===0&&x.pos>0&&x.blocks.length===list[i].data.D+1),'PSD incomplete');return{blocks:v.result.reduce((a,x)=>a+x.blocks.length,0),positiveMinors:v.result.reduce((a,x)=>a+x.pos,0)}}
function checkDiagonal(){let rows=[];for(let key of scalarKeys){let v=json('scalar_diagonal.cjs',[scalar(key)]);insist(v.rows.length===readJSON(scalar(key)).bounds.length&&v.rows.every(x=>x.pass&&x.failed===null&&x.visited===2*x.leaves-1),'diagonal '+key);rows.push(...v.rows)}let mid=json('scalar_middle.cjs',[scalar('blend')]);let tight=json('scalar_tight.cjs',[scalar('low'),scalar('far')]);insist(mid.pass&&mid.failed===null&&tight.length===2&&tight[0].results.length===2&&tight[1].results.length===1&&tight.every(x=>x.results.every(y=>y.pass&&y.failed===null)),'tight diagonal');insist(rows.length===10,'original diagonal coverage');return{original:rows.length,tight:4,total:14}}
function checkW(){insist(wPins.length===38&&new Set(wPins.map(x=>x.path)).size===38,'onebody source count');let files=wPins.map((x,i)=>store('W-'+i+'.json',source(x.path,x.blob)));let extracted=json('w_extract.cjs',files);insist(extracted.length===38,'W extract');let v=json('w_verify.cjs',[store('W-extracted.json',JSON.stringify(extracted))]);insist(v.records===38&&v.endpoints===152&&v.failures.length===0&&v.ambiguity===0,'W incomplete');return{families:v.records,endpoints:v.endpoints,minimumMargin:v.minimumMargin}}
const plans={far:[['scalar_pair_resume.cjs',30000]],low:[['scalar_pair_resume.cjs',30000]],inner:Array.from({length:3},()=>['scalar_pair_resume.cjs',30000]),large:[['scalar_pair_clipped.cjs',20000]],blend:[...Array.from({length:3},()=>['scalar_pair_resume.cjs',30000]),['scalar_pair_monotone.cjs',30000],['scalar_pair_guard.cjs',30000]]};
function checkPair(){const out={};for(const key of filter?[filter]:scalarKeys){let p=scalar(key),prev=null,r;for(const [script,budget] of plans[key]){r=json(script,[p,String(budget),...(prev?[prev]:[])]);insist(r.failure===null,'pair failure '+key);insist(r.visited===2*(r.closed+r.dropped)+r.remaining-1,'pair accounting '+key);if(r.pass)break;insist(r.remaining>0&&Array.isArray(r.frontier)&&r.frontier.length===r.remaining,'pair open frontier '+key);prev=store(key+'-frontier.json',JSON.stringify(r))}insist(r?.pass&&r.remaining===0&&BigInt(r.minMargin)>=0n,'unclosed pair '+key);out[key]={visited:r.visited,leaves:r.closed+r.dropped,minMargin:r.minMargin}}return out}
function checkTyped(){let stdout=run('reconstruct_typed.cjs',[checkout,...(filter?[filter]:[])]), lines=stdout.trim().split('\n').map(JSON.parse),summary=lines.pop();insist(summary.count===lines.length&&summary.count>0&&(!filter?summary.count===206:true),'typed coverage');return summary}
function checkAssembly(){let a=json('reconstruct_assembly.cjs',[checkout]);insist(a.rows.length===30&&a.result.checks===32316&&a.result.strip===15485&&a.result.L==='3655185507559476189842074227/1125899906842624000000000000','assembly coverage');return{L:a.result.L,density:a.result.density,checks:a.result.checks,strip:a.result.strip}}
function checkExterior(){let v=json('exterior_layer.cjs',[]),ref=require('./exterior-layer-reference.json');insist(v.rows.length===8&&ref.rows.length===8&&v.base_floor===ref.base_floor&&v.exterior_layer_floor===ref.exterior_layer_floor,'exterior layer');for(let i=0;i<8;i++)for(let k of ['E','T','z','eta','F','F_exact'])insist(v.rows[i][k]===ref.rows[i][k],'exterior '+i+' '+k);let x=json('exterior_recurrence.cjs',[path.join(here,'exterior-layer-reference.json')]);insist(x.q===v.exterior_layer_floor&&x.upper==='627824214429/1000000000000'&&x.controls===2,'exterior recurrence');return{q:x.q,upper:x.upper,checks:x.checks}}
const handlers={psd:checkPSD,diagonal:checkDiagonal,onebody:checkW,pair:checkPair,typed:checkTyped,assembly:checkAssembly,exterior:checkExterior};
try{for(const k of stages)if(stage==='all'||stage===k){results[k]=handlers[k]();console.error('completed '+k)}console.log(JSON.stringify({source:pins.revision,stage,filter:filter||null,results,scope:'computational replay; universal mathematical arguments and source attribution must be read separately; not a native/kernel/Governor receipt'},null,2))}finally{fs.rmSync(root,{recursive:true,force:true})}
