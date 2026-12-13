'use strict';
// Reduced route: retain actual original crop receipts; execute three exact replacements.
// Does not authenticate native execution or imply a full independently reviewed proof.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {execFileSync}=require('node:child_process');
const root=path.resolve(__dirname,'../..'), pins=require(path.join(root,'SOURCE_PINS.json'));
const wPins=require(path.join(root,'W_SOURCE_PINS.json'));
const original=require(path.join(root,'replay_shards.cjs')), integrate=require('./integrate.cjs');
const need=(x,m)=>{if(!x)throw Error(m)},eq=(a,b,m)=>need(a===b,m);
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const git=(dir,args)=>execFileSync('git',['-C',dir,...args],{encoding:'utf8'}).trim();
const specs=[
 ['large-family-cut','independent.cjs','d05a79e7fa285dcd60ea68374474eb291a922590','independent-result.json','509dbc17e07f19cf76c6cff4c1671e2562b0b5dd'],
 ['turning-simplex','audit.cjs','b50daadc17d7b883ab49f61970e738ec26fce82e','result.json','6b3473349fde01c98a1a4ae2068408ab43ba88be'],
 ['exterior-polynomial','verify.py','55593510db5a11c975432bad8dc01ffa3a2aa89e','result.json','88b7641d2d58f8fa04962b891b3e9863806ece53']
];
function file(rel,expected){
 const p=path.join(root,rel),raw=fs.readFileSync(p);eq(blob(raw),expected,'pinned file '+rel);return {p,raw};
}
const tasks=original.plan(pins).filter(t=>!['pair-large','exterior'].includes(t.key));
need(tasks.length===40&&tasks.reduce((s,t)=>s+(t.count||0),0)===206,'retained coverage');
const [mode,upstream,outdir]=process.argv.slice(2);
if(mode==='plan'){
 console.log(JSON.stringify({retained:tasks,replacements:specs.map(x=>x[0]),scope:'Plan only, no execution.'},null,2));
 process.exit(0);
}
need(mode==='verify'&&upstream&&outdir,'usage: node replay_reduced.cjs plan | verify UPSTREAM REPORT_DIRECTORY');
eq(git(upstream,['rev-parse','HEAD']),pins.revision,'upstream revision');
need(!git(root,['status','--porcelain','--untracked-files=no','--','.']),'dirty tracked package');
const ctx={source:pins.revision,commit:git(root,['rev-parse','HEAD']),manifest:sha(fs.readFileSync(path.join(root,'PACKAGE_FILES.json'))),dispatcher:sha(fs.readFileSync(path.join(root,'replay_all.cjs'))),collector:sha(fs.readFileSync(path.join(root,'replay_shards.cjs'))),node:process.version,git:execFileSync('git',['--version'],{encoding:'utf8'}).trim()};
const manifest=require(path.join(root,'PACKAGE_FILES.json'));
for(const [name,id] of Object.entries(manifest))file(name,id);
file('supplements/reduced-integration/integrate.cjs','2eda455a15672e0dc3c6c60966962106754ad6ce');
const dir=path.resolve(outdir);need(dir!==root&&!dir.startsWith(root+path.sep),'reports outside package');
const receipts=fs.readdirSync(dir).filter(x=>x.endsWith('.receipt.json'));
eq(receipts.length,40,'exactly 40 retained receipts, no extras');
let counts={shards:0,pairNodes:0,typedSigns:0,typedNodes:0},assembly=null;
for(const t of tasks){
 const read=s=>fs.readFileSync(path.join(dir,t.key+s)),out=read('.stdout.json'),err=read('.stderr.log'),m=JSON.parse(read('.receipt.json'));
 const v=original.checkMeta(m,t,ctx,out,err);counts.shards++;
 for(const [k,n] of Object.entries(v))counts[k]+=n;
 if(t.key==='assembly')assembly=JSON.parse(out).results.assembly;
}
need(counts.shards===40&&counts.typedSigns===206&&assembly,'retained receipt scope');
const replacements=[],values=[];
for(const [name,script,scriptBlob,reference,referenceBlob] of specs){
 const s=file('supplements/'+name+'/'+script,scriptBlob),r=file('supplements/'+name+'/'+reference,referenceBlob);
 const cmd=script.endsWith('.py')?'python3':process.execPath;
 const args=[s.p,...(name==='large-family-cut'?[path.resolve(upstream)]:[])];
 const started=new Date().toISOString();
 const output=execFileSync(cmd,args,{encoding:'buffer',maxBuffer:128*1024*1024});
 const value=JSON.parse(output),expected=JSON.parse(r.raw);
 eq(JSON.stringify(value),JSON.stringify(expected),'fresh supplement output '+name);
 replacements.push({name,scriptBlob,referenceBlob,stdoutSha256:sha(output),started,finished:new Date().toISOString()});
 values.push(value);
}
const final=integrate(pins,wPins,assembly,...values);
eq(JSON.stringify(final.tasks.slice().sort()),JSON.stringify(tasks.map(t=>t.key).sort()),'independent plan equality');
console.log(JSON.stringify({context:ctx,coreBlob:'2eda455a15672e0dc3c6c60966962106754ad6ce',wrapperSha256:sha(fs.readFileSync(__filename)),counts,replacements,final,scope:'Retained ordinary computational receipt consistency plus fresh replacement replay; not native admission, Governor disposition, authentication, human catalogue review or independent full proof.'},null,2));
