'use strict';
// Operator helper only. Do not run without reconciling external worker/admission/budget.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),{execFileSync}=require('node:child_process');
const BASE='c7200f14eeb8d680df424b5a56ffc81bc6f5b5e1',UP='c575eb63575aa1634cbf98afc3a47627136a9fce',SUP='f78301cde9a96d22c65f55aa5bd9a7015733d0d8';
const need=(x,m)=>{if(!x)throw Error(m)},sha=b=>crypto.createHash('sha256').update(b).digest('hex'),blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const suffixes=['.stdout.json','.stderr.log','.receipt.json'];
function classify(tasks,files,validate){let ready=[],missing=[];const present=new Set(files);for(const t of tasks){const count=suffixes.filter(s=>present.has(t.key+s)).length;need(count===0||count===3,'partial shard '+t.key);if(count===3){validate(t);ready.push(t)}else missing.push(t)}return {ready,missing}}
function main(){const [mode,b0,u0,s0,c0,r0,o0]=process.argv.slice(2);need(['plan','run'].includes(mode)&&b0&&u0&&s0&&c0&&r0&&o0&&process.argv.length===9,'usage: node hybrid_host.cjs plan|run BASE_PACKAGE UPSTREAM_CHECKOUT SUPPLEMENT_DIRECTORY CUBIC_PACKAGE COMMON_REPORTS FRESH_OUTPUT_DIRECTORY');
 need(Number(process.versions.node.split('.')[0])>=22,'Node >=22');const b=fs.realpathSync(b0),u=fs.realpathSync(u0),s=fs.realpathSync(s0),cubic=fs.realpathSync(c0),r=fs.realpathSync(r0),o=path.resolve(o0);const git=(d,...a)=>execFileSync('git',['-C',d,...a],{encoding:'utf8'}).trim();
 for(const [d,h] of [[b,BASE],[u,UP],[s,SUP],[cubic,'65cac4f83be5833c863974276393f7898b6e3509']]){need(git(d,'rev-parse','HEAD')===h,'checkout '+d);need(!git(d,'status','--porcelain','--untracked-files=no','--','.'),'dirty tracked files '+d)}
 const outParent=fs.realpathSync(path.dirname(o)),out=path.join(outParent,path.basename(o));
 for(const root of [b,u,s,cubic,fs.realpathSync(__dirname)])for(const dest of [r,out])need(dest!==root&&!dest.startsWith(root+path.sep),'output inside source '+dest);
 need(!fs.existsSync(out)&&r!==out,'fresh output required');
 const rd=(p,h)=>{let v=fs.readFileSync(p);need(blob(v)===h,'blob mismatch '+p);return v};
 const c=path.join(b,'replay_shards.cjs'),d=path.join(b,'replay_all.cjs'),m=path.join(b,'PACKAGE_FILES.json'),p=path.join(b,'SOURCE_PINS.json'),h=path.join(__dirname,'collect_cross.cjs');
 rd(c,'f8541f8de0b723e061ce28289fe1aba2ccaaa1d2');rd(d,'1d99b2168e1f1fd548e0f5b6db27b2b3aca0f950');rd(h,'146769dc6ef178b5d0942f1bc5a58c4c2f16a2c2');
 const manifest=rd(m,'4d44e89f82536523dd9091acd43647380fca895f');for(const [name,pin] of Object.entries(JSON.parse(manifest)))rd(path.join(b,name),pin);
 const pins=JSON.parse(rd(p,'8503d21ed59bd6a2688a7070ba2f2805a6cac99a')),original=require(c),omit=['pair-large','exterior','typed-binding','typed-extension','assembly','typed-F27b_a25_0.cert.json','typed-F27b_a26_0.cert.json'],tasks=original.plan(pins).filter(t=>!omit.includes(t.key));
 need(tasks.length===35&&tasks.reduce((n,t)=>n+(t.count||0),0)===186,'retained scope');
 const ctx={source:UP,commit:BASE,manifest:sha(manifest),dispatcher:sha(fs.readFileSync(d)),collector:sha(fs.readFileSync(c))};
 const validate=t=>{const [stdout,stderr,meta]=suffixes.map(x=>fs.readFileSync(path.join(r,t.key+x)));return original.checkMeta(JSON.parse(meta),t,ctx,stdout,stderr)};
 const lock=path.join(r,'.tao36-operator-lock');need(!fs.existsSync(lock),'existing lock: reconcile actual owner, never steal');
 const run=(file,args)=>execFileSync(process.execPath,[file,...args],{maxBuffer:128*1024*1024});
 const plan=JSON.parse(run(h,['plan',b,u,s,cubic]));need(JSON.stringify(plan.tasks)===JSON.stringify(tasks),'hybrid plan mismatch');
 if(mode==='plan'){const x=classify(tasks,fs.readdirSync(r),validate);console.log(JSON.stringify({ready:x.ready.map(t=>t.key),missing:x.missing.map(t=>t.key),scope:'preflight only; no mathematical or native execution'},null,2));return}
 fs.mkdirSync(lock);try{
  // Validate every existing retained report before starting any missing shard.
  const x=classify(tasks,fs.readdirSync(r),validate);for(const t of x.missing){run(c,['run',u,r,t.key]);validate(t)}
  need(classify(tasks,fs.readdirSync(r),validate).missing.length===0,'missing reports');
  const raw=run(h,['verify',b,u,s,cubic,r,out]),v=JSON.parse(raw);need(v.counts.shards===35&&v.counts.typedSigns===186&&v.geometrySigns.uniform===7&&v.geometrySigns.angular===33,'final scope');
  const [num,den]=v.endpoint.split('/').map(BigInt);need(den>0n&&num>0n&&num*1000000000000n<627821604210n*den,'endpoint');
  fs.writeFileSync(path.join(out,'integrated-summary.json'),raw,{flag:'wx'});process.stdout.write(raw);
 }finally{fs.rmdirSync(lock)}
}
if(require.main===module)main();module.exports={classify};
