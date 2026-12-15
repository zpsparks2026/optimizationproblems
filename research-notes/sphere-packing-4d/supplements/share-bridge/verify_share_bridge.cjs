'use strict';
// Optional post-run interface check. Requires genuine direct.json, not a fabricated fixture.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),{execFileSync}=require('node:child_process'),bridge=require('./BRIDGE.cjs');
const [base0,cub0,direct0]=process.argv.slice(2);
if(!base0||!cub0||!direct0||process.argv.length!==5)throw Error('usage: node verify_share_bridge.cjs BASE_PACKAGE CUBIC_PACKAGE FRESH_OUTPUT/direct.json');
const base=fs.realpathSync(base0),cub=fs.realpathSync(cub0);
const git=(d,...a)=>execFileSync('git',['-C',d,...a],{encoding:'utf8'}).trim();
for(const [d,pin] of [[base,'c7200f14eeb8d680df424b5a56ffc81bc6f5b5e1'],[cub,'65cac4f83be5833c863974276393f7898b6e3509']])if(git(d,'rev-parse','HEAD')!==pin||git(d,'status','--porcelain','--untracked-files=no','--','.'))throw Error('checkout '+d);
const rd=(p,h)=>{let v=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+v.length+'\0').update(v).digest('hex')!==h)throw Error('blob '+p);return v};
const run=p=>JSON.parse(execFileSync(process.execPath,[p],{maxBuffer:16*1024*1024}));
const t=path.join(base,'supplements','turning-simplex','audit.cjs'),c=path.join(cub,'audit.cjs'),a=path.join(base,'cap_audit.cjs');
rd(t,'b50daadc17d7b883ab49f61970e738ec26fce82e');rd(c,'f0ff039b03744ccffbaec30a91be2f2591f81794');rd(a,'7d1f368d2e3ef125cdad706db3905791f4fcf533');
const turn=run(t),cubic=run(c),cap=require(a)();
const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
if(!same(turn,JSON.parse(rd(path.join(path.dirname(t),'result.json'),'6b3473349fde01c98a1a4ae2068408ab43ba88be')))||!same(cubic,JSON.parse(rd(path.join(cub,'RESULT.json'),'a27f9d06a69dadc2b9222579f44a3a8fc039294b'))))throw Error('reference mismatch');
const direct=JSON.parse(fs.readFileSync(direct0,'utf8'));
if(!same(direct.cubic,cubic)||!same(direct.cap,cap)||direct.result.L!==cubic.L||direct.result.density!==cubic.exactConditionalUpper||direct.result.crossUsed!==9||direct.result.strip!==15485)throw Error('host direct interface');
console.log(JSON.stringify({bridge:bridge(turn,cubic,cap),directSha256:crypto.createHash('sha256').update(fs.readFileSync(direct0)).digest('hex'),scope:'Post-run arithmetic linkage only. This script does not establish direct.json execution provenance, human review, full theorem or native admission.'},null,2));
