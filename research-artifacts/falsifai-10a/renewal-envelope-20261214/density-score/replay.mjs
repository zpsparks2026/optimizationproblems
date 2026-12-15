import fs from 'node:fs';
import crypto from 'node:crypto';
import os from 'node:os';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {spawnSync} from 'node:child_process';
import {exactDensityScore} from './density_score.mjs';
import {exactNearTaylor} from './near_taylor.mjs';
import {loewner} from './prior/loewner_replay.mjs';
import {verifyAggregate,verifyJoint} from './aggregate_gate.mjs';
const base=path.dirname(fileURLToPath(import.meta.url));
const [physicalFile,tailFile,mode='recorded']=process.argv.slice(2);
if(!physicalFile||!tailFile||!['recorded','full'].includes(mode))throw Error('usage: node replay.mjs PHYSICAL.json TAIL.json [recorded|full]');
function read(f,sha){let b=fs.readFileSync(f);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('source blob mismatch: '+f);return JSON.parse(b)}
const p=read(physicalFile,'047483ec8440c8ce7e9f420874a43bdddf065df3'),t=read(tailFile,'958268fddb917f442a15c5e589ab45ce04d1d169');
function gcd(a,b){return b?gcd(b,a%b):a}let pn=0n,pd=1n;
for(let [degree,val] of Object.entries(p.P)){if(+degree%2!==1)throw Error('P parity');let [x,y='1']=String(val).split('/'),a=BigInt(x),b=BigInt(y);if(b<=0n)throw Error('P denominator');if(a<0n)a=-a;pn=pn*b+a*pd;pd*=b;let g=gcd(pn,pd);pn/=g;pd/=g}
if(pn>pd)throw Error('P norm');
let moments,shards;
if(mode==='recorded'){const names=["MOMENTS_RESULT.json","LOEWNER_PILOT.json","LOEWNER_0010_0110.json","LOEWNER_0110_0310.json","LOEWNER_0310_0510.json","LOEWNER_0510_0710.json","LOEWNER_0710_0890.json"],hashes=["bb32d3628115604d2aa1523c315c5c58f5fc8013","1bd2c7c532f460e42d12fc6934fabbc0fa6a9e5e","2f3118c1e4904cc83db8405ebbf56dabc1387cce","d883d09460388588be873c1dd09145b448f94a80","7c773cf730b7c47a9054826e1c19c308e23c4bcd","38bc563261bd0ba8f24ea42a37b1090a6790a709","dd2ce38adcfbbf06ee08ffbc990976053725355d"];let a=names.map((n,i)=>read(path.join(base,'prior',n),hashes[i]));moments=a[0];shards=a.slice(1)}
else {
 const tmp=fs.mkdtempSync(path.join(os.tmpdir(),'10a-density-')),out=path.join(tmp,'moments.json');
 const r=spawnSync('python3',['-I','-B',path.join(base,'prior','moments_decimal.py'),path.resolve(physicalFile),'--output',out],{stdio:'inherit'});if(r.status!==0)throw Error('moment replay failed');
 moments=JSON.parse(fs.readFileSync(out,'utf8'));if(moments.input_subset_sha256!=='fa2036194ab1928733eb39c3a5f5e8b8abffb2a66e9827d07efef66173956d45')throw Error('moment source subset');moments.source_tail_blob='958268fddb917f442a15c5e589ab45ce04d1d169';
 shards=[[0,10],[10,110],[110,310],[310,510],[510,710],[710,890]].map(([a,b])=>loewner(p,t,a,b));
}
const far=exactDensityScore(p,t,{start:1088,stop:2048,split:1});
const near=exactNearTaylor(p,t,moments,shards,far,{width:2,stop:1088});
const exact=verifyAggregate(near,far),joint=verifyJoint(exact.M,exact.scale);
console.log(JSON.stringify({mode,exact,joint,near:near.near_rms_upper,far:near.far_rms_upper,combined:near.combined_rms_upper,scope:'derivative certificate; joint targets conditional on physical head validity'},null,2));
