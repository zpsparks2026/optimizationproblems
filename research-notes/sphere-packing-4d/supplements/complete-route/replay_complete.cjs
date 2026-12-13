'use strict';
// Actual cap subproof plus existing reduced standalone route. No receipt fabrication.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {execFileSync}=require('node:child_process');
const root=path.resolve(__dirname,'../..');
const need=(x,m)=>{if(!x)throw Error(m)};
const blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const read=(p,h)=>{const b=fs.readFileSync(p);need(blob(b)===h,'blob mismatch '+p);return b};
const cap=path.join(root,'cap_audit.cjs');
read(cap,'7d1f368d2e3ef125cdad706db3905791f4fcf533');
const expected=read(path.join(__dirname,'CAP_RESULT.json'),'2185b54bfa546053acd95da2887a6925a9656d5c');
const mode=process.argv[2];
need(mode==='cap-only'||(mode==='verify'&&process.argv.length===5),'usage: node replay_complete.cjs cap-only | verify UPSTREAM REPORTS');
const run=(args)=>execFileSync(process.execPath,args,{maxBuffer:128*1024*1024});
const actual=run(['-e','console.log(JSON.stringify(require(process.argv[1])(),null,2))',cap]);
need(actual.equals(expected),'fresh cap output mismatch');
const value=JSON.parse(actual);need(value.checks===5&&value.controls===4&&value.rows.length===4,'cap scope');
const result={cap:{sourceBlob:blob(fs.readFileSync(cap)),stdoutSha256:sha(actual),result:value}};
if(mode==='verify'){
 const child=path.join(root,'supplements/reduced-integration/replay_reduced.cjs');
 read(child,'0d040750d27f2b9d53add1194627fe96f6aba26a');
 const bytes=run([child,'verify',...process.argv.slice(3)]),r=JSON.parse(bytes);
 need(r.counts.shards===40&&r.counts.typedSigns===206&&r.replacements.length===3,'reduced proof scope');
 need(r.final.rounded==='156956151073/250000000000','reduced exact endpoint');
 result.reduced={stdoutSha256:sha(bytes),result:r};
}
result.scope=mode==='cap-only'?'Actual cap subproof only; not complete standalone replay.':'Ordinary computational evidence consistency; not native admission, Governor release, human review, or an authenticated independent theorem receipt.';
console.log(JSON.stringify(result,null,2));
