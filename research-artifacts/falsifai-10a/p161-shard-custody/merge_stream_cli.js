const fs=require('node:fs');const crypto=require('node:crypto');const {merge}=require('./shard_merge.js');
const [pin,plan,profile,...shards]=process.argv.slice(2);if(!pin||!plan||!profile||!shards.length)throw Error('usage: node merge_stream_cli.js EXPECTED_PLAN_SHA256 plan.json profile.json shard0.json ...');
const read=p=>{const b=fs.readFileSync(p);if(b.some(x=>x>127))throw Error('non-ASCII');return b.toString('ascii');};
const digest=s=>crypto.createHash('sha256').update(s,'ascii').digest('hex');
// merge reads each ordered element exactly once. Do not retain all shard texts.
const inputs=new Array(shards.length);for(let i=0;i<shards.length;i++)Object.defineProperty(inputs,i,{get:()=>read(shards[i])});
const r=merge(read(plan),pin,read(profile),inputs,digest);
// Validation completed before any stdout. Emit only the complete composition input.
process.stdout.write(r.n+' '+r.slots+'\n');
for(let i=0;i<r.rows.length;i+=4096)process.stdout.write(r.rows.slice(i,i+4096).map(row=>row.join(' ')).join('\n')+'\n');
