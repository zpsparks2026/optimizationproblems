const fs=require('node:fs');const crypto=require('node:crypto');const {merge}=require('./shard_merge.js');
const [pin,plan,profile,...shards]=process.argv.slice(2);if(!pin||!plan||!profile||!shards.length)throw Error('usage: node merge_compose_cli.js EXPECTED_PLAN_SHA256 plan.json profile.json shard0.json ...');
const read=p=>{const b=fs.readFileSync(p);if(b.some(x=>x>127))throw Error('non-ASCII');return b.toString('ascii');};
const digest=s=>crypto.createHash('sha256').update(s,'ascii').digest('hex');const r=merge(read(plan),pin,read(profile),shards.map(read),digest);process.stdout.write(r.n+' '+r.slots+'\n'+r.rows.map(row=>row.join(' ')).join('\n')+'\n');
