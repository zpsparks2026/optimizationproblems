// Node 18+. Fetch only the original publicly available pinned data; no source data bundled.
const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto'), assert=require('node:assert/strict');
const expectedDual=require('./result.json'), expectedGeometry=require('./geometry-result.json');
const root='https://raw.githubusercontent.com/math-optimization-problems/c57a-bloch-constant/7a8ab628ac24e9163af2b1da3bd5ecbca03a5081/lower-bound-lean/Bloch/';
const norm=x=>JSON.parse(JSON.stringify(x,(_,v)=>typeof v==='bigint'?v.toString():v));
(async()=>{
 const inputs={};
 for(const [name,sha] of Object.entries({...expectedDual.sourceBlobs,...expectedGeometry.sourceBlobs})){
   const response=await fetch(root+name+'.lean'); assert(response.ok, name+' HTTP '+response.status);
   const bytes=Buffer.from(await response.arrayBuffer());
   const got=crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');
   assert.equal(got,sha,name+' Git blob');
   inputs[name]={content:bytes.toString('utf8'),sha};
 }
 function select(pins){return Object.fromEntries(Object.keys(pins).map(k=>[k,inputs[k]]));}
 const d=norm(require('./direct-dual.cjs')(select(expectedDual.sourceBlobs)));
 const g=norm(require('./exact-geometry.cjs')(select(expectedGeometry.sourceBlobs)));
 assert.deepEqual(d,expectedDual);assert.deepEqual(g,expectedGeometry);
 assert.equal(d.caps.filter(Boolean).length,10);assert.equal(d.minorants.filter(Boolean).length,223);
 const Q=2n**36n, N=4520815247n, D=10000000000n;
 assert(BigInt(g.changed.value)*D>=N*Q);
 assert(N*1000000n>452015n*D);
 assert(BigInt(g.changed.value)>31066432716n);
 // The recorded "oneUnitAboveMinimumFails" is an endpoint identity, not a separate mutation replay.
 console.log(JSON.stringify({status:'PASS',bound:'0.4520815247',dual:d.capCount+d.minorantCount,arcs:g.arcs,slack:g.slack}));
})().catch(e=>{console.error(e);process.exitCode=1});
