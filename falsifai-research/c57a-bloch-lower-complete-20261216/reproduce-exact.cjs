// Node 18+, no dependencies. Fetch and hash-check pinned original inputs.
const crypto=require('node:crypto'), assert=require('node:assert/strict');
const d=require('./result.json'), g=require('./geometry-result.json');
const root='https://raw.githubusercontent.com/math-optimization-problems/c57a-bloch-constant/7a8ab628ac24e9163af2b1da3bd5ecbca03a5081/lower-bound-lean/Bloch/';
const norm=v=>JSON.parse(JSON.stringify(v,(_,x)=>typeof x==='bigint'?x.toString():x));
(async()=>{
 const inputs={};
 for(const [k,s] of Object.entries({...d.sourceBlobs,...g.sourceBlobs})){
  const r=await fetch(root+k+'.lean'); assert(r.ok,k+' HTTP '+r.status);
  const b=Buffer.from(await r.arrayBuffer());
  assert.equal(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),s,k);
  inputs[k]={content:b.toString('utf8'),sha:s};
 }
 const pick=p=>Object.fromEntries(Object.keys(p).map(k=>[k,inputs[k]]));
 const rd=norm(require('./direct-dual.cjs')(pick(d.sourceBlobs)));
 const rg=norm(require('./exact-geometry.cjs')(pick(g.sourceBlobs)));
 const rr=norm(require('./rational-cover.cjs')(Object.fromEntries(Object.keys(g.sourceBlobs).map(k=>[k,inputs[k].content]))));
 assert.deepEqual(rd,d); assert.deepEqual(rg,g);
 const n=7766701509n, den=17179869184n, Q=2n**36n, v=BigInt(rg.changed.value);
 assert.equal(v*den,n*Q);
 assert(BigInt(rr.integerFloor)>=v);
 assert(n*1000000n>452015n*den);
 assert(BigInt(rg.original.value)<v);
 assert.equal(rr.integerFloor,'31066806038');
 console.log(JSON.stringify({status:'PASS',numerator:String(n),denominator:String(den),caps:rd.capCount,minorants:rd.minorantCount,samples:rd.samples,arcs:rg.arcs,integerFloor:String(v),alternativeFloor:rr.integerFloor}));
})().catch(e=>{console.error(e);process.exitCode=1});
