// Independent bottom-up exact reconstruction of the direct finite cycle ledger.
const fs=require('node:fs'), crypto=require('node:crypto'), assert=require('node:assert/strict');
const raw=fs.readFileSync(process.argv[2]);
assert.equal(crypto.createHash('sha256').update(raw).digest('hex'),'fa91d2b5a30e310804f71b5ea316d31e0317b0834daf3a14de390ef66cb22807');
// Parse potentially enormous exact JSON exponents without IEEE-754 conversion.
const ledger=JSON.parse(fs.readFileSync(process.argv[3],'utf8').replace(/(?<=[\[,\s])(-?\d{16,})(?=[,\]\s])/g,'"$1"'));
const data=JSON.parse(raw), keys=['z','eta','B','x','b','c','three'];
const unit=k=>Object.fromEntries(keys.map(s=>[s,s===k?1n:0n]));
const zero=()=>Object.fromEntries(keys.map(s=>[s,0n]));
function times(a,b){let r=zero();for(let k of keys)r[k]=a[k]+b[k];return r;}
function inv(a){let r=zero();for(let k of keys)r[k]=-a[k];return r;}
function scale(a,n){let r=zero();for(let k of keys)r[k]=a[k]*n;return r;}
function product(...args){return args.reduce(times,zero());}
function compareMonomial(a,b){assert.deepEqual(keys.map(k=>a[k].toString()),b.map(v=>BigInt(v).toString()));}
const z=unit('z'),eta=unit('eta'),B=unit('B'),x=unit('x'),b=unit('b'),c=unit('c'),three=unit('three');
let i=0, checks=0,controls=0;
for(let row of data.rows)for(let t of row.rate_tests){
  const rec=ledger.records[i++];assert.equal(rec.seed,row.seed);assert.equal(rec.arity,t.b);
  const m=BigInt(row.seed_dimension);
  let len=m, weight=product(B,inv(eta),inv(b),inv(x)), mass=zero();
  function extend(arity,symbol,call){
    const parentWeight=product(B,inv(eta),inv(symbol),inv(weight));
    const multiplier=product(z,eta,symbol,parentWeight,inv(three));
    assert.equal(BigInt(call.child),len);assert.equal(BigInt(call.parent),len*arity);
    assert.equal(call.arity,Number(arity));compareMonomial(weight,call.output_weight);
    compareMonomial(parentWeight,call.input_weight);compareMonomial(multiplier,call.coefficient);
    mass=times(mass,scale(multiplier,len));len*=arity;weight=parentWeight;checks++;
  }
  for(let j=6;j>=1;j--)extend(131n,c,rec.calls[j]);
  extend(BigInt(t.b),b,rec.calls[0]);
  compareMonomial(weight,keys.map(k=>x[k].toString()));
  compareMonomial(mass,rec.monomial_exponents);assert.equal(len,BigInt(t.weighted_length));
  const mutated=rec.monomial_exponents.map(v=>BigInt(v));mutated[0]++;
  try{compareMonomial(mass,mutated);throw new Error('mutation not rejected');}catch(e){if(e.code!=='ERR_ASSERTION')throw e;controls++;}
}
assert.equal(i,12);assert.equal(checks,84);assert.equal(controls,12);
console.log(JSON.stringify({scope:'independent bottom-up reconstruction of seven finite calls per template, not a capacity certificate',templates:i,finite_calls:checks,controls_rejected:controls},null,2));
