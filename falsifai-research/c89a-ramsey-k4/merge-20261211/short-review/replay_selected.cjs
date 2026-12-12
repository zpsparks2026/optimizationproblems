/* S094 standalone selected refinement verifier; no fresh base-count claim. */
const fs=require('fs'),crypto=require('crypto'),zlib=require('zlib'),path=require('path');
const {exactSelected}=require('./exact_selected.cjs');
const need=(b,m)=>{if(!b)throw Error(m);};
const [file]=process.argv.slice(2);need(file,'usage: node replay_selected.cjs base.json.gz');
const raw=fs.readFileSync(file);
const sha=crypto.createHash('sha256').update(raw).digest('hex');
need(sha==='c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e','upstream base SHA256');
const W=JSON.parse(zlib.gunzipSync(raw)),D=1048576,n=3840,R=W.red_probability_numerators;
need(W.edge_probability_denominator===D&&W.block_weights.length===n&&W.block_weights.every(x=>x===1)&&R.length===n&&R.every(r=>r.length===n),'base geometry');
for(let i=0;i<n;i++)for(let j=0;j<n;j++)need(Number.isSafeInteger(R[i][j])&&R[i][j]>=0&&R[i][j]<=D&&R[i][j]===R[j][i],'base symmetry/range');
const s=fs.readFileSync(path.join(__dirname,'SELECTED_MODES.json'));
need(crypto.createHash('sha1').update('blob '+s.length+'\0').update(s).digest('hex')==='7a19554542f0c1f704b564ed6a3ef029dde7aa75','selected witness blob');
const V=JSON.parse(s),result=exactSelected(R,V);
need(result.exact6.numerator==='8710655643875335707663848476829092363519546170592'&&result.majorant8.numerator==='8710655642816757307331626696953835038748431834112'&&result.exact8.numerator==='8710655640580302895605015698357139632734701708976','exact endpoint');
need(result.capacity.keys===4001&&result.capacity.minSlack===0&&result.capacity.tight===1149,'capacity replay');
const expected=JSON.parse(fs.readFileSync(path.join(__dirname,'OBSERVED_SELECTED.json'),'utf8'));
need(JSON.stringify(result.rows)===JSON.stringify(expected.rows),'per-mode result mismatch');
console.log(JSON.stringify({...result,base_sha256:sha,base_evaluation:'Inherited independently replayed Iqbal exact base; run parent recount.py for separate base computation.'},null,2));
