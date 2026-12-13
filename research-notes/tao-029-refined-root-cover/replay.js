'use strict';
const fs=require('fs'),path=require('path');
const {run}=require('./refined_cover.js'),{propagate}=require('./triangle_propagation.js');
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'INHERITED.json'),'utf8'));
if(process.argv[2]){
 const p=path.resolve(process.argv[2]),load=n=>require(path.join(p,n));
 const a=load('orbit_records.js').run(),b=load('psd_orbit_replay.js').verify(a),c=load('exact_rank_one.js').check(a,b),d=load('rank_two_replay.js').replay(a,c),e=load('scaled_rank_two.js').replay(a,d),f=load('exact_antipodal_box.js').replay(a,e);
 const rebuilt=[{slots:a.slots},...[b,c,d,e,f].map(r=>({removed:r.removed}))];
 if(JSON.stringify(rebuilt)!==JSON.stringify(data))throw Error('pinned inherited witness mismatch');
}
const x=run(data),y=propagate(x),observed={refined:x.summary,propagation:y.summary};
const expected=JSON.parse(fs.readFileSync(path.join(__dirname,'EXPECTED.json'),'utf8'));
if(JSON.stringify(observed)!==JSON.stringify(expected))throw Error('replay mismatch');
console.log(JSON.stringify(observed,null,2));
