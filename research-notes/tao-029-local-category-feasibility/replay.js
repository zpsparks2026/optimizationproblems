'use strict';
const fs=require('fs'),path=require('path'),cp=require('child_process');
const here=__dirname,prior=path.resolve(here,'../tao-029-refined-root-cover');
const pin='0024f234d43b35e8d7585b32f33f2c04d9478415';
for(const n of ['refined_cover.js','INHERITED.json']){const actual=fs.readFileSync(path.join(prior,n));const pinned=cp.execFileSync('git',['show',pin+':research-notes/tao-029-refined-root-cover/'+n],{cwd:here,maxBuffer:8*1024*1024});if(!actual.equals(pinned))throw Error('prior source mismatch '+n)}
const data=require(path.join(prior,'refined_cover.js')).run(JSON.parse(fs.readFileSync(path.join(prior,'INHERITED.json'),'utf8'))),C=require('./triangle_contract').contract,S=require('./strict_singular'),A=require('./independent_audit');
const files=["midpoint_witnesses_00.json","midpoint_witnesses_01.json","midpoint_witnesses_02.json","midpoint_witnesses_03.json","midpoint_witnesses_04.json","search_witnesses_00.json","search_witnesses_01.json","search_witnesses_02.json","search_witnesses_03.json"];const witnesses=files.flatMap(n=>JSON.parse(fs.readFileSync(path.join(here,n),'utf8'))),exclusions=JSON.parse(fs.readFileSync(path.join(here,'exclusions.json'),'utf8'));
const observed=A.audit(data,witnesses,exclusions,C,S),expected=require('./audit_summary.json').result;if(JSON.stringify(observed)!==JSON.stringify(expected))throw Error('audit mismatch');
if(process.argv.includes('--bernstein')){const B=require('./det_bernstein');let n=0,visits=0;for(const r of data.remaining){const b=C(10000,r.v.map(i=>[data.slots[i].l,data.slots[i].h]));if(b.empty)continue;const q=B.maxBound(b.box,10000,true);if(q.negative)throw Error('unexpected negative root coefficient maximum');n++;visits+=q.visits;}if(n!==17681||visits!==1305331)throw Error('Bernstein replay mismatch');console.log(JSON.stringify({bernsteinBoxes:n,exactCoefficientsVisited:visits}));}
console.log(JSON.stringify(observed,null,2));
