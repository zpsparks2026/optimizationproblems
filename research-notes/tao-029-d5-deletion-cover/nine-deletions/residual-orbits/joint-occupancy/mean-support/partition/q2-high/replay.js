'use strict';
const fs=require('fs'),path=require('path'),assert=require('assert'),read=f=>JSON.parse(fs.readFileSync(path.join(__dirname,f),'utf8'));
const input=read('../RESIDUAL_5.json'),result=require('./q2_high.js')(input);assert.deepStrictEqual(result,read('OBSERVED.json'));
assert.deepStrictEqual(require('./audit.js')(result),read('AUDIT.json'));
assert.deepStrictEqual(input.filter(z=>!result.out.find(x=>x.previousIndex===z.previousIndex).best),read('RESIDUAL_3.json'));
console.log('Exact q2 high-star proof replay passed: '+result.closed+' exclusions.');
