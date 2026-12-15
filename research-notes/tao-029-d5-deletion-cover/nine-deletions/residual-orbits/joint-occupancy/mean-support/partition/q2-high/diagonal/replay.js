'use strict';
const fs=require('fs'),path=require('path'),assert=require('assert'),read=f=>JSON.parse(fs.readFileSync(path.join(__dirname,f),'utf8'));
const input=read('../RESIDUAL_3.json'),result=require('./diagonal.js')(input);assert.deepStrictEqual(result,read('OBSERVED.json'));
assert.deepStrictEqual(require('./audit.js')(result),read('AUDIT.json'));
assert.deepStrictEqual(input.filter(z=>!result.out.find(x=>x.previousIndex===z.previousIndex).best),read('RESIDUAL_1.json'));
console.log('Exact diagonal and equality-face replay passed: '+result.closed+' exclusions.');
