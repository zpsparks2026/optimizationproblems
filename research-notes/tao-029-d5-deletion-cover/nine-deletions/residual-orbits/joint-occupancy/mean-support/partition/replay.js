'use strict';
const fs=require('fs'),path=require('path'),assert=require('assert');
const root=__dirname,read=f=>JSON.parse(fs.readFileSync(path.join(root,f),'utf8'));
const multi=require('./partition.js'), input=read('../RESIDUAL_8.json'), observed=read('OBSERVED.json');
const result=multi(input);assert.deepStrictEqual(result,observed);
const residual=input.filter(z=>!result.out.find(x=>x.previousIndex===z.previousIndex).best);assert.deepStrictEqual(residual,read('RESIDUAL_5.json'));
const audit=require('./audit.js');assert.deepStrictEqual(audit(result),read('PAIR_AUDIT.json'));console.log('Exact partition replay and separate pair audit passed: '+result.closed+' excluded, '+residual.length+' remaining.');
