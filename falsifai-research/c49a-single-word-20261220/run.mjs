import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {verify} from './verify.mjs';
const pin='67ec97602b6d7ab2c6a1a65f6b82af3ee1a47c1a';
if(process.argv.length!==3)throw Error('Usage: node run.mjs source.json');
const data=fs.readFileSync(process.argv[2]);
const hash=createHash('sha1').update(Buffer.from('blob '+data.length+'\0')).update(data).digest('hex');
if(hash!==pin)throw Error('source Git blob mismatch');
const raw=data.toString('utf8'), result=verify(raw,hash);
const g=JSON.parse(raw),e=g.edges[0];
const controls={};
for(const [name,delta] of [['duplicate',{src:e.src,dst:e.dst,word:e.words[0]}],['outOfRange',{src:15,dst:17,word:32768}],['zeroWord',{src:15,dst:17,word:0}]]){let failed=false;try{verify(raw,hash,delta)}catch(err){failed=true;controls[name]=String(err)}if(!failed)throw Error('control unexpectedly passed: '+name)}
console.log(JSON.stringify({...result,negativeControls:controls,rawSourceBytes:data.length,rawSourceGitHash:hash},null,2));
