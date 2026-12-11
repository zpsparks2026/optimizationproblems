'use strict';
const fs=require('node:fs'),crypto=require('node:crypto');
const verify=function verify(text,strict=true){
 const assert=(x,m)=>{if(!x)throw Error(m)}, pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
 let tables=new Map();let lines=text.trimEnd().split(/\r?\n/);assert(lines.shift()==="m\twidth\tmask_hex\ttarget","header");
 for(const row of lines){let [m,w,H,t]=row.split("\t");assert(/^\d+$/.test(m)&&/^\d+$/.test(w)&&/^[0-9a-f]+$/.test(H)&&/^\d+$/.test(t),"syntax");m=+m;w=+w;H=parseInt(H,16);t=+t;assert(w<=15&&H<(1<<w)&&pc(H)<=m&&t>=1&&t<=w&&!(H&(1<<(t-1))),"invalid target");const key=m+"/"+w;let tab=tables.get(key);if(!tab)tables.set(key,tab=new Map());assert(!tab.has(H),"duplicate lower");tab.set(H,H|(1<<(t-1)))}
 let out=[];
 for(const [key,tab] of tables){let inv=new Map(),N=new Map();for(const [H,U] of tab){assert(!inv.has(U),"duplicate upper");inv.set(U,H);let list=[];for(let x=U;x;x&=x-1){const K=U^(x&-x);if(K!==H&&tab.has(K))list.push(K)}N.set(H,list)}
 let e=0,paths=0,triangles=0;for(const [H,adj] of N){e+=adj.length;for(const K of adj)for(const L of N.get(K)){paths++;if(N.get(L).includes(H))triangles++}}assert(triangles===0,"alternating six-cycle");out.push({key,lower:tab.size,upper:inv.size,edges:e,lengthTwoPaths:paths,triangles})}
 if(strict)assert(JSON.stringify(out.map(x=>[x.key,x.lower,x.edges]))===JSON.stringify([["2/6",22,36],["3/7",61,134],["5/10",586,2052],["7/15",15828,89288]]),"source counts");
 return out
};
const input=fs.readFileSync(process.argv[2]);
const git=crypto.createHash('sha1').update('blob '+input.length+'\0').update(input).digest('hex');
if(git!=='a433193c06f45de389e13a50a155a2d18e3e4adc')throw Error('source hash mismatch');
console.log(JSON.stringify(verify(input.toString('utf8')),null,2));
