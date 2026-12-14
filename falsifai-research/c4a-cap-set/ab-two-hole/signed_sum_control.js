// Standalone read-only source reconstruction; no matching table redistribution.
const fs=require('fs'), crypto=require('crypto');
const src=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha1').update('blob '+src.length+'\0').update(src).digest('hex')!=='52d0b9b3399b6233ea815dc6f5838473f2ce62cf')throw Error('source pin mismatch');
const run=function(src){
 const assert=(a,m)=>{if(!a)throw Error(m)};
 const tables=[26,410].map(n=>new Map([...src.match(new RegExp(`def table${n}[^\\n]*\\n\\s*\\[([\\s\\S]*?)\\]`))[1].matchAll(/\((\d+),\s*(\d+)\)/g)].map(m=>[Number(m[1]),Number(m[2])])));
 const base=[94,37,64,31,114,41,116].map(BigInt);
 const orig=[[1,1,2,1,2,1,2],[0,1,2,1,2,2,2],[2,1,2,1,2,0,2]];
 const mod=x=>x%3,sum=w=>mod(w.reduce((a,b)=>a+b,0));
 const zeroTriple=ws=>ws[0].every((_,i)=>mod(ws.reduce((a,w)=>a+w[i],0))===0);
 const span=(cols,indices)=>{let out=[0n];for(const i of indices)out=out.concat(out.map(x=>x^cols[i]));return out};
 const first=x=>{assert(x!==0n,"first zero");let j=0;while(!(x&1n)){x>>=1n;j++}return j};
 const profile=(cols,S)=>{let v=span(cols,S);assert(new Set(v).size===v.length,"dependent subset");let piv=[...new Set(v.slice(1).map(first))].sort((a,b)=>a-b);assert(piv.length===S.length,"pivot count");return {v,piv}};
 const at=(x,i)=>Number((x>>BigInt(i))&1n);
 function reader(prof,k,r){let vs=prof.v.filter(v=>prof.piv.every(j=>at(v,j)===(j===k?1:0)));assert(vs.length===1,"nonunique normalized representative");return at(vs[0],r)}
 function matching(P,b){const s=P.length;if(s===1)return P[0]+1<b?P[0]+1:-1;let u=s>4?P[s-5]+1:0,w=s===2?6:10,mask=P.filter(i=>i>=u&&i<u+w).reduce((a,i)=>a+2**(i-u),0),t=tables[s===2?0:1].get(mask);return t===undefined||u+t>=b?-1:u+t}
 function node(cols,w){const b=w.length,P=[],N=[],Z=[];w.forEach((x,i)=>(x===1?P:x===2?N:Z).push(i));if(!Z.length){let A=profile(cols,P);return P.length>=3&&N.length>=3&&A.piv.every((p,i)=>p===i)?{color:0,pivots:A.piv}:null}if(Z.length!==1)return null;if(!P.length||!N.length)return {color:1,endpoint:true};assert(P.length<=N.length,"control uses primal orientation only");let L=profile(cols,P),U=profile(cols,[...P,Z[0]]),d=matching(L.piv,b);if(d<0||!U.piv.includes(d)||!L.piv.every(i=>U.piv.includes(i)))return null;let r=Array.from({length:P.length+2},(_,i)=>i).filter(i=>!U.piv.includes(i)),q=L.piv.filter(i=>i>=P.length-1),u=r.length===1?reader(U,d,r[0]):0,l=q.length===1?reader(L,q[0],d):0;return {color:1+(u^l),lower:L.piv,upper:U.piv,insert:d,upperBit:u,lowerBit:l}}
 assert(new Set(span(base,[0,1,2,3,4,5,6])).size===128,"base singular");
 const cases=[];
 for(const b of [7,144,182,183,252,641]){
  const cols=[...base,...Array.from({length:b-7},(_,j)=>1n<<BigInt(j+7))],w=orig.map(x=>[...x,...Array(b-7).fill(2)]),signed=w.map(x=>x.map((v,i)=>i===5?mod(3-v):v)),r=signed.map(x=>node(cols,x)),colors=r.map(x=>x&&x.color);
  assert(zeroTriple(w)&&zeroTriple(signed),"zero sum");assert(new Set(w.map(sum)).size===1,"unsigned sum mismatch");assert(new Set(signed.map(sum)).size===3,"signed control not separated");assert(colors.join(",")==="0,2,2","source node colors differ");assert(mod(colors.reduce((a,b)=>a+b,0))===1,"not a counterexample");cases.push({arity:b,unsignedSums:w.map(sum),signedSums:signed.map(sum),colors,readerWitness:r});
 }
 // One actual mixed-ray stage: three 183-input nodes, one 182-input node.
 const child=orig.map(x=>[...x,...Array(183-7).fill(2)]);
 const childColors=[0,2,2],orders=[[0,1,2],[2,0,1],[1,2,0]];
 const leaves=Array.from({length:3},(_,k)=>orders.flatMap(o=>child[o[k]]).concat(Array(179).fill(1)));
 const bottomUnsigned=Array.from({length:3},(_,k)=>orders.map(o=>sum(child[o[k]])));
 const bottomSigned=Array.from({length:3},(_,k)=>orders.map(o=>sum(child[o[k]].map((x,i)=>i===5?mod(3-x):x))));
 const rootRaw=Array.from({length:3},(_,k)=>orders.map(o=>childColors[o[k]]).concat(Array(179).fill(1)));
 const rootSigned=rootRaw.map(w=>w.map((x,i)=>i>=3?mod(3-x):x));
 const rootCols=Array.from({length:182},(_,i)=>1n<<BigInt(i));
 const rootColors=rootSigned.map(w=>node(rootCols,w).color);
 assert(leaves[0].length===728&&zeroTriple(leaves)&&new Set(leaves.map(w=>w.join(""))).size===3,"leaf triple invalid"); // 549+179 inputs; last input is fixed prior symbol.
 assert(new Set(bottomUnsigned.map(x=>x.join(","))).size===1,"bottom unsigned control");
 assert(new Set(bottomSigned.map(x=>x.join(","))).size===3&&bottomSigned[0].every((_,i)=>mod(bottomSigned.reduce((a,w)=>a+w[i],0))===0),"bottom signed cap violation absent");
 assert(new Set(rootRaw.map(sum)).size===1&&rootColors.every(x=>x===1),"root not admitted");
 return {sourceBlob:"52d0b9b3399b6233ea815dc6f5838473f2ce62cf",baseColumns:base.map(Number),baseUnsignedWords:orig,flipIndex:5,cases,actualMixedRay:{childArity:183,rootArity:182,nonfixedLeafSlots:727,childOrder:orders,bottomUnsigned,bottomSigned,rootUnsignedSums:rootRaw.map(sum),rootSignedSums:rootSigned.map(sum),rootColors,distinctZeroSumLeafTriple:true,unsignedTranslateAccepts:true,signedTranslateRejects:true},scope:"Exact counterexample to unsigned-translate mutant; no assertion that published implementation uses mutant."};
};
console.log(JSON.stringify(run(src.toString('utf8')),null,2));
