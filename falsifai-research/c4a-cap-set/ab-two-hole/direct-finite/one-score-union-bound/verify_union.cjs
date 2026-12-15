// Independent backward one-score exact certificate. 15 Dec 2026.
// Usage: node verify_union.cjs alternate_standalone.py
const fs=require('node:fs'),crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='ab5b197715bed54ed58ad65565af1e43a4c905fbb43eadd89638ea6673e17cb0')throw Error('pinned source hash mismatch');
function compute(text) {
  const m=text.match(/^ROWS\s*=\s*\(([\d,\s]+)\)/m);
  if(!m)throw Error("row source absent");
  const rows=m[1].split(",").map(x=>Number(x.trim()));
  if(rows.length!==27||new Set(rows).size!==27||rows.some(x=>!Number.isInteger(x)||x<0||x>255))throw Error("bad rows");
  const bit=(r,k)=>(r>>k)&1, G=10n**12n, scale=10n**1104n;
  function cell(s,t,X,O) {
    const layers=Array.from({length:28},(_,j)=>rows.flatMap(r=>{
      if(j===14&&bit(r,2)!==s||j===27&&1-bit(r,5)!==t)return [];
      const a=bit(r,0),b=1-bit(r,1),h=1-bit(r,4),p=3*(a+b)-2,q=Math.abs(a-b)-2*h*(a+b-1),d=a-b;
      const kept=[2,3,5,6,7].filter(k=>!(j===14&&k===2)&&!(j===27&&k===5));
      const n=kept.reduce((z,k)=>z+bit(r,k),0),w=BigInt(1+h)*X**BigInt(n)*O**BigInt(kept.length-n);
      return [[j<14?a:1-b,j<14?b:1-a,j<14?4*p-2*d:3*q,j<14?3*q-4*d:4*p,r===236,w]];
    }));
    let total=0n, bad=[0n,0n];
    for(const root of [0,1]) {
      let v=[0n,0n];v[root]=1n;
      for(let j=27;j>=0;j--){const nxt=[0n,0n];for(const [a,b,g,k,block,w] of layers[j])nxt[a]+=w*v[b];v=nxt;}
      total+=v[root];
      for(const axis of [0,1]) {
        let dp=[new Map(),new Map()];dp[root].set(0,1n);
        for(let j=27;j>=0;j--){const nxt=[new Map(),new Map()];for(const [a,b,g,k,block,w] of layers[j]){if(block)continue;const score=axis===0?g:k;for(const [x,value] of dp[b]){const z=x+score;nxt[a].set(z,(nxt[a].get(z)||0n)+value*w);}}dp=nxt;}
        const cutoff=axis===0?1+root:2-root;for(const [x,value] of dp[root])if(x<cutoff)bad[axis]+=value;
      }
    }
    const L=total-bad[0]-bad[1];return [total,bad[0],bad[1],L>0n?L:0n];
  }
  function cert(cells,num,den,r) {
    const J=cells.map(c=>(G*c[3]*den**994n)/(scale*num**994n));const [a,b,c,d]=J;
    const slack=b*c-(r-a)*(r-d);
    return {J:J.map(String),slack:String(slack),pass:J.every(x=>x>0n)&&r>a&&r>d&&slack>0n&&2n*a>=r&&2n*b*c>=r*(r-a)};
  }
  return [[16166047314n,19270212832n,22297185n,10000000n],[16166126071n,19270235619n,22297192n,10000000n]].map(([X,O,num,den])=>{
    const cells=[0,1].flatMap(s=>[0,1].map(t=>cell(s,t,X,O)));
    const r=G+10n**7n, result=cert(cells,num,den,r), inflated=cert(cells,num+10n,den,G);
    if(!result.pass||inflated.pass)throw Error("certificate or mutation failed");
    return {target:`${num}/${den}`, ...result, inflatedTargetRejected:!inflated.pass,cells:cells.map(c=>c.map(String))};
  });
}
console.log(JSON.stringify(compute(raw.toString('utf8')),null,2));
