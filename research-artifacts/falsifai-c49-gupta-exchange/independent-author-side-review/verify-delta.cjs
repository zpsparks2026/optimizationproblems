function verifyGuptaDelta(text){
 const ck=(x,m)=>{if(!x)throw Error(m)};
 // SHA-256 of exact ASCII source bytes, no external dependencies.
 function sha256(s){
  let K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2],h=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19],n=s.length,buf=new Uint8Array(Math.ceil((n+9)/64)*64);
  for(let i=0;i<n;i++){ck(s.charCodeAt(i)<128,"ASCII");buf[i]=s.charCodeAt(i)}buf[n]=128;let L=BigInt(n)*8n;for(let i=0;i<8;i++)buf[buf.length-1-i]=Number((L>>BigInt(8*i))&255n);
  let w=new Uint32Array(64),rot=(x,k)=>(x>>>k)|(x<<(32-k));
  for(let o=0;o<buf.length;o+=64){for(let i=0;i<16;i++)w[i]=(buf[o+4*i]<<24)|(buf[o+4*i+1]<<16)|(buf[o+4*i+2]<<8)|buf[o+4*i+3];for(let i=16;i<64;i++){let a=w[i-15],b=w[i-2];w[i]=w[i-16]+(rot(a,7)^rot(a,18)^(a>>>3))+w[i-7]+(rot(b,17)^rot(b,19)^(b>>>10))}let [a,b,c,d,e,f,g,z]=h;for(let i=0;i<64;i++){let t1=(z+(rot(e,6)^rot(e,11)^rot(e,25))+((e&f)^(~e&g))+K[i]+w[i])|0,t2=((rot(a,2)^rot(a,13)^rot(a,22))+((a&b)^(a&c)^(b&c)))|0;z=g;g=f;f=e;e=(d+t1)|0;d=c;c=b;b=a;a=(t1+t2)|0}let q=[a,b,c,d,e,f,g,z];h=h.map((x,i)=>(x+q[i])>>>0)}
  return h.map(x=>x.toString(16).padStart(8,"0")).join("")
 }
 ck(sha256("abc")==="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad","hash control");
 let digest=sha256(text);ck(digest==="6768593ba964988b6c44ff87ea41191a12249ab9855b91332ba8c25a45cd8c64","source digest "+digest);
 let old=text.trim().split(/\s+/).map(Number),O=new Set(old),rm=[5963806,5963817,5963822],add=[5963799,5963834,5963836];
 ck(old.length===105730&&O.size===old.length&&old.every(x=>Number.isInteger(x)&&x>=0&&x<2**26),"source inventory");
 ck(rm.every(x=>O.has(x))&&add.every(x=>!O.has(x))&&new Set(rm.concat(add)).size===6,"delta");
 let newFamily=old.filter(x=>!rm.includes(x)).concat(add),counts=xs=>{let a=[0,0,0,0];for(let x of xs)a[2*(x&1)+(x>>1&1)]++;return a},before=counts(old),after=counts(newFamily);
 ck(before.join()==="16046,26499,26499,36686"&&after.join()==="16047,26498,26498,36687","counts");
 // Exhaust every triple containing at least one new member x, with all repetitions.
 // Equality of intersections equivalent to equal traces on x and disjoint outsides.
 function anchored(x,family){
  let buckets=new Map(),pairChecks=0,repeatedChecks=0,maxBucket=0;
  for(let y of family){let trace=x&y,outside=y&~x;if(!buckets.has(trace))buckets.set(trace,[]);buckets.get(trace).push({y,outside})}
  for(let [trace,g] of buckets){maxBucket=Math.max(maxBucket,g.length);
   for(let i=0;i<g.length;i++){
    let {y,outside:a}=g[i];repeatedChecks++;if(a===0&&y!==x)return {pass:false,witness:[x,y,y]};
    for(let j=i+1;j<g.length;j++){pairChecks++;if((a&g[j].outside)===0)return {pass:false,witness:[x,y,g[j].y]}}
   }
  }
  return {pass:true,buckets:buckets.size,maxBucket,pairChecks,repeatedChecks};
 }
 let rows=add.map(x=>({x,...anchored(x,newFamily)}));ck(rows.every(x=>x.pass),"delta witness");
 // controls: planted sunflower, subset, superset, and safe two-member antichain.
 let controls=[!anchored(1,[1,2,4]).pass,!anchored(3,[1,3]).pass,!anchored(1,[1,3]).pass,anchored(1,[1,2]).pass];ck(controls.every(Boolean),"control");
 let q=1570593974214809544n,d=10n**18n,g=1570593862443117n,e=10n**15n;
 let rhoC=26498n,rad=16047n*36687n,radOld=16046n*36686n;ck(rad===588716289n&&radOld===588663556n,"radicand");
 function bracket(q,d,c,r){let x=q**24n-c*d**24n;return x>0n&&x*x<r*d**48n}
 ck(bracket(q,d,rhoC,rad)&&!bracket(q+1n,d,rhoC,rad)&&bracket(g,e,26499n,radOld)&&!bracket(g+1n,e,26499n,radOld),"brackets");
 ck(q*e>(g+1n)*d,"strictly above exact Gupta");
 let S=10n**80n,M=[26498n,16047n,36687n,26498n],A=M.map(x=>S*x*d**24n/q**24n);
 for(let i=0;i<56;i++){let [a,b,c,z]=A;A=[a*a+b*c,a*b+b*z,c*a+z*c,c*b+z*z].map(x=>x/S)}
 let sum=A.reduce((s,x)=>s+x,0n),margin=sum*d*d-S*q*q;ck(margin>0n,"finite strict");
 return {sourceSHA256:digest,sourceCount:old.length,afterCount:newFamily.length,remove:rm,add,before,after,rows,controls:controls.length,radicand:String(rad),q:"1.570593974214809544",upper:"1.570593974214809545",guptaUpper:"1.570593862443118",strictGainOverPrintedGupta:"0.000000111771692544",matrix:A.map(String),rounds:56,coordinates:String(24n*(2n**56n)+2n),margin:String(margin),finiteStrict:true,scope:"Mixed triples involving any newly added mask; original-source-only triples inherited from original proof/other worker, not rechecked here."};
}
module.exports={verifyGuptaDelta};
if(require.main===module)console.log(JSON.stringify(verifyGuptaDelta(require('fs').readFileSync(process.argv[2],'utf8')),null,2));
