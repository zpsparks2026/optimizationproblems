// S075 author-side independent exact replay: inputs are decoded pinned matrix and eight public witness shards.
// No native/Lean or external reviewer claim. Every integer product and accumulated Number is <=2^52.
function independent(W, books, expected){
 const n=3840,D=1048576,DD=BigInt(D),R=W.red_probability_numerators,need=(b,m)=>{if(!b)throw Error(m)};
 need(W.edge_probability_denominator===D&&W.block_weights.length===n&&W.block_weights.every(x=>x===1)&&R.length===n&&R.every(r=>r.length===n),"base dimensions");
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)need(Number.isSafeInteger(R[i][j])&&R[i][j]>=0&&R[i][j]<=D&&R[i][j]===R[j][i],"base validity");
 need(books.length===1920&&expected.length===1920,"mode count");
 let caps=new Map(),centers=new Set(),bits=new Uint16Array(n),cubic=0n,quartic=0n,triangles=0,walks=0,dotTerms=0,amplitudes=0,modeMatches=0,nonnegative=0,zero=0;
 const min=(a,b)=>a<b?a:b, C=(i,j,k,l)=>{let a=BigInt(R[i][j]),b=BigInt(R[k][l]);return a*b+(DD-a)*(DD-b)};
 function q(i,j,k){
   const a=R[i],b=R[j],c=R[k];let rh=0,rl=0,bh=0,bl=0;
   for(let l=0;l<n;l++){const x=a[l],y=b[l],z=c[l];let p=x*y,h=Math.floor(p/D);rh+=h*z;rl+=(p-h*D)*z;
     p=(D-x)*(D-y);h=Math.floor(p/D);bh+=h*(D-z);bl+=(p-h*D)*(D-z);}
   need([rh,rl,bh,bl].every(x=>Number.isSafeInteger(x)&&x>=0&&x<=2**52),"split-dot bound");
   dotTerms+=n;return (BigInt(rh)-BigInt(bh))*DD+BigInt(rl)-BigInt(bl);
 }
 for(let m=0;m<books.length;m++){
   const {a,b,x,tips}=books[m],adj=new Map(),edges=new Set(),usedTips=new Set();
   need(Number.isInteger(a)&&Number.isInteger(b)&&0<=a&&a<b&&b<n&&!centers.has(a)&&!centers.has(b),"center matching");
   centers.add(a);centers.add(b);
   function add(i,j,v){need(Number.isInteger(i)&&Number.isInteger(j)&&0<=i&&i<n&&0<=j&&j<n&&i!==j&&Number.isSafeInteger(v),"edge schema");
     const key=Math.min(i,j)*n+Math.max(i,j);need(!edges.has(key),"duplicate edge");edges.add(key);
     const load=(caps.get(key)||0)+Math.abs(v);need(load<=Math.min(R[i][j],D-R[i][j]),"joint capacity");caps.set(key,load);
     if(!v)return;amplitudes++;if(!adj.has(i))adj.set(i,new Map());if(!adj.has(j))adj.set(j,new Map());
     adj.get(i).set(j,BigInt(v));adj.get(j).set(i,BigInt(v));}
   add(a,b,x);
   for(const t of tips){need(Array.isArray(t)&&t.length===3&&t[0]!==a&&t[0]!==b&&!usedTips.has(t[0]),"tip schema");usedTips.add(t[0]);add(a,t[0],t[1]);add(b,t[0],t[2]);}
   for(const i of adj.keys())bits[i]++;
   let c3=0n,c4=0n;
   for(const [i,ni] of adj)for(const [j,ij] of ni){
     const nj=adj.get(j);
     for(const [k,jk] of nj){const nk=adj.get(k);
       if(i<j&&j<k&&ni.has(k)){c3+=24n*ij*jk*ni.get(k)*q(i,j,k);triangles++}
       for(const [l,kl] of nk){const li=ni.get(l);if(li!==undefined){c4+=3n*ij*jk*kl*li*C(i,k,j,l);walks++}}
     }
   }
   const e=expected[m];need(e.a===a&&e.b===b&&BigInt(e.cubic)===c3&&BigInt(e.quartic)===c4&&BigInt(e.delta)===c3+c4,"per-mode mismatch "+m);
   modeMatches++;cubic+=c3;quartic+=c4;if(c3+c4>=0n)nonnegative++;if(c3+c4===0n)zero++;
 }
 let children=0n,active=0,maxBits=0,hist={};for(const b of bits){children+=1n<<BigInt(b);active+=b;maxBits=Math.max(maxBits,b);hist[b]=(hist[b]||0)+1}
 let minSlack=D;for(const [k,s] of caps){const i=Math.floor(k/n),j=k%n;minSlack=Math.min(minSlack,Math.min(R[i][j],D-R[i][j])-s);}
 return {modeMatches,centers:centers.size,amplitudes,capacityEdges:caps.size,minSlack,triangles,walks,dotTerms,cubic:String(cubic),quartic:String(quartic),delta:String(cubic+quartic),nonnegative,zero,children:String(children),active,maxBits,hist};
}

const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),zlib=require('node:zlib');
const [base,dir]=process.argv.slice(2);if(!base||!dir)throw Error('usage: node verify_refinement_independent.cjs BASE.gz WITNESS_DIR');
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const bytes=fs.readFileSync(base);if(sha(bytes)!=='c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e')throw Error('base SHA-256 mismatch');
const manifest=[{"file":"book_witness_0.json","blob":"167e2796be511bd83ab33c692a3ff8f5c2f5ac71","sha256":"f2ccb3fad23deb839ec0f3a39300686e254b2fbec0a4b17e33d05e8e492bfde6"},{"file":"book_witness_1.json","blob":"9a624f60902f264420228e68f7890706f41f60d8","sha256":"9e886958ce5c6fc9be475533aae38649c19458479a61e5aecab280485955bceb"},{"file":"book_witness_2.json","blob":"18008991680a71eaa4b013a2b1dd3906565fd7db","sha256":"35955ecde9303b077af30f9218d9000d1f4b71310f56d872e61b8372d0d47213"},{"file":"book_witness_3.json","blob":"ebf7241c84355cd219d209c9fe78359dcb49eb40","sha256":"9be39ec7e955d1cd6a7235d947ea1e7bb5a85c4b40bc3d6b00fb547e81fe14fe"},{"file":"book_witness_4.json","blob":"5cc73f6060e82be44563165426ef68b7905ee763","sha256":"868246556670185bef5138655be87b628fbf92aa4c203d1790c13aa358d209a2"},{"file":"book_witness_5.json","blob":"bef9feccca5b0c972668fc1dd7a3ab2ed3b0a04e","sha256":"2dda1dc8a349885a0ec5cd5c3ea29bc47dae5ecc54b1aa02671d4f6cbcc24272"},{"file":"book_witness_6.json","blob":"fe69f2ca73ebb2f8ae565a515ba9c25a001ff731","sha256":"e6122b3d67cd3767e31e9d672d22cc71dd053ae0c5f7ecc5aaecafd3f053b714"},{"file":"book_witness_7.json","blob":"3add27d21366b9217f16e779a46bcdcaf2e66c9f","sha256":"ec322e08687d529b6f50c161fee7ab3684bb686405a5b023ee89558daee79d31"}];
const books=manifest.flatMap(e=>{let b=fs.readFileSync(path.join(dir,e.file));if(sha(b)!==e.sha256)throw Error('witness SHA-256 mismatch '+e.file);return JSON.parse(b)});
const t=fs.readFileSync(path.join(dir,'book_mode_totals.json'));
if(crypto.createHash('sha1').update('blob '+t.length+'\0').update(t).digest('hex')!=='21e0568105f4df851916316cdca24edcebec69de')throw Error('mode totals blob mismatch');
const result=independent(JSON.parse(zlib.gunzipSync(bytes)),books,JSON.parse(t));
if(result.modeMatches!==1920||result.nonnegative!==0||result.children!=='1859836'||result.active!==27609)throw Error('geometry/coverage mismatch');
console.log(JSON.stringify(result,null,2));
