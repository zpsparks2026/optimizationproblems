function verifyArchive(A,O,S,T,shards){
 const n=3840,D=1048576n,H=BigInt(n)**4n*D**6n,need=(b,m)=>{if(!b)throw Error(m)},C2=x=>x*(x-1)/2;
 need(Array.isArray(A)&&A.length===7,"generator list");
 let parent=Array.from({length:n},(_,i)=>i);
 function find(i){while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i]}return i}
 for(const g of A){need(g.length===n&&new Set(g).size===n&&g.every(v=>Number.isInteger(v)&&v>=0&&v<n),"permutation schema");for(let i=0;i<n;i++){let x=find(i),y=find(g[i]);if(x!==y)parent[Math.max(x,y)]=Math.min(x,y)}}
 const orbits=new Map();for(let i=0;i<n;i++){let k=find(i);orbits.set(k,(orbits.get(k)||0)+1)}
 need(orbits.size===128,"orbit count");
 function colour(c){let rows=O[c].per_orbit,seen=new Set(),sum=0n;need(rows.length===128,"orbit row count");for(const [i,w,v] of rows){need(orbits.get(i)===w&&!seen.has(i),"orbit binding");seen.add(i);let z=BigInt(v);need(z>=0n&&z<=BigInt(n)**3n*D**6n,"vertex sum range");sum+=BigInt(w)*z}need(sum===BigInt(O[c].S),"colour total");return sum}
 let r=colour("red"),b=colour("blue");need(BigInt(O.H)===H,"denominator");
 let books=shards.flat(),centers=new Set(),caps=new Map(),bits=new Uint16Array(n),tri=0,walk=0,amp=0,c3=0n,c4=0n;
 need(shards.length===8&&books.length===1920&&T.length===1920,"mode coverage");
 for(let m=0;m<books.length;m++){const {a,b,x,tips}=books[m],e=T[m],degrees=new Map(),seen=new Set(),tipSet=new Set();need(Number.isInteger(a)&&Number.isInteger(b)&&0<=a&&a<b&&b<n&&!centers.has(a)&&!centers.has(b)&&e.a===a&&e.b===b,"mode binding");centers.add(a);centers.add(b);
 let both=0,edges=0;
 function add(i,j,v){need(Number.isInteger(i)&&Number.isInteger(j)&&0<=i&&i<n&&0<=j&&j<n&&i!==j&&Number.isSafeInteger(v),"edge schema");let k=Math.min(i,j)*n+Math.max(i,j);need(!seen.has(k),"duplicate edge");seen.add(k);let load=(caps.get(k)||0)+Math.abs(v);need(load<=Number(D)/2,"necessary capacity ceiling");caps.set(k,load);if(v){edges++;degrees.set(i,(degrees.get(i)||0)+1);degrees.set(j,(degrees.get(j)||0)+1)}}
 add(a,b,x);for(const t of tips){need(Array.isArray(t)&&t.length===3&&t[0]!==a&&t[0]!==b&&!tipSet.has(t[0]),"tip schema");tipSet.add(t[0]);add(a,t[0],t[1]);add(b,t[0],t[2]);if(t[1]&&t[2])both++}
 let wedges=0;for(const [i,v] of degrees){bits[i]++;wedges+=C2(v)}amp+=edges;tri+=(x?both:0);walk+=2*edges+4*wedges+8*C2(both);
 let u=BigInt(e.cubic),v=BigInt(e.quartic);need(u+v===BigInt(e.delta)&&u+v<0n,"archived mode sum");c3+=u;c4+=v;
 }
 let children=0n,active=0,maxBits=0,hist={};for(const z of bits){children+=1n<<BigInt(z);active+=z;maxBits=Math.max(maxBits,z);hist[z]=(hist[z]||0)+1}
 let s=S.separately_implemented_evaluator,o=S.original_evaluator.replay;
 need(centers.size===n&&amp===s.amplitudes&&amp===o.nonzero_amplitudes&&tri===s.triangles&&walk===s.walks&&caps.size===s.capacityEdgesIncludingZeroEntries,"support census");
 need(children===BigInt(s.children)&&active===s.active&&maxBits===s.maxBits&&Object.keys(hist).every(k=>hist[k]===s.hist[k]),"refined label census");
 need(c3===BigInt(s.cubic)&&c3===BigInt(o.cubic)&&c4===BigInt(s.quartic)&&c4===BigInt(o.quartic),"stored dual arithmetic");
 let num=r+b+c3+c4,pN=544415968719034969018282985262847925446787823673n,pD=18063603610809804744643931800845172819844136960000n,iqN=3402599865074642607619208992710681433031188189n,iqD=112897522567561279654024573755282330124025856000n;
 need(num*pD===pN*H&&(r+b)*iqD===iqN*H&&c3+c4<0n,"exact endpoint and comparator");
 need(num*10n**17n<3013883499930435n*H&&num*10n**17n>3013883499930434n*H,"directed decimal rounding");
 return {orbits:orbits.size,orbitRows:256,modes:books.length,amp,tri,walk,capacityKeys:caps.size,children:String(children),active,maxBits,hist,cubic:String(c3),quartic:String(c4),numerator:String(num),denominator:String(H),fraction:String(pN)+"/"+String(pD),scope:"Archive support geometry, orbit coverage and exact aggregate arithmetic only. Not a fresh density recount, actual per-edge capacity check, external review, or native receipt."};
}

// Run after lawful reconstruction of pinned upstream automorphisms.json; the original
// public matrix and evaluators must still be used for fresh density verification.
if(require.main===module){const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');const [aut,dir]=process.argv.slice(2);if(!aut||!dir)throw Error('usage: node verify_archive.cjs automorphisms.json PUBLIC_DIR');const read=(p,sha)=>{const b=fs.readFileSync(p);if(sha&&crypto.createHash('sha1').update('blob '+b.length+String.fromCharCode(0)).update(b).digest('hex')!==sha)throw Error('blob mismatch '+p);return JSON.parse(b)};const blobs=["41d93092f490d4fcb0f438ecad99c5e8dbd897af","586f2092bdfcd6a4ab8e0efb472a8ae678ea962a","d207c1bd3701dafff1f95ed55ca79f9d3bddec57","21e0568105f4df851916316cdca24edcebec69de","167e2796be511bd83ab33c692a3ff8f5c2f5ac71","9a624f60902f264420228e68f7890706f41f60d8","18008991680a71eaa4b013a2b1dd3906565fd7db","ebf7241c84355cd219d209c9fe78359dcb49eb40","5cc73f6060e82be44563165426ef68b7905ee763","bef9feccca5b0c972668fc1dd7a3ab2ed3b0a04e","fe69f2ca73ebb2f8ae565a515ba9c25a001ff731","3add27d21366b9217f16e779a46bcdcaf2e66c9f"];const names=['observed-results.json','S075_REPLAY_RESULTS.json','book_mode_totals.json',...Array.from({length:8},(_,i)=>'book_witness_'+i+'.json')];const [O,S,T,...shards]=names.map((n,i)=>read(path.join(dir,n),blobs[i+1]));console.log(JSON.stringify(verifyArchive(read(aut,blobs[0]),O,S,T,shards),null,2));}
module.exports=verifyArchive;
