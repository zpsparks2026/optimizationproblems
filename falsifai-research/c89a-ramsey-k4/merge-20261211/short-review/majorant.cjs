/* S094: reviewer-only majorant; exact BigInt, source pins; archived cubic is not freshly checked. */
function reviewMajorant(books,rounds,obs){
 const n=3840,D=1048576,B=BigInt(D),H=BigInt(n)**4n*B**6n;const need=(x,m)=>{if(!x)throw Error(m)},key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 const vertex=x=>Number.isInteger(x)&&x>=0&&x<n, validAmp=x=>Number.isSafeInteger(x)&&Math.abs(x)<=D;
 let modes=books.flatMap(sh=>sh.map(m=>{need(vertex(m.a)&&vertex(m.b)&&m.a!==m.b&&Array.isArray(m.tips),"book");const E=new Map;const add=(i,j,w)=>{need(vertex(i)&&vertex(j)&&i!==j&&validAmp(w),"edge");let k=key(i,j);need(!E.has(k),"duplicate edge");E.set(k,w);};add(m.a,m.b,m.x);for(let [c,u,v] of m.tips){add(m.a,c,u);add(m.b,c,v);}return new Map([...E].filter(e=>e[1]));}));
 need(modes.length===1920,"initial");
 const loads=ms=>{const L=new Map;for(const M of ms)for(const [k,x] of M)L.set(k,(L.get(k)||0)+Math.abs(x));return L};
 let L=loads(modes);const initialKeys=L.size,roundSizes=[];
 const vertices=M=>new Set([...M.keys()].flatMap(k=>[Math.floor(k/n),k%n]));
 for(const round of rounds){
  need(round.modeCount===modes.length,"round input");let used=new Set,merge=new Map,remove=new Set;
  for(const {a,b,shared,mask} of round.chosen){
   need(Number.isInteger(a)&&Number.isInteger(b)&&a>=0&&b>=0&&a<modes.length&&b<modes.length&&a!==b&&!used.has(a)&&!used.has(b),"pair");
   used.add(a);used.add(b);let V=vertices(modes[a]),U=vertices(modes[b]);let inter=[...V].filter(i=>U.has(i)).sort((a,b)=>a-b);
   need(inter.length>0&&inter.length<=31&&JSON.stringify(inter)===JSON.stringify(shared)&&Number.isInteger(mask)&&mask>=0&&mask<2**(inter.length-1),"gauge");
   let g=new Map(inter.map((i,j)=>[i,j===0?1:(Math.floor(mask/2**(j-1))%2?-1:1)])),M=new Map(modes[a]);
   for(const [k,x] of modes[b]){let i=Math.floor(k/n),j=k%n,v=(M.get(k)||0)+x*(g.get(i)||1)*(g.get(j)||1);need(validAmp(v),"merged amp");if(v)M.set(k,v);else M.delete(k);}
   merge.set(a,M);remove.add(b);
  }
  modes=modes.flatMap((M,i)=>remove.has(i)?[]:[merge.get(i)||M]);need(modes.length===round.remainingModes,"round count");let next=loads(modes);for(const [k,x] of next)need(x<=L.get(k),"capacity load increased");L=next;roundSizes.push(modes.length);
 }
 need(modes.length===216&&L.size===47320&&obs.modeTotals.length===modes.length,"final sizes");
 let csum=0n,qsum=0n,ubsum=0n,absum=0n,pairs=0,edges=0,results=[];
 for(let r=0;r<modes.length;r++){
  const M=modes[r],N=new Map;edges+=M.size;
  for(const [k,x] of M){let i=Math.floor(k/n),j=k%n;if(!N.has(i))N.set(i,[]);if(!N.has(j))N.set(j,[]);N.get(i).push([j,BigInt(x)]);N.get(j).push([i,BigInt(x)]);}
  const P=new Map;
  for(const vs of N.values())for(let a=0;a<vs.length;a++)for(let b=a;b<vs.length;b++){
   let [i,x]=vs[a],[k,y]=vs[b],z=x*y,t=key(i,k),v=P.get(t)||[0n,0n];if(z>=0n)v[0]+=z;else v[1]-=z;P.set(t,v);pairs++;
  }
  let pos4=0n,abs4=0n;
  for(const [k,[p,m]] of P){let w=Math.floor(k/n)===k%n?1n:2n;pos4+=w*(p*p+m*m);abs4+=w*(p+m)**2n;}
  let Q=3n*B**2n*pos4,QA=3n*B**2n*abs4,c=BigInt(obs.modeTotals[r].cubic),q=BigInt(obs.modeTotals[r].quartic);
  need(q<=Q&&Q<=QA,"majorant contradiction "+r);csum+=c;qsum+=q;ubsum+=Q;absum+=QA;
  results.push({mode:r,edges:M.size,vertices:N.size,cubic:String(c),archivedQuartic:String(q),upperQuartic:String(Q),absoluteUpperQuartic:String(QA),exactCorrection:String(c+q),majorantCorrection:String(c+Q),exactShrinkDerivative:String(3n*c+4n*q),majorantShrinkDerivative:String(3n*c+4n*Q)});
 }
 need(edges===48940&&csum===BigInt(obs.cubic)&&qsum===BigInt(obs.quartic),"archived sums");
 const base=4347525749574714773367495662280747417382535450880n+4363129905016370302137679359058597051177306312960n;
 const num=base+csum+qsum;need(num===8710655458626912557398826228537091205669028464144n,"published endpoint");
 const cutoffs=[["Iqbal exact",3402599865074642607619208992710681433031188189n,112897522567561279654024573755282330124025856000n],["0.0301388355",301388355n,10n**10n],["0.0301388354",301388354n,10n**10n],["original Sparks",8710655499504559504292527764205566807148605178768n,H],["0.0301388350",301388350n,10n**10n]];
 const summarize=field=>{
  let ordered=[...results].sort((a,b)=>{let x=BigInt(a[field]),y=BigInt(b[field]);return x<y?-1:x>y?1:a.mode-b.mode}),f=base;let best=base;const states=[{k:0,numerator:String(base),modes:[],edges:0}];let ids=[],e=0;
  for(const row of ordered){let d=BigInt(row[field]);if(d>=0n)break;f+=d;ids.push(row.mode);e+=row.edges;states.push({k:ids.length,numerator:String(f),modes:[...ids],edges:e});best=f;}
  return {field,negativeModes:ids.length,bestNumerator:String(best),targets:cutoffs.map(([name,a,b])=>{let s=states.find(x=>BigInt(x.numerator)*b<a*H);return {name,minimumModes:s?.k??null,numerator:s?.numerator??null,edges:s?.edges??null,modes:s?.modes??null,priorNumerator:s&&s.k>0?states[s.k-1].numerator:null}})};
 };
 const iq=3402599865074642607619208992710681433031188189n,iqd=112897522567561279654024573755282330124025856000n;need(base*iqd===iq*H,"base vs public exact reference");
 return {n,D,H:String(H),roundSizes,initialKeys,finalKeys:L.size,edges,pairs,cubic:String(csum),quartic:String(qsum),upperQuartic:String(ubsum),absoluteUpperQuartic:String(absum),base:String(base),publishedNumerator:String(num),allModeMajorantNumerator:String(base+csum+ubsum),exactShrinkNonimproving:results.filter(r=>BigInt(r.cubic)<0n&&BigInt(r.exactShrinkDerivative)<=0n).length,majorantShrinkNonimproving:results.filter(r=>BigInt(r.cubic)<0n&&BigInt(r.majorantShrinkDerivative)<=0n).length,subsetExact:summarize("exactCorrection"),subsetMajorant:summarize("majorantCorrection"),results};
}
const fs=require('fs'),path=require('path'),crypto=require('crypto');
const root=process.argv[2]; if(!root)throw Error('usage: node majorant.cjs PUBLIC_PACKAGE_ROOT');
const pins=[{"path":"book_witness_0.json","sha":"167e2796be511bd83ab33c692a3ff8f5c2f5ac71"},{"path":"book_witness_1.json","sha":"9a624f60902f264420228e68f7890706f41f60d8"},{"path":"book_witness_2.json","sha":"18008991680a71eaa4b013a2b1dd3906565fd7db"},{"path":"book_witness_3.json","sha":"ebf7241c84355cd219d209c9fe78359dcb49eb40"},{"path":"book_witness_4.json","sha":"5cc73f6060e82be44563165426ef68b7905ee763"},{"path":"book_witness_5.json","sha":"bef9feccca5b0c972668fc1dd7a3ab2ed3b0a04e"},{"path":"book_witness_6.json","sha":"fe69f2ca73ebb2f8ae565a515ba9c25a001ff731"},{"path":"book_witness_7.json","sha":"3add27d21366b9217f16e779a46bcdcaf2e66c9f"},{"path":"merge-20261211/merge_schedule.json","sha":"b406b46ce89b42f403aa140516420456f6dd2a75"},{"path":"merge-20261211/observed-results.json","sha":"7a53b4f3f324b59ecf1fe85836590d228813d222"}];
const data=pins.map(({path:p,sha})=>{let x=fs.readFileSync(path.join(root,p));let h=crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex');if(h!==sha)throw Error('Git blob mismatch '+p);return JSON.parse(x)});
console.log(JSON.stringify(reviewMajorant(data.slice(0,8),data[8],data[9]),null,2));
