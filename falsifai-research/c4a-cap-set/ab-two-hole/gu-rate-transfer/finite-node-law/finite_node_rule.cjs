/* Finite node evaluator using arbitrary-size binary echelon bases. The pinned source table is read locally, not redistributed. */
function makeFiniteNode(source,b,columns,flipMask=0n,swap=false) {
 const check=(x,m)=>{if(!x)throw Error(m)}, n=2*b+11,R=n-7, all=(1n<<BigInt(b))-1n;
 check(Number.isSafeInteger(b)&&b>=7&&columns.length===b,"arity or columns");
 check(columns.every(v=>typeof v==="bigint"&&v>=0n&&v<(1n<<BigInt(n)))&&flipMask>=0n&&flipMask<=all,"column or sign mask range");
 const masks=source.match(/def outgoing\s*:\s*Array ℕ\s*:=\s*#\[([\s\S]*?)\]/)[1].match(/\d+/g).map(Number);
 check(masks.length===200,"source flag length");
 const widths=[1,2,2,1,1],offset=[0,1,3,5,6],rad=[1,2,10,50,100],base=[0,1,4,7,8],images=[1,3,5,9,15];
 const digit=(p,i)=>Math.floor(p/rad[i])%(widths[i]===1?2:5);
 const bitIndex=x=>x.toString(2).length-1, pop=x=>{let k=0;for(;x;x&=x-1n)k++;return k}, parity=x=>{let k=0;for(;x;x&=x-1)k^=1;return k};
 const fw=Array.from({length:200},()=>[]),rv=Array.from({length:200},()=>[]);
 for(let p=0;p<200;p++){let seen=0;for(let i=0;i<5;i++){let x=digit(p,i),ys=x===0?(widths[i]===1?[1]:[1,2,3]):(widths[i]===2&&x<4?[4]:[]);for(let y of ys){let k=base[i]+(x===0?y-1:0);if((masks[p]>>k)&1){let q=p+(y-x)*rad[i];fw[p].push({q,i});rv[q].push({q:p,i});seen|=1<<k}}}check(seen===masks[p],"illegal source flag")}
 for(let side of [fw,rv])for(let es of side)check(es.length<=2&&new Set(es.map(e=>e.i)).size<=1,"source branch bound");
 let planes=[];for(let a=0;a<256;a++){let vs=[];for(let j=0;j<8;j++)if((a>>j)&1)vs.push(j);if(vs.length===4&&vs.reduce((x,y)=>x^y,0)===0)planes.push(BigInt(a))}
 const code=k=>k>=5&&k<=b-5?planes.map(p=>((1n<<BigInt(k-4))-1n)|(p<<BigInt(k-4))):[];
 let cache=new Map();
 function space(s){
  if(cache.has(s))return cache.get(s);
  const m=new Map();for(let a=s;a;a&=a-1n){let v=columns[bitIndex(a&-a)];while(v){let p=v&-v;if(m.has(p))v^=m.get(p);else{m.set(p,v);break}}}
  let piv=[...m.keys()].sort((x,y)=>x<y?-1:x>y?1:0),rows=piv.map(bitIndex),vs=piv.map(p=>m.get(p)),pm=piv.reduce((x,y)=>x|y,0n);
  const out={piv,rows,vs,pm,profiles:new Map()};if(cache.size>=256)cache.delete(cache.keys().next().value);cache.set(s,out);return out
 }
 const full=space(all),fullRank=full.rows.length===b&&full.rows[b-1]<R;
 function profile(V,start){
  if(V.profiles.has(start))return V.profiles.get(start);
  check(start>=0&&start+7<=n,"window");
  let p=0;for(let i=0;i<5;i++){let a=start+offset[i],w=widths[i],im=1;for(let j=0;j<V.rows.length;j++){let row=V.rows[j];if(row<a||row>=a+w)continue;let v=Number((V.vs[j]>>BigInt(a))&((1n<<BigInt(w))-1n)),prev=im;for(let u=0;u<(1<<w);u++)if((prev>>u)&1)im|=1<<(u^v)}let d=images.indexOf(im);check(d>=0,"local linear image");p+=d*rad[i]}
  V.profiles.set(start,p);return p
 }
 function readVector(V,want){let v=0n;for(let i=0;i<V.piv.length;i++)if((v^want)&V.piv[i])v^=V.vs[i];check((v&V.pm)===want,"pivot solve");return v}
 const prefix=(V,h)=>h===3?0:V.rows[h-4]+1;
 const member=(p,i,w)=>((images[digit(p,i)]>>w)&1)!==0;
 function upper(U,h){
  let candidates=code(h+2).filter(z=>(z&U.pm)===U.pm);if(candidates.length!==1)return 0;
  let e=bitIndex(candidates[0]^U.pm),start=prefix(U,h),p=profile(U,start),es=rv[p];if(!es.length)return 0;
  let i=es[0].i,a=start+offset[i],w=widths[i],d=digit(p,i);
  if(e>=a&&e<a+w){if(w!==2||d<1||d>3)return 0;let low=p-d*rad[i],index=fw[low].map(x=>x.q).sort((x,y)=>x-y).indexOf(p);return index===1?1:0}
  let v=-1;for(let t=1;t<(1<<w);t++)if(member(p,i,t)&&es.every(x=>!member(x.q,i,t))){v=t;break}if(v<0)return 0;
  let z=readVector(U,(BigInt(v)<<BigInt(a))&U.pm);return Number((z>>BigInt(e))&1n)
 }
 function lower(S,h){
  let candidates=code(h-1).filter(z=>(z&S.pm)===z);if(candidates.length!==1)return 0;
  let e=bitIndex(candidates[0]^S.pm),start=prefix(S,h),p=profile(S,start),es=fw[p];if(!es.length)return 0;
  let i=es[0].i,a=start+offset[i],w=widths[i],d=digit(p,i);
  if(e>=a&&e<a+w){if(w!==2||d<1||d>3)return 0;let up=p+(4-d)*rad[i],index=rv[up].map(x=>x.q).sort((x,y)=>x-y).indexOf(p);return index===1?1:0}
  let l=0;for(let t=1;t<(1<<w);t++){let nz=q=>Array.from({length:1<<w},(_,v)=>v).some(v=>member(q,i,v)&&parity(v&t));if(!nz(p)&&es.every(x=>nz(x.q))){l=t;break}}if(!l)return 0;
  let z=readVector(S,1n<<BigInt(e));return parity(Number((z>>BigInt(a))&BigInt(l)))
 }
 function evaluate(plus,zero=-1){
  check(typeof plus==="bigint"&&plus>=0n&&plus<=all&&Number.isInteger(zero)&&zero>=-1&&zero<b,"word encoding");
  let z=zero<0?0n:1n<<BigInt(zero);check(!(plus&z),"plus at zero");if(!fullRank)return null;
  plus^=flipMask&(all^z);let k=pop(plus),pi=((2*k-(b-Number(zero>=0)))%3+3)%3;
  if(zero<0){let X=space(plus);return code(k).includes(X.pm)?{colour:0,pi}:null}
  if(k<3){plus=all^plus^z;k=b-1-k}
  if(k<3)return null;let S=space(plus),U=space(plus|z),start=prefix(S,k);
  if(S.rows.slice(0,k-3).some((v,i)=>v!==U.rows[i]))return null;
  if(!fw[profile(S,start)].some(e=>e.q===profile(U,start)))return null;
  let colour=(lower(S,k)^upper(U,k))?-1:1;if(swap)colour=-colour;return {colour,pi}
 }
 return {evaluate,fullRank,space,profile,readVector}
}
function ruleTests(source){
 let rng=0x1a92c38dn,mask64=(1n<<64n)-1n;
 const rand=()=>{rng=(rng+0x9e3779b97f4a7c15n)&mask64;let z=rng;z=((z^(z>>30n))*0xbf58476d1ce4e5b9n)&mask64;z=((z^(z>>27n))*0x94d049bb133111ebn)&mask64;return Number((z^(z>>31n))&0xffffffffn)};
 const getBits=n=>{let v=0n;for(let i=0;i<n;i+=32)v|=BigInt(rand())<<BigInt(i);return v&((1n<<BigInt(n))-1n)}, count=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
 const check=(x,m)=>{if(!x)throw Error(m)};
 let small={matrices:0,subspaces:0,pivotSolves:0,profiles:0,mixedPairs:0,cycleCandidates:0,violations:0,rejectedRankControls:0},large=[];
 for(let t=0;t<4;t++){
  const b=10,n=31,N=1<<b,col=Array.from({length:b},()=>getBits(n)),rule=makeFiniteNode(source,b,col);
  if(!rule.fullRank)continue;small.matrices++;
  let spans=[[0n]],pivotMasks=[0n],hit=Array.from({length:N},()=>new Uint8Array(b));
  for(let s=1;s<N;s++){let l=s&-s,i=Math.log2(l),a=spans[s^l],v=col[i];spans[s]=a.concat(a.map(x=>x^v));pivotMasks[s]=spans[s].reduce((a,x)=>a|(x&-x),0n)}
  for(let s=0;s<N;s++){let V=rule.space(BigInt(s)),p=pivotMasks[s];check(V.pm===p,"actual pivot mismatch");small.subspaces++;
   for(let x of spans[s]){check(rule.readVector(V,x&p)===x,"actual vector mismatch");small.pivotSolves++}
   for(let start of [0,3,7,12]){let q=0;for(let [w,a,r] of [[1,0,1],[2,1,2],[2,3,10],[1,5,50],[1,6,100]]){let sh=BigInt(start+a),im=0;for(let x of spans[s])if(!(x&((1n<<sh)-1n)))im|=1<<Number((x>>sh)&((1n<<BigInt(w))-1n));q+=[1,3,5,9,15].indexOf(im)*r}check(q===rule.profile(V,start),"actual profile mismatch");small.profiles++}
   if(count(BigInt(s))>=3)for(let i=0;i<b;i++)if(!(s&(1<<i))){let v=rule.evaluate(BigInt(s),i);if(v)hit[s][i]=v.colour===1?1:2}
  }
  for(let s=0;s<N;s++){let x=rule.evaluate(BigInt(s));if(!x)continue;for(let i=0;i<b;i++)for(let j=i+1;j<b;j++){let a=1<<i,d=1<<j;let u,v;if((s&a)&&(s&d)){let z=s^a^d;u=rule.evaluate(BigInt(z),i);v=rule.evaluate(BigInt(z),j)}else if(!(s&a)&&!(s&d)){u=rule.evaluate(BigInt(s|a),j);v=rule.evaluate(BigInt(s|d),i)}else continue;if(u&&v){check(u.pi===x.pi&&v.pi===x.pi&&u.colour===-v.colour,"mixed violation");small.mixedPairs++}}}
  for(let s=0;s<N;s++)if(count(BigInt(s))>=2){let a=[];for(let i=0;i<b;i++)if(!(s&(1<<i)))a.push(i);for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)for(let k=j+1;k<a.length;k++)for(let d=0;d<2;d++){let x=a[i],y=a[d?k:j],z=a[d?j:k];small.cycleCandidates++;if(hit[s|(1<<x)][y]&&hit[s|(1<<y)][z]&&hit[s|(1<<z)][x])small.violations++}}
  const bad=col.slice();bad[0]=bad[1];let rejected=makeFiniteNode(source,b,bad);check(!rejected.fullRank&&rejected.evaluate(0n,0)===null,"rank control");small.rejectedRankControls++;
 }
 check(small.matrices>0&&small.mixedPairs>0&&small.violations===0,"small coverage");
 // A linear 32-bit xorshift stream is unsuitable for high-dimensional test matrices:
 // it is deliberately retained as a rank-failure control, not used for positive cases.
 let lin=0x1a92c38d;const linRand=()=>{lin^=lin<<13;lin^=lin>>>17;lin^=lin<<5;return lin>>>0};const badBits=n=>{let v=0n;for(let i=0;i<n;i+=32)v|=BigInt(linRand())<<BigInt(i);return v&((1n<<BigInt(n))-1n)};
 check(!makeFiniteNode(source,144,Array.from({length:144},()=>badBits(299))).fullRank,"linear PRNG rank control");
 for(let b of [144,182,183,252,641]){
  let n=2*b+11,col=Array.from({length:b},()=>getBits(n)),rule=makeFiniteNode(source,b,col);
  check(rule.fullRank,"large rank "+b);let result={b,rows:n,zeroFreeTested:0,acceptedZeroFree:0,mixedPairs:0,oneZeroTests:0};
  for(let j=0;j<40;j++){let x=getBits(b);result.zeroFreeTested++;let q=rule.evaluate(x);if(!q)continue;result.acceptedZeroFree++;let plus=[],minus=[];for(let i=0;i<b;i++)((x>>BigInt(i))&1n?plus:minus).push(i);
   for(let side of [plus,minus])for(let u=0;u<3;u++){let i=side[rand()%side.length],k=side[rand()%side.length];if(i===k)continue;let a=1n<<BigInt(i),c=1n<<BigInt(k),v,w;if(side===plus){let z=x^a^c;v=rule.evaluate(z,i);w=rule.evaluate(z,k)}else{v=rule.evaluate(x|a,k);w=rule.evaluate(x|c,i)}result.oneZeroTests+=2;if(v&&w){check(v.pi===q.pi&&w.pi===q.pi&&v.colour===-w.colour,"large mixed violation");result.mixedPairs++}}
  }
  large.push(result)
 }
 return {small,linearPrngRankControl:"rejected",large}
}
module.exports={makeFiniteNode};if(require.main===module){const fs=require('node:fs'),crypto=require('node:crypto'),raw=fs.readFileSync(process.argv[2]);const blob=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');if(blob!=='57f231d7846da6195f0bce23b5779efb80757313')throw Error('source blob mismatch');console.log(JSON.stringify(ruleTests(raw.toString('utf8')),null,2))}
