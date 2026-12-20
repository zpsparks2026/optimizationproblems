/* Independently authored exact verifier. No inherited word lists included. */
export function verify(raw,blob,delta={src:15,dst:17,word:10695},q=1571689854470080843n,k=64){
 const need=(c,m)=>{if(!c)throw Error(m)};
 need(blob==="67ec97602b6d7ab2c6a1a65f6b82af3ee1a47c1a","wrong source");
 const g=JSON.parse(raw.replace(/(?<=[:\[,]\s*)\d{16,}(?=\s*[,\]}])/g,m=>'"'+m+'"'));
 const n=g.num_states,b=g.bits,d=10n**18n;need(n===26&&b===15,"source dimensions");need(Number.isInteger(delta.src)&&Number.isInteger(delta.dst)&&Number.isInteger(delta.word)&&delta.src>=0&&delta.src<n&&delta.dst>=0&&delta.dst<n&&delta.word>=0&&delta.word<(1<<b),"delta shape");
 const M=Array.from({length:n},()=>Array(n).fill(0n)),out=Array.from({length:n},()=>[]),keys=new Set;
 for(const e of g.edges){
  need(Number.isInteger(e.src)&&Number.isInteger(e.dst)&&e.src>=0&&e.src<n&&e.dst>=0&&e.dst<n&&e.words.length>0,"edge shape");const key=e.src*n+e.dst;need(!keys.has(key),"duplicate edge");keys.add(key);
  const words=e.words.slice();need(words.every(w=>Number.isInteger(w)&&w>=0&&w<(1<<b))&&new Set(words).size===words.length,"word shape");
  M[e.src][e.dst]=BigInt(words.length);out[e.src].push({dst:e.dst,words});
 }
 const oldCount=M.flat().reduce((x,y)=>x+y,0n);need(oldCount===8605n,"old count");
 let target=out[delta.src].find(e=>e.dst===delta.dst);if(!target){target={dst:delta.dst,words:[]};out[delta.src].push(target);}
 need(!target.words.includes(delta.word),"duplicate delta");target.words.push(delta.word);
 const N=M.map(row=>row.slice());N[delta.src][delta.dst]++;
 for(let s=0;s<n;s++){out[s].sort((a,b)=>a.dst-b.dst);for(const e of out[s]){
  e.src=s;e.words.sort((a,b)=>a-b);e.all=(1n<<BigInt(e.words.length))-1n;e.one=Array(b).fill(0n);
  for(let i=0;i<e.words.length;i++)for(let j=0;j<b;j++)if(e.words[i]&(1<<j))e.one[j]|=1n<<BigInt(i);
  e.zero=e.one.map(x=>e.all^x);
 }}
 let queries=0,pairProbes=0,visits=0,sameDestChecks=0;
 function exists(A,B,C,nonconstant){
  queries++;
  if(!nonconstant)[A,B,C]=[A,B,C].sort((a,b)=>a.words.length-b.words.length);
  else need(A===B&&B===C,"nonconstant special shape");
  for(let i=0;i<A.words.length;i++)for(let j=A===B?i:0;j<B.words.length;j++){
   pairProbes++;const x=A.words[i],y=B.words[j];let mask=C.all,o=x&y,z=x^y;
   while(o&&mask){let t=o&-o;mask&=C.one[31-Math.clz32(t)];o^=t;}
   while(z&&mask){let t=z&-z;mask&=C.zero[31-Math.clz32(t)];z^=t;}
   if(nonconstant&&x===y)mask&=C.all^(1n<<BigInt(i));
   if(mask)return true;
  }return false;
 }
 const R=new Set,Q=[],id=(a,b,c)=>(a*n+b)*n+c,sorted=(a,b,c)=>[a,b,c].sort((a,b)=>a-b);
 function add(a,b,c){const [i,j,l]=sorted(a,b,c),key=id(i,j,l);need(!(i===0&&j===1&&l===1),"forbidden terminal triple");if(!R.has(key)){R.add(key);Q.push([i,j,l]);}}
 add(0,0,0);add(0,0,1);add(1,1,1);
 for(let t=0;t<Q.length;t++){
  const [a,b,c]=Q[t];
  for(const A of out[a])for(const B of out[b])for(const C of out[c]){
   if(a===b&&A.dst>B.dst||b===c&&B.dst>C.dst)continue;visits++;
   const [i,j,l]=sorted(A.dst,B.dst,C.dst);
   if(i===l){sameDestChecks++;
    const same=a===c;need(!exists(A,B,C,same),"same destination violation");
    if(same)add(i,i,i);
   }else if(!R.has(id(i,j,l))&&exists(A,B,C,false))add(i,j,l);
  }
 }
 const v=g.certificate.v.map(BigInt),u=Array.from({length:n},(_,i)=>i<2?1n:0n);need(v.length===n&&v.every(x=>x>0n),"positive v");
 const mul=(A,x)=>A.map(row=>row.reduce((s,c,i)=>s+c*x[i],0n)),D0=1571689854470080130n,B=BigInt(b);
 need(mul(M,v).every((x,i)=>x*d**B<v[i]*D0**B),"old upper");need(q>D0,"gain");
 let w=v.slice();for(let j=0;j<k;j++)w=mul(N,w);
 let s=0;for(let i=1;i<n;i++)if(w[i]*v[s]<w[s]*v[i])s=i;
 const pow=B*BigInt(k),base=v[s]*q**pow,diff=w[s]*d**pow-base;need(diff>0n&&w.every((x,i)=>x*v[s]>=w[s]*v[i]),"block inequality");
 let t=u.slice();for(let i=0;i<3;i++)t=mul(N,t);
 need(t.every(x=>x>0n),"terminal reachability");const D=t.map((x,i)=>(v[i]+x-1n)/x).reduce((a,b)=>a>b?a:b);
 const E=3n*B+2n,L=(v[0]+v[1])*d**E,F=D*q**E,h=F>=L?(F-L)*base/(L*diff)+1n:0n;
 need((base+h*diff)*L>base*F,"finite transfer");need(h===0n||(base+(h-1n)*diff)*L<=base*F,"minimal Bernoulli count");
 need(w[s]*d**pow<=v[s]*(q+1n)**pow,"one-digit control");
 let w0=v.slice();for(let j=0;j<k;j++)w0=mul(M,w0);need(w0.some((x,i)=>x*d**pow<=v[i]*q**pow),"missing-word control");
 return {status:"PASS",sourceBlob:blob,delta,states:n,edges:out.reduce((a,b)=>a+b.length,0),words:Number(oldCount+1n),reachableSortedTriples:Q.length,edgeTripleVisits:visits,exactQueries:queries,pairProbes,sameDestinationChecks:sameDestChecks,oldStrictUpperNumerator:String(D0),numerator:String(q),denominator:String(d),blockPower:k,minRow:s,D:String(D),h:String(h),walkLength:String(3n+BigInt(k)*h),dimension:String(B*(3n+BigInt(k)*h)+2n),strictRows:n,controls:{raisedDigitRejected:true,missingWordRejected:true},scope:"Author-side exact computational proof; not independent external verification, Lean, or native receipt"};
}
