// Exact independent Q80 shard transport verifier. No production claim.
function sha256(s){
  if(typeof s!=="string"||/[^\x00-\x7f]/.test(s))throw Error("ASCII");
  const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
  const H=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19];
  const r=(x,n)=>(x>>>n)|(x<<(32-n)), W=new Uint32Array(64), len=s.length, padded=Math.ceil((len+9)/64)*64, bits=BigInt(len)*8n;
  function byte(i){return i<len?s.charCodeAt(i):i===len?128:i>=padded-8?Number((bits>>BigInt(8*(padded-1-i)))&255n):0;}
  for(let o=0;o<padded;o+=64){
    for(let i=0;i<16;i++)W[i]=(byte(o+4*i)<<24)|(byte(o+4*i+1)<<16)|(byte(o+4*i+2)<<8)|byte(o+4*i+3);
    for(let i=16;i<64;i++){let x=W[i-15],y=W[i-2];W[i]=(W[i-16]+(r(x,7)^r(x,18)^(x>>>3))+W[i-7]+(r(y,17)^r(y,19)^(y>>>10)))>>>0;}
    let [a,b,c,d,e,f,g,h]=H;
    for(let i=0;i<64;i++){let t1=(h+(r(e,6)^r(e,11)^r(e,25))+((e&f)^(~e&g))+K[i]+W[i])>>>0,t2=((r(a,2)^r(a,13)^r(a,22))+((a&b)^(a&c)^(b&c)))>>>0;h=g;g=f;f=e;e=(d+t1)>>>0;d=c;c=b;b=a;a=(t1+t2)>>>0;}
    [a,b,c,d,e,f,g,h].forEach((x,i)=>H[i]=(H[i]+x)>>>0);
  }
  return H.map(x=>x.toString(16).padStart(8,"0")).join("");
}
function merge(planText, trustedPlanHash, profileText, shardTexts, hash=sha256){
  const Q=1n<<62n, OUT=1n<<18n, MAX=1n<<63n;
  const ck=(c,s)=>{if(!c)throw Error(s);}, abs=x=>x<0n?-x:x;
  const hex=s=>typeof s==="string"&&/^[0-9a-f]{64}$/.test(s);
  const canonical=s=>{ck(typeof s==="string"&&/^[\x20-\x7e]+$/.test(s),"ASCII canonical");let v=JSON.parse(s);ck(JSON.stringify(v)===s,"noncanonical/duplicate keys");return v;};
  const keys=(v,a)=>ck(v&&typeof v==="object"&&!Array.isArray(v)&&Object.keys(v).sort().join(",")===a.slice().sort().join(","),"schema");
  const integer=(x,limit)=>{ck(typeof x==="string"&&/^(0|-?[1-9][0-9]*)$/.test(x)&&x.length<=40,"integer encoding");let n=BigInt(x);ck(abs(n)<=limit,"integer width");return n;};
  const rn=(x,d)=>{let a=abs(x),q=a/d,r=a%d;return (x<0n?-1n:1n)*(q+(2n*r>=d?1n:0n));};
  const root=x=>{if(x===0n)return 0n;let l=0n,h=1n;while(h*h<x)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m*m>=x)h=m;else l=m;}return h;};
  ck(hex(trustedPlanHash)&&hash(planText)===trustedPlanHash,"untrusted plan");
  const p=canonical(planText);keys(p,["schema","n","m","profile_sha256","producer_sha256","shards"]);
  ck(p.schema==="kgagg-shards-v1"&&Number.isSafeInteger(p.n)&&p.n>=1&&p.n<=1401&&p.n%2===1&&Number.isSafeInteger(p.m)&&p.m>=0&&p.m<=2100,"dimensions");
  ck(hex(p.profile_sha256)&&hex(p.producer_sha256)&&hash(profileText)===p.profile_sha256,"profile identity");
  const {n,m}=p,total=(m+1)*(m+2)/2,slots=(n+1)*(n+3)/4;
  const v=canonical(profileText);keys(v,["A","C","lin"]);
  function mat(a){ck(Array.isArray(a)&&a.length===m+1,"rows");return a.map(row=>{ck(Array.isArray(row)&&row.length===n+1,"cols");return row.map(x=>integer(x,MAX-1n));});}
  const A=mat(v.A),C=mat(v.C);ck(Array.isArray(v.lin)&&v.lin.length===n+1,"lin shape");
  const lin=v.lin.map(x=>integer(x,MAX-1n));
  let an=0n;for(const row of A)an+=root(row.reduce((s,x)=>s+x*x,0n));ck(an*an<17000n*Q*Q,"A norm");
  ck(C[0][0]===Q,"C zero mode");for(let i=0;i<=n;i++){if(i%2===0)ck(A[0][i]===0n&&lin[i]===0n,"parity");if(i)ck(C[0][i]===0n,"C zero mode");}
  ck(Array.isArray(p.shards)&&p.shards.length>0&&Array.isArray(shardTexts)&&shardTexts.length===p.shards.length,"shard count");
  const acc=Array(slots).fill(0n);let next=0;
  for(let k=0;k<p.shards.length;k++){
    const e=p.shards[k];keys(e,["lo","hi","sha256","pair_input_sha256"]);
    ck(Number.isSafeInteger(e.lo)&&Number.isSafeInteger(e.hi)&&e.lo===next&&e.hi>e.lo&&e.hi<=total&&hex(e.sha256)&&hex(e.pair_input_sha256),"range/manifest");
    const s=shardTexts[k];ck(hash(s)===e.sha256,"shard identity");const x=canonical(s);keys(x,["schema","lo","hi","profile_sha256","producer_sha256","pair_input_sha256","acc"]);
    ck(x.schema==="kgagg-q80-v1"&&x.lo===e.lo&&x.hi===e.hi&&x.profile_sha256===p.profile_sha256&&x.producer_sha256===p.producer_sha256&&x.pair_input_sha256===e.pair_input_sha256,"shard binding");
    ck(Array.isArray(x.acc)&&x.acc.length===slots,"acc shape");
    // |A|<2Q, |V_d|<=1.01Q; 2*nearest(nearest(A_i A_k/Q)*V_d/2^44) < 2^84.
    const bound=BigInt(e.hi-e.lo)*(1n<<84n);
    for(let j=0;j<slots;j++)acc[j]+=integer(x.acc[j],bound);
    next=e.hi;
  }
  ck(next===total,"incomplete coverage");
  const q4=Q**4n,q5=q4*Q,base=A.map((row,i)=>row[0]*C[i][0]**3n);
  const out=[];let mass=0n,k=0;
  for(let j=0;j<=n;j++){
    for(let d=1-(j&1);d<=n-j;d+=2){
      let val=rn(acc[k++],OUT);
      if(j===0){let t=base.reduce((s,b,i)=>s+b*C[i][d],0n),l=lin[d];val+=rn(4n*(-2n*t*l+l*l*q4),q5);}
      ck(val>=-MAX&&val<MAX,"output width");mass+=abs(val);ck(2n*mass<=3n*Q,"output mass");out.push([j,d,val.toString()]);
    }
  }
  ck(k===slots,"slot count");return {schema:"kgagg-q62-v1",plan_sha256:trustedPlanHash,n,m,total,slots,mass:mass.toString(),rows:out};
}
if(typeof module!=="undefined")module.exports={sha256,merge};
