// S077: direct exact arithmetic on 83 unchanged modes of the frozen public witness.
// This is a smaller fallback certificate, not a new optimized candidate or full base recount.
function verifySubset(W, books, ids) {
  const n=3840,D=1048576,DD=BigInt(D),need=(b,m)=>{if(!b)throw Error(m)};
  const R=W.red_probability_numerators;
  need(W.schema==="rational-step-graphon-v1"&&W.edge_probability_denominator===D&&W.block_weights.length===n&&W.block_weights.every(w=>w===1)&&R.length===n&&R.every(r=>r.length===n),"base schema");
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)need(Number.isSafeInteger(R[i][j])&&R[i][j]>=0&&R[i][j]<=D&&R[i][j]===R[j][i],"base validity");
  need(books.length===1920&&ids.length>0&&new Set(ids).size===ids.length,"mode index coverage");
  const cap=new Map(),records=[],bits=new Uint16Array(n);
  let cubic=0n,quartic=0n,triangles=0,walks=0,dotTerms=0,nonzero=0;
  for(const id of ids){
    need(Number.isInteger(id)&&id>=0&&id<books.length,"mode index");
    const {a,b,x,tips}=books[id],adj=new Map(),seen=new Set();
    need(Number.isInteger(a)&&Number.isInteger(b)&&a>=0&&a<b&&b<n&&Array.isArray(tips),"book schema");
    function add(i,j,v){
      need(Number.isInteger(i)&&Number.isInteger(j)&&i>=0&&j>=0&&i<n&&j<n&&i!==j&&Number.isSafeInteger(v),"edge schema");
      const key=Math.min(i,j)*n+Math.max(i,j);
      need(!seen.has(key),"duplicate within mode");seen.add(key);
      const load=(cap.get(key)||0)+Math.abs(v);
      need(Number.isSafeInteger(load)&&load<=Math.min(R[i][j],D-R[i][j]),"joint capacity");
      cap.set(key,load);
      if(v===0)return;
      nonzero++;
      if(!adj.has(i))adj.set(i,new Map());
      if(!adj.has(j))adj.set(j,new Map());
      adj.get(i).set(j,BigInt(v));adj.get(j).set(i,BigInt(v));
    }
    add(a,b,x);
    for(const t of tips){need(Array.isArray(t)&&t.length===3,"tip tuple");add(a,t[0],t[1]);add(b,t[0],t[2]);}
    for(const i of adj.keys())bits[i]++;
    let c3=0n,c4=0n,tc=0,wc=0;
    for(const [i,ni] of adj)for(const [j,ij] of ni)for(const [k,jk] of adj.get(j)){
      if(i<j&&j<k&&ni.has(k)){
        let q=0n;
        for(let l=0;l<n;l++){
          const x=BigInt(R[i][l]),y=BigInt(R[j][l]),z=BigInt(R[k][l]);
          q+=x*y*z-(DD-x)*(DD-y)*(DD-z);
        }
        c3+=24n*ij*jk*ni.get(k)*q;tc++;dotTerms+=n;
      }
      for(const [l,kl] of adj.get(k))if(ni.has(l)){
        const u=BigInt(R[i][k]),v=BigInt(R[j][l]);
        c4+=3n*ij*jk*kl*ni.get(l)*(u*v+(DD-u)*(DD-v));wc++;
      }
    }
    cubic+=c3;quartic+=c4;triangles+=tc;walks+=wc;
    records.push({id,a,b,cubic:String(c3),quartic:String(c4),delta:String(c3+c4),triangles:tc,walks:wc});
  }
  let minSlack=D,children=0n;
  for(const [key,load] of cap){const i=Math.floor(key/n),j=key%n;minSlack=Math.min(minSlack,Math.min(R[i][j],D-R[i][j])-load);}
  for(const d of bits)children+=1n<<BigInt(d);
  return {records,triangles,walks,dotTerms,nonzero,capacityKeys:cap.size,minSlack,weightedClasses:String(children),cubic:String(cubic),quartic:String(quartic),delta:String(cubic+quartic)};
}

const ids=[246,242,248,255,250,258,252,502,1900,1078,403,249,247,257,256,253,259,245,241,1221,240,243,1238,1235,1076,1056,949,1397,1312,1289,491,1070,1044,1905,1909,660,678,1436,332,1408,1438,1417,326,483,665,1640,679,1645,254,244,1654,668,251,667,675,671,1203,677,425,1254,1440,1384,669,1214,1387,1202,1217,1476,1218,329,1048,661,331,1372,1205,335,1390,320,322,664,940,955,920];
const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto"),zlib=require("node:zlib");
const [base,dir]=process.argv.slice(2);if(!base||!dir)throw Error("usage: node verify_short.cjs BASE.gz WITNESS_DIR");
const sha=b=>crypto.createHash("sha256").update(b).digest("hex"),raw=fs.readFileSync(base);
if(sha(raw)!=="c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e")throw Error("base SHA-256 mismatch");
const digests=["f2ccb3fad23deb839ec0f3a39300686e254b2fbec0a4b17e33d05e8e492bfde6","9e886958ce5c6fc9be475533aae38649c19458479a61e5aecab280485955bceb","35955ecde9303b077af30f9218d9000d1f4b71310f56d872e61b8372d0d47213","9be39ec7e955d1cd6a7235d947ea1e7bb5a85c4b40bc3d6b00fb547e81fe14fe","868246556670185bef5138655be87b628fbf92aa4c203d1790c13aa358d209a2","2dda1dc8a349885a0ec5cd5c3ea29bc47dae5ecc54b1aa02671d4f6cbcc24272","e6122b3d67cd3767e31e9d672d22cc71dd053ae0c5f7ecc5aaecafd3f053b714","ec322e08687d529b6f50c161fee7ab3684bb686405a5b023ee89558daee79d31"];
const books=digests.flatMap((h,i)=>{const b=fs.readFileSync(path.join(dir,"book_witness_"+i+".json"));if(sha(b)!==h)throw Error("witness SHA-256 mismatch "+i);return JSON.parse(b)});
const result=verifySubset(JSON.parse(zlib.gunzipSync(raw)),books,ids);
const B=4347525749574714773367495662280747417382535450880n+4363129905016370302137679359058597051177306312960n,H=3840n**4n*1048576n**6n;
const N=B+BigInt(result.delta);if(N*10n**10n>=301388355n*H)throw Error("fallback threshold not attained");
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
const g=gcd(N,H);console.log(JSON.stringify({...result,baseScope:"Previously independently verified Iqbal base, not recounted by this script",fraction:String(N/g)+"/"+String(H/g),roundedUpper:"0.0301388355"},null,2));
