// Recover the actual per-height lower credits from the pinned author-side
// occupancy evaluator, preserving its numerical algorithm and all checks.
// No third-party source input is embedded here.
const fs=require("fs"),crypto=require("crypto");
function pinned(path,allowed){
 const b=fs.readFileSync(path),id=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");
 if(!allowed.includes(id))throw Error("unexpected blob "+id+" for "+path);
 return {id,text:b.toString("utf8")};
}
function extract(source,hist,paths,prior,ids){
 const ok=(v,m)=>{if(!v)throw Error(m)};
 let s=source.split("const fs=require('fs');")[0];
 const edits=[
 ["let b=rr.b,B=0n,choose=1n;","let b=rr.b,B=0n,choose=1n,credits=Array(b+1).fill('0');"],
 ["B+=choose*w;edges++;","credits[k]=String(w);B+=choose*w;edges++;"],
 ["priorBoundDominated:true});","priorBoundDominated:true,credits});"]];
 for(const [a,b] of edits){ok(s.split(a).length===2,"instrumentation mismatch "+a);s=s.replace(a,b)}
 const out=new Function("hist","rates",s+"\nreturn occupancyAudit(hist,rates);")(hist,paths);
 const D=1n<<176n,E=3254911033690990776061278018232125n,Ed=10384593717069655257060992658440192n,
 floor=313436531305n,rateDen=1000000000000n,ceil=(x,y)=>(x+y-1n)/y;
 function weighted(a){let n=a.length-1,c=1n,v=0n;for(let k=0;k<=n;k++){v+=c*BigInt(a[k]);if(k<n)c=c*BigInt(n-k)/BigInt(k+1)}return v}
 const rows=[];
 for(const x of out.results){
  const prev=prior.results.find(y=>y.b===x.b),p=paths.results.find(y=>y.b===x.b);
  ok(x.lowerNum===prev.lowerNum&&x.den===prev.den&&x.floor===prev.floor&&weighted(x.credits)===BigInt(x.lowerNum),"aggregate mismatch");
  let eta=Array.from({length:x.b},(_,h)=>{
   const orientation=+p.paths[h%3][Math.floor(h/3)];ok(orientation===0||orientation===1,"orientation");
   let s=orientation===0?h:x.b-1-h,loss=ceil(D,1n<<BigInt(x.b-1-s));
   let a=D*E/Ed-loss;return String(a<0n?0n:a);
  });
  const en=weighted(eta),ed=D<<BigInt(x.b-1);
  ok(en*rateDen>floor*ed,"eta floor");
  ok([...x.credits,...eta].every(v=>BigInt(v)>=0n&&BigInt(v)<=D),"credit range");
  rows.push({b:x.b,Bfloor:p.BFloor,etaFloor:String(floor),Bcredits:x.credits,etaCredits:eta,
   Bnumerator:x.lowerNum,Bdenominator:x.den,etaNumerator:String(en),etaDenominator:String(ed),
   BmatchesArchive:true,etaStrict:en*rateDen>floor*ed});
 }
 return {schema:"falsifai.capset.height-credits.v1",D:String(D),rateDen:String(rateDen),
 source:ids,rows,counts:{B:rows.reduce((a,x)=>a+x.Bcredits.length,0),eta:rows.reduce((a,x)=>a+x.etaCredits.length,0)},
 scope:"Per-height lower credits, not exact GL acceptance counts. Instrumented original occupancy core; no source table redistribution; eta conservative finite conditioning."};
}
if(require.main===module){
 if(process.argv.length!==6)throw Error("usage: node extract-height-credits.cjs occupancy.cjs histogram.json ORIENTATION_PATHS.json POSITIVE_OCCUPANCY_RESULTS.json");
 const o=pinned(process.argv[2],["c8d4e0943ea79e5ef73a69c954f74d4ee651375d"]),
 h=pinned(process.argv[3],["23b8b9605fcf339a99ed4fcb6bd2b99df88306bc","5b4f5c0e934d38391694ab4655e49a567254ef9b"]),
 p=pinned(process.argv[4],["89fd395508f3ff8efa3e5939033eaacc2ff0a635"]),
 a=pinned(process.argv[5],["46063a6d5fc4ce2269323fa6346f024087ea2d3d"]);
 console.log(JSON.stringify(extract(o.text,JSON.parse(h.text),JSON.parse(p.text),JSON.parse(a.text),{histogram:h.id,occupancy:o.id,paths:p.id,prior:a.id}),null,2));
}
module.exports={extract};
