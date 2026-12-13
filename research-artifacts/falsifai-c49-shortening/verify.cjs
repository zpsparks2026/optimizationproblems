"use strict";
const EXPECT=["2964634304","4945754090","4945790419","6032870878"];
const Q=15679965224768030008n,DEN=10n**19n,S=10n**90n;
function assert(ok,message){if(!ok)throw Error(message)}
function sliceCounts(base,patch,fixed=7,bit=1,ports=[4,6]){
 const allowed=1010;
 assert(new Set([fixed,...ports]).size===3&&[fixed,...ports].every(i=>Number.isInteger(i)&&i>=0&&i<10&&(allowed&(1<<i))),"distinct right core coordinates required");
 assert(bit===0||bit===1,"fixed bit");
 const D=base.pendant_families,drop=new Set(patch.remove),P=base.products.filter((_,i)=>!drop.has(i)).concat(patch.add);
 assert(P.length===458,"product count");
 const count=[0n,0n,0n,0n],other=[0n,0n,0n,0n];
 for(const [L,R] of P){
   let l=0n;for(const [,a,b] of L)l+=BigInt(D[a].length)*BigInt(D[b].length);
   for(const [m,a,b] of R){
     const index=2*((m>>ports[0])&1)+((m>>ports[1])&1);
     const w=l*BigInt(D[a].length)*BigInt(D[b].length);
     (((m>>fixed)&1)===bit?count:other)[index]+=w;
   }
 }
 assert([...count,...other].reduce((a,b)=>a+b,0n)===30326721422n,"partition mismatch");
 return{count,other};
}
function expected(c){assert(c.map(String).every((x,i)=>x===EXPECT[i]),"selected port counts mismatch")}
function certify(c,q=Q){
 const [a,b,z,d]=c,den51=DEN**51n;
 const sign=u=>{const t=u**51n;assert(t>b*den51&&t>z*den51,"root branch");return(t-b*den51)*(t-z*den51)-a*d*den51**2n};
 assert(sign(q)<0n&&sign(q+1n)>0n,"exact Perron bracket failed");
 let H=[b,a,d,z].map(x=>S*x*den51/q**51n);
 for(let k=0;k<59;k++){const [u,v,w,x]=H;H=[u*u+v*w,u*v+v*x,w*u+x*w,w*v+x*x].map(y=>y/S)}
 const sum=(H[0]+H[2])*(a+b)+(H[1]+H[3])*(z+d);
 assert(sum*DEN**53n>S*q**53n,"finite strict chain inequality failed");
 return{q:String(q),den:String(DEN),squarings:59,chainLength:String((1n<<59n)+1n),scaledCountLower:String(sum),normalizedMatrix:H.map(String),strict:true};
}
function verifyShortened(base,patch,oldVerifier){
 const old=oldVerifier(base,patch);
 assert(old.total==="30326721422"&&old.productTriples===16116562&&old.productPairs===104653&&old.halfTriples===127190,"parent proof replay");
 const {count,other}=sliceCounts(base,patch);expected(count);
 const certificate=certify(count);
 const controls=[];
 function red(name,f){let rejected=false;try{f()}catch(e){rejected=true}assert(rejected,"control accepted "+name);controls.push(name)}
 red("opposite fixed value",()=>expected(sliceCounts(base,patch,7,0).count));
 red("wrong fixed core bit",()=>expected(sliceCounts(base,patch,8,1).count));
 red("wrong port",()=>expected(sliceCounts(base,patch,7,1,[4,5]).count));
 red("duplicate coordinate",()=>sliceCounts(base,patch,4,1,[4,6]));
 red("count tamper",()=>expected([count[0]+1n,...count.slice(1)]));
 red("one ULP higher bound",()=>certify(count,Q+1n));
 return{parentReplay:old,shortened:{fixedRightCoreBit:7,fixedValue:1,rightCorePortBits:[4,6],dimension:53,increment:51,counts:count.map(String),excludedCounts:other.map(String),total:String(count.reduce((a,b)=>a+b,0n)),excludedTotal:String(other.reduce((a,b)=>a+b,0n)),limitBracket:{lower:"1.5679965224768030008",upper:"1.5679965224768030009"},...certificate},controlsRejected:controls};
}

if(require.main===module){
 const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");
 if(process.argv.length!==3)throw Error("usage: node verify.cjs base-c49.json");
 function pinned(file,sha){const raw=fs.readFileSync(file),blob=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");assert(blob===sha,"Git blob mismatch: "+file);return raw}
 const base=JSON.parse(pinned(process.argv[2],"38bd6333b242a63ee301e3c09f71071bdb4c0308"));
 const prior=path.join(__dirname,"..","falsifai-c49");
 const patch=JSON.parse(pinned(path.join(prior,"delta.json"),"e1f883ce4e109fabee136bb15120491f1a3f2275"));
 const oldPath=path.join(prior,"verify.cjs");pinned(oldPath,"363194fbd664a35063070300a888cd24bcef233c");
 console.log(JSON.stringify(verifyShortened(base,patch,require(oldPath).verify),null,2));
}
module.exports={verifyShortened,sliceCounts,certify};
