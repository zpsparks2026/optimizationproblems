'use strict';
function directBound(cert,claims,ordinary){
 const need=(x,m)=>{if(!x)throw Error(m)};
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n};
 const q=(a,b=1n)=>{if(Array.isArray(a))return a;if(String(a).includes("/"))[a,b]=String(a).split("/");a=BigInt(a);b=BigInt(b);need(b>0n,"denominator");let g=gcd(a,b);return[a/g,b/g]};
 const add=(a,b)=>{a=q(a);b=q(b);return q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])};
 const mul=(a,b)=>{a=q(a);b=q(b);return q(a[0]*b[0],a[1]*b[1])};
 const sub=(a,b)=>add(a,mul(b,-1));
 const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
 const pair=["0,0","0,1","1,1"], triple=["0,0,0","0,0,1","0,1,1","1,1,1"];
 need(cert.M===25&&cert.lo.join()==="2.0,2.0161"&&cert.hi.join()==="2.0161,2.2403"&&cert.lam.every(x=>q(x)[0]>=0n),"certificate scope");
 let m=new Map();for(let x of claims.claims){const k=x.key.join();need((x.kind==="pair"?pair:x.kind==="triple"?triple:[]).includes(k)&&!m.has(k)&&q(x.lower)[0]>0n,"floor scope");m.set(k,x.lower)}
 need(m.size===7,"floor count");
 const o=ordinary.result;need(o.target.types.join()==="0,0,0"&&!o.target.marked&&o.certified&&!o.failed&&o.unresolved===0,"ordinary scope");
 need(o.boxes===2*(o.pass+o.exclude+o.mpass+o.refined+o.chordClosed)-1,"ordinary tree");
 let g=q(o.target.gain);need(g.join("/")==="72014820551303/1000000000000000000000","gain");
 let P=add(mul(cert.constants.W[0],22),mul(cert.constants.W[1],3));
 function count(k){let v=k.split(","),a=v.filter(x=>x==="0").length;return C(22,a)*C(3,v.length-a)}
 for(let k of pair)P=sub(P,mul(add(cert.constants.beta[k],m.get(k)),count(k)));
 for(let k of triple)P=add(P,mul(sub(cert.constants.kappa[k],m.get(k)),count(k)));
 need(C(22,3)===1540n&&22-2===20,"charge identity");
 return sub(P,mul(g,C(22,3))).join("/");
}

if(require.main===module){
 const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto"),{execFileSync}=require("node:child_process");
 const [publicPackage,upstream,claimFile,ordinaryFile,cubicPackage]=process.argv.slice(2);
 if(!publicPackage||!upstream||!claimFile||!ordinaryFile||!cubicPackage)throw Error("usage: node reconstruct_direct.cjs PUBLIC_PACKAGE UPSTREAM_CHECKOUT UNIFORM_CLAIMS ORDINARY_RESULT CUBIC_PACKAGE");
 const pkg=path.resolve(publicPackage),git=(dir,args)=>execFileSync("git",["-C",dir,...args],{encoding:"utf8"}).trim();
 const blob=b=>crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");
 const checked=(b,h)=>{if(blob(b)!==h)throw Error("blob mismatch "+h);return b};
 const read=(p,h)=>checked(fs.readFileSync(p),h);
 if(git(pkg,["rev-parse","HEAD"])!=="c7200f14eeb8d680df424b5a56ffc81bc6f5b5e1")throw Error("public source pin");
 const pins=JSON.parse(read(path.join(pkg,"SOURCE_PINS.json"),"8503d21ed59bd6a2688a7070ba2f2805a6cac99a"));
 if(git(upstream,["rev-parse","HEAD"])!==pins.revision)throw Error("upstream pin");
 const source=(p,h)=>JSON.parse(checked(execFileSync("git",["-C",upstream,"show",pins.revision+":"+pins.root+p],{maxBuffer:64*1024*1024}),h));
 read(path.join(__dirname,"derive_cross.cjs"),"f861f9a6853b897581211cd958c9a75cfb2bfd4e");
 const {derive,assemble,transfer}=require("./derive_cross.cjs")();
 let src=Object.fromEntries(["far","low","inner","blend"].map(k=>[k,source(...pins.sources[k])]));
 const cert=source(...pins.sources.binding),claim=JSON.parse(read(claimFile,"8ca904ece7af956650e7c4a9e02443de0d9cda87")),ordinary=JSON.parse(read(ordinaryFile,"34ed5afc9523403de1ccbcc01b18da3d11f948a3"));
 src.direct=directBound(cert,claim,ordinary);
 const refs=[
 ["large-family-cut","independent.cjs","d05a79e7fa285dcd60ea68374474eb291a922590","independent-result.json","509dbc17e07f19cf76c6cff4c1671e2562b0b5dd"],
 ["turning-simplex","audit.cjs","b50daadc17d7b883ab49f61970e738ec26fce82e","result.json","6b3473349fde01c98a1a4ae2068408ab43ba88be"]];
 const outputs={};for(let [name,script,sh,reference,rh] of refs){
   const dir=path.join(pkg,"supplements",name),p=path.join(dir,script);read(p,sh);let ref=JSON.parse(read(path.join(dir,reference),rh));
   let out=JSON.parse(execFileSync(script.endsWith(".py")?"python3":process.execPath,[p,...(name==="large-family-cut"?[path.resolve(upstream)]:[])],{maxBuffer:128*1024*1024}));
   if(JSON.stringify(out)!==JSON.stringify(ref))throw Error("replacement output "+name);outputs[name]=out;
 }
 if(git(cubicPackage,["rev-parse","HEAD"])!=="65cac4f83be5833c863974276393f7898b6e3509"||git(cubicPackage,["status","--porcelain","--untracked-files=no","--","."]))throw Error("cubic checkout");
 const cubicScript=path.resolve(cubicPackage,"audit.cjs");read(cubicScript,"f0ff039b03744ccffbaec30a91be2f2591f81794");const cubicRef=JSON.parse(read(path.resolve(cubicPackage,"RESULT.json"),"a27f9d06a69dadc2b9222579f44a3a8fc039294b"));
 const cubic=JSON.parse(execFileSync(process.execPath,[cubicScript],{maxBuffer:128*1024*1024}));if(JSON.stringify(cubic)!==JSON.stringify(cubicRef))throw Error("cubic replay");
 src.largeMax=outputs["large-family-cut"].maximum;src.exterior=cubic.exterior;
 read(path.join(pkg,"cap_audit.cjs"),"7d1f368d2e3ef125cdad706db3905791f4fcf533");const cap=require(path.join(pkg,"cap_audit.cjs"))();
 const omitted=new Set(["F27b_a25_0.cert.json","F27b_a26_0.cert.json"]);
 const rows=pins.families.filter(x=>!omitted.has(x.family)).map(({family,sha,scope})=>({family,sha,scope,...derive(source("families/"+family,sha),scope[1],scope[2],src.blend)}));
 const crossSource=(a)=>{let f=pins.families.find(x=>x.family==="G25w_a"+a+"_0.cert.json");if(!f||f.scope[0]!==25||f.scope[1]!==a||f.scope[2]!==25-a)throw Error("cross pin");return source("families/"+f.family,f.sha)};
 src.cross=[...transfer(crossSource(24),24,src.blend),...transfer(crossSource(25),25,src.blend)];
 const result=assemble(rows,src);
 if(rows.length!==28||result.checks!==32337||result.crossUsed!==9||result.strip!==15485||result.L!=="278863530999534667/85899345920000000")throw Error("assembly regression");
 if(result.L!==cubic.L||result.density!==cubic.exactConditionalUpper)throw Error("cubic/crop interface");
 console.log(JSON.stringify({source:pins.revision,direct:src.direct,cap,rows,cross:src.cross,result,cubic,scope:"Fresh arithmetic/replacement reconstruction only. Continuous signs, PSD/W, ordinary and band input validity must be verified separately; not native or full proof."},null,2));
}
module.exports=directBound;
