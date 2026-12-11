"use strict";
// Independent precision and input coverage audit of pinned original allowance evaluator.
function compare(arch,fresh){
 const fail=m=>{throw Error(m)};
 if(arch.bits!==384||arch.rows.length!==70||fresh.bits<=384||fresh.rows.length!==70)fail("precision/length");
 if(arch.scale!==(1n<<384n).toString()||fresh.scale!==(1n<<BigInt(fresh.bits)).toString())fail("scale");
 const expect=new Set();for(let r of [81,83,85,87,89])for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++)if(p+q)expect.add([r,p,q].join(","));
 const key=x=>[x.r,x.p,x.q].join(",");
 const m=new Map();for(let x of arch.rows){if(!expect.has(key(x))||m.has(key(x)))fail("archive row coverage");m.set(key(x),x)}
 const seen=new Set(),ratio=1n<<BigInt(fresh.bits-384),Q=BigInt(fresh.scale);
 let comparisons=0,minMargin=null,maxMargin=0n,totalTerms=0,maxUpper=0n,maxKey=null;
 for(let x of fresh.rows){
  let k=key(x),a=m.get(k);if(!a||seen.has(k))fail("fresh row coverage");seen.add(k);
  if(x.terms!==a.terms||!Number.isSafeInteger(x.terms)||x.terms<1||!a.pass||!x.pass)fail("row metadata");
  totalTerms+=x.terms;
  for(let name of ["upper","spatial","frequency","translate"]){
   let u=BigInt(x[name]),v=BigInt(a[name]);
   if(u<0n||v<0n||u*10n**16n>=Q)fail("invalid component");
   let gap=v*ratio-u;if(gap<0n)fail("archived upper smaller: "+k+" "+name);
   if(minMargin===null||gap<minMargin)minMargin=gap;
   if(gap>maxMargin)maxMargin=gap;comparisons++;
  }
  if(BigInt(x.upper)>maxUpper){maxUpper=BigInt(x.upper);maxKey=k}
 }
 if(seen.size!==expect.size||totalTerms!==7660||fresh.profiles!==545||fresh.localProfiles!==25||fresh.maxH!==6||fresh.maxO!==8)fail("profile coverage");
 return {bits:fresh.bits,comparisons,rows:seen.size,totalTerms,profiles:fresh.profiles,localProfiles:fresh.localProfiles,maxH:fresh.maxH,maxO:fresh.maxO,minMargin:minMargin.toString(),maxMargin:maxMargin.toString(),maxUpper:maxUpper.toString(),maxKey,scale:Q.toString()};
}
function execute(source,arch){
 const f=new Function(source+"\nreturn independentAllowance;")();
 const fresh=f(416),summary=compare(arch,fresh);
 let controls=[];
 const test=(name,fn)=>{try{fn()}catch(e){controls.push({name,rejected:true,reason:String(e.message)});return}throw Error("accepted adverse control: "+name)};
 const clone=o=>JSON.parse(JSON.stringify(o));
 test("understated archive upper",()=>{let a=clone(arch);a.rows[0].upper=((BigInt(fresh.rows[0].upper)>>32n)-1n).toString();compare(a,fresh)});
 test("understated frequency component",()=>{let a=clone(arch);a.rows[0].frequency=((BigInt(fresh.rows[0].frequency)>>32n)-1n).toString();compare(a,fresh)});
 test("duplicate archive key",()=>{let a=clone(arch);a.rows[1]=a.rows[0];compare(a,fresh)});
 test("missing fresh row",()=>{let x=clone(fresh);x.rows.pop();compare(arch,x)});
 test("wrong term count",()=>{let a=clone(arch);a.rows[0].terms++;compare(a,fresh)});
 test("invalid precision",()=>f(432));
 return {summary,controls,rows:fresh.rows,scope:"actual pinned analytical evaluator at 416 bits; no energy producer or pair replay; cross-precision test is not independent implementation or human review"};
}
if(typeof module!=="undefined")module.exports={compare,execute};
if(typeof require!=="undefined"&&require.main===module){
 const fs=require("fs"),crypto=require("crypto"),path=require("path");
 const d=process.argv[2]||path.join(__dirname,"../conventional");
 function pinned(name,sha){const b=fs.readFileSync(path.join(d,name));const h=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(h!==sha)throw Error("blob mismatch "+name);return b.toString("utf8")}
 const s=pinned("analytic_allowance.cjs","dc53a0161ad979b9dcfced6b8a0fa331494bfb6f");
 const a=JSON.parse(pinned("analytic-results.json","8ed6c8ee21080cc6670bd18af07d62c13dc45c91"));
 console.log(JSON.stringify(execute(s,a),null,2));
}
