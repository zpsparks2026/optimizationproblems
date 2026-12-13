"use strict";
const {execFileSync}=require("node:child_process");
const crypto=require("node:crypto");
const pins=require("./SOURCE_PINS.json");
const {derive,assemble}=require("./derive_assembly.cjs")();
const capAudit=require("./cap_audit.cjs");
const checkout=process.argv[2];
if(!checkout)throw Error("usage: node reconstruct_assembly.cjs /path/to/upstream/git/checkout");
function read(path,sha){
 const buf=execFileSync("git",["-C",checkout,"show",pins.revision+":"+pins.root+path],{maxBuffer:64*1024*1024});
 const hash=crypto.createHash("sha1").update("blob "+buf.length+"\0").update(buf).digest("hex");
 if(hash!==sha)throw Error("source blob mismatch "+path);
 return JSON.parse(buf.toString("utf8"));
}
const src=Object.fromEntries(Object.entries(pins.sources).map(([k,[p,s]])=>[k,read(p,s)]));
const rows=pins.families.map(({family,sha,scope})=>({family,sha,scope,...derive(read("families/"+family,sha),scope[1],scope[2],src.blend)}));
const result=assemble(rows,src);
if(result.checks!==32316||result.L!=="3655185507559476189842074227/1125899906842624000000000000")throw Error("assembly regression");
console.log(JSON.stringify({source:pins.revision,cap:capAudit(),rows,result},null,2));
