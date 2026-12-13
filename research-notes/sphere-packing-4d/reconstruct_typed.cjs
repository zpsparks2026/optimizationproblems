"use strict";
// Reconstruct typed pair and triple certificate tests directly from pinned upstream objects.
// To shard: node reconstruct_typed.cjs /path/to/upstream familyFilename
const fs=require("node:fs"),crypto=require("node:crypto"),{execFileSync}=require("node:child_process"),path=require("node:path");
const pins=require("./SOURCE_PINS.json"),{derive}=require("./derive_assembly.cjs")();
const checkout=process.argv[2],filter=process.argv[3];if(!checkout)throw Error("upstream checkout required");
function read(p,sha){const b=execFileSync("git",["-C",checkout,"show",pins.revision+":"+pins.root+p],{maxBuffer:64*1024*1024});if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==sha)throw Error("hash "+p);return b.toString("utf8")}
const bundle=fs.readFileSync(path.join(__dirname,"replay_bundle.cjs"),"utf8");
const code=bundle.split("const verifiers=makeVerifiers")[0];
const {SOURCE,makeVerifiers,verifyFamily}=new Function(code+"\nreturn {SOURCE,makeVerifiers,verifyFamily}")();
const v=makeVerifiers(SOURCE.pairSrc,SOURCE.guardPatch,SOURCE.tripleSrc);
const blend=JSON.parse(read(...pins.sources.blend));
function visits(x){return typeof x.visited==="number"?x.visited:x.nodes.visited;}
function assertResult(x){if(!x.pass||!x.fullBinaryTree||visits(x)!==2*x.leaves-1)throw Error("incomplete sign "+JSON.stringify(x));}
let count=0,nodes=0;
for(const {family,sha,scope} of pins.families){
 if(filter&&filter!==family)continue;
 const cert=JSON.parse(read("families/"+family,sha)),budget={scope,...derive(cert,scope[1],scope[2],blend)};
 for(const kind of ["pair","triple"])for(const x of verifyFamily(v,cert,budget,kind,450000)){assertResult(x);count++;nodes+=visits(x);console.log(JSON.stringify({family,kind,result:x}));}
}
for(const [key,filename,func] of [["binding","verify_base.cjs","runBase"],["extension","verify_extension_v2.cjs","runOne"]]){
 if(filter&&filter!==key)continue;
 const raw=read(...pins.sources[key]),s=fs.readFileSync(path.join(__dirname,filename),"utf8").split("if(typeof require")[0],run=new Function(s+"\nreturn "+func)();
 for(const type of ["0,0","0,1","1,1","0,0,0","0,0,1","0,1,1","1,1,1"]){let x=run(bundle,raw,type,450000,type==="0,1"||type==="1,1"?"1/10000":"1/100000");assertResult(x.result);count++;nodes+=visits(x.result);console.log(JSON.stringify(x));}
}
if(!count||(!filter&&count!==206))throw Error("wrong coverage "+count);
console.log(JSON.stringify({count,nodes,scope:"typed continuous sign replay only; not scalar/PSD/W/exterior/density proof"}));
