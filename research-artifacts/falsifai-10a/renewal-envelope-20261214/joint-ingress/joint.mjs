// Exact joint ingress; numerical transfer conditional on physical authentication.
import fs from "node:fs";
import path from "node:path";
import {spawnSync} from "node:child_process";
import {createHash} from "node:crypto";
function gate(mean,extension){
 const S=1n<<120n, B=1173223864337317833232030203593058008n, w=3475676288875n, P=4175892906503776358826876457663558432n, H=10n**15n, D=10n**10n;
 const Q=D*10n**24n, O=(D-8183n)*10n**24n+8183n*115776782209666459483199n;
 const need=(ok,m)=>{if(!ok)throw Error(m)};
 need(typeof mean==="string"&&/^(0|[1-9]\d*)(\/[1-9]\d*)?$/.test(mean)&&mean.length<100000,"invalid exact mean square");
 need(typeof extension==="string"&&/^(0|[1-9]\d*)$/.test(extension)&&extension.length<100000,"invalid extension");
 const [ms,ds="1"]=mean.split("/"),m=BigInt(ms),d=BigInt(ds),e=BigInt(extension);
 const rows=[17796685580n,17796685552n,17796685465n].map(t=>{
   // 2 t W > pi; W >= B/S-(O/Q)*(e/H+sqrt((w/S)*(m/d))).
   // The upper mass is a conservative decimal from the pinned CPU transfer result.
   // Square only after verifying the strict positive gap.
   const gap=2n*t*(B*H*Q-S*e*O)-D*P*H*Q;
   const lhs=gap*gap*d, rhs=4n*t*t*S*w*m*H*H*O*O;
   return {target:String(t),scale:"1e10",pass:gap>0n&&lhs>rhs};
 });
 return {mean_square:mean,extension_units_1e15:extension,rows,strongest:rows.filter(x=>x.pass).at(-1)?.target??null,scope:"Exact conditional numerical transfer only; physical input authentication, source/profile, analytic premises, and human review remain separate."};
}
function selftest(){
 const need=(ok,m)=>{if(!ok)throw Error(m)};
 const tests=[];
 // Verify reported original rational cap and Gu cap, not substitute physical data.
 const parent=(847012311n**2n)+"/"+(1024n**2n);
 need(gate(parent,"0").rows.map(x=>x.pass).join()==="true,true,false","original cap");
 need(gate(String(824519n**2n),"0").rows.every(x=>x.pass),"Gu cap");
 // For each integer RMS find largest admissible integral extension, verify next unit fails.
 for(const c of [824519n,825000n,825076n,827160n,827744n,828603n]){
  const mean=String(c*c);
  for(let i=0;i<3;i++){
   const ok=e=>gate(mean,String(e)).rows[i].pass;
   if(!ok(0n)){tests.push({rms:String(c),target:i,max:null});continue}
   let l=0n,h=1000000000n;need(!ok(h),"bracket");
   while(h-l>1n){const q=(l+h)>>1n;if(ok(q))l=q;else h=q}
   need(ok(l)&&!ok(l+1n),"boundary");
   tests.push({rms:String(c),target:i,max:String(l)});
  }
 }
 let red=0;
 for(const [m,e] of [["-1","0"],["1/0","0"],["1.5","0"],["0","-1"],["NaN","0"],["0","01"]]){
  try{gate(m,e)}catch{red++;continue}throw Error("malformed accepted")
 }
 need(!gate("0","1000000000000000").rows.some(x=>x.pass),"negative gap");
 return {tests,malformed_rejected:red,negative_gap_rejected:true,physical_replay:false};
}
const pin=(f,s)=>{const b=fs.readFileSync(f);const h=createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(h!==s)throw Error("pinned checker mismatch: "+f)};
function run(cmd,args){const p=spawnSync(cmd,args,{encoding:"utf8",maxBuffer:16*1024*1024});if(p.error||p.status!==0)throw Error("checker failed: "+(p.error??p.stderr));return JSON.parse(p.stdout)}
if(process.argv[2]==="selftest"){console.log(JSON.stringify(selftest(),null,2))}
else{
 const [base,panel,transcript,fresh,head]=process.argv.slice(2);if(!head)throw Error("usage: node joint.mjs BASE panel_export.py child-panels.json fresh_gate.mjs fresh-head.json");
 pin(panel,"b06878383ddb33688e2c3eb4691688d53c2913b2");pin(fresh,"83ef586667e56f1c789725457f38fc9d3126c78c");
 const p=run("python3",["-I","-B",panel,"check",base,transcript]);
 const h=run(process.execPath,[fresh,path.join(base,"certificate/c10a_v2_eng1_p181.json"),head,"0"]);
 if(p.count!==4096||h.odd!==802)throw Error("coverage");
 const hash=f=>createHash("sha256").update(fs.readFileSync(f)).digest("hex");
 console.log(JSON.stringify({...gate(p.mean_square,h.extension_units_1e15),panel_sha256:hash(transcript),fresh_head_sha256:hash(head),panel_summary:p,head_summary:h,physical_authentication:false,native_receipt:null,governor_release:false},null,2));
}
