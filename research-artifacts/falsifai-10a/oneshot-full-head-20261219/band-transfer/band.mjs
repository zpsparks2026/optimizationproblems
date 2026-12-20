function strictBand(g,e18){
 const S=10n**60n,D=10n**15n,q=D-774264019n,PU=31415926535897932385n,PUD=10n**19n,U=10n**42n;
 if(g.scale!==S.toString()||g.schema!=="direct-mixture-ingress-v1"||e18<0n)throw Error("profile");
 const B=BigInt(g.exact.directB),tau=BigInt(g.exact.tau);
 const targets=[[177966647401n,100000000000n,"1.77966647401"],[17796664744n,10000000000n,"1.7796664744"]];
 return targets.map(([n,d,target])=>{
  const A=2n*n*PUD*(B*D-q*(tau+e18*U))-PU*d*S*D;
  const Q=2n*n*PUD*q*U;
  if(A<=0n)throw Error("no positive slack");
  const max=(A-1n)/Q;
  if(A-max*Q<=0n||A-(max+1n)*Q>0n)throw Error("strict threshold");
  return {target,additional_budget_E18:max.toString(),at_budget_pass:true,at_next_unit_fails:true,strict_at_zero:A>0n};
 })
}
import fs from 'node:fs';
import crypto from 'node:crypto';
import os from 'node:os';
import path from 'node:path';
import {execFileSync} from 'node:child_process';
const expect=["cc3c48376b87887d3dc40b27882af8cf54092ef0","f62b12697ba2222d12ac68cd8a851c26a9ce0166","0d6ee2ce732f3f19b0d8568b58499d5e554e842b"];
if(process.argv.length!==5)throw Error("usage: node band.mjs LOW_CPU.json HIGH.json direct.mjs");
const files=process.argv.slice(2).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==expect[i])throw Error("pinned source blob mismatch");return b;});
const L=JSON.parse(files[0]),H=JSON.parse(files[1]);
if(L.N!==1603||L.F!==1408||L.coefficients_hex.length!==1604||H.N!==2403||H.F!==1792||H.coefficients_hex.length!==2404)throw Error("source profile");
const z={N:2403,F:1792,coefficients_hex:[...L.coefficients_hex,...Array.from({length:800},()=>["0x0p+0","0x0p+0"])]};
const mix={N:2403,F:1792,coefficients_hex:[...L.coefficients_hex,...H.coefficients_hex.slice(1604)]};
const dir=fs.mkdtempSync(path.join(os.tmpdir(),"10a-band-"));
try{
 const out=[];
 for(const [c,den] of [["847012311","1024"],["823827","1"]]){
 const gate=obj=>{const b=Buffer.from(JSON.stringify(obj));const p=path.join(dir,"box.json");fs.writeFileSync(p,b);return JSON.parse(execFileSync(process.execPath,[process.argv[4],p,crypto.createHash("sha256").update(b).digest("hex"),c,den],{encoding:"utf8"}));};
 const gz=gate(z),gm=gate(mix);
 out.push({cap:[c,den],zero_box_exact:gz.exact,hybrid_box_exact:gm.exact,zero_direct_low_valid:strictBand(gz,2000n),zero_low_overlap_proxy:strictBand(gz,13002000n),hybrid_direct_low_and_high_valid:strictBand(gm,3000n),hybrid_low_overlap_proxy_and_high_valid:strictBand(gm,13003000n)});
 }
 console.log(JSON.stringify(out,null,2));
} finally {fs.rmSync(dir,{recursive:true,force:true});}
