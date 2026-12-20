import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {gate} from "./gate.mjs";
const [hp,rp,fp,cap]=process.argv.slice(2);
if(!hp||!rp)throw Error("usage: node run.mjs reference.json prior.json [fresh.json [capNumerator/capDenominator]]");
function read(p,k){const a=readFileSync(p),sha256=createHash("sha256").update(a).digest("hex"),blob=createHash("sha1").update(Buffer.from("blob "+a.length+"\0")).update(a).digest("hex");if(k==="ref"&&sha256!=="0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203")throw Error("reference SHA256");if(k==="prior"&&blob!=="d6099518ad9510bcb3e2b32505553afa887ad133")throw Error("prior blob");return {json:JSON.parse(a),sha256,blob}}
const h=read(hp,"ref"),p=read(rp,"prior"),f=fp?read(fp,"fresh"):null;
console.log(JSON.stringify({input_hashes:{reference:h.sha256,prior:p.sha256,fresh:f?.sha256??null},...gate(h.json,p.json,f?.json??null,cap??null)},null,2));
