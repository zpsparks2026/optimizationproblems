import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {ingress} from "./ingress_core.mjs";
const [hp,rp,fp]=process.argv.slice(2);if(!hp||!rp)throw Error("usage: node run.mjs head_2403.json result.json [fresh_head.json]");
function read(p,kind){const a=readFileSync(p);if(kind==="reference"&&createHash("sha256").update(a).digest("hex")!=="0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203")throw Error("reference SHA256");if(kind==="prior"&&createHash("sha1").update(Buffer.from("blob "+a.length+"\0")).update(a).digest("hex")!=="d6099518ad9510bcb3e2b32505553afa887ad133")throw Error("prior git blob");return JSON.parse(a)}
console.log(JSON.stringify({classification:"conditional arithmetic; requires separately validated fresh source and global derivative cap",...ingress(read(hp,"reference"),read(rp,"prior"),fp?read(fp,"fresh"):null)},null,2));
