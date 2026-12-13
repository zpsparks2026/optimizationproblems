// Authored driver; never executes the upstream Python source.
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {extractR3} from "../extract.mjs";
import {auditSource} from "./source-cover-audit.mjs";
const path=process.argv[2];
if(!path||process.argv.length!==3) throw Error("Usage: node verify-source-comparator.mjs /path/to/verify_r3.py");
const raw=readFileSync(path);
if(createHash("sha256").update(raw).digest("hex")!=="c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2") throw Error("wrong pinned source");
const data=extractR3(raw.toString("utf8"));
if(data.length!==28||data.filter(g=>g.transfer).length!==9||data.reduce((a,g)=>a+g.nodes.length,0)!==3173||data.reduce((a,g)=>a+g.polys.length,0)!==883) throw Error("source shape");
const {witness,...meta}=auditSource(data,["1.400956"],1000)[0];
if(meta.status!=="pass"||meta.count!==527||meta.leaves!==264||meta.cuts!==4495||meta.endpointChecks!==58554||meta.minStrictSlack!=="271512702737487044614303/13536369708499687500000000000000000") throw Error("unexpected source cover result");
console.log(JSON.stringify({...meta,scope:"conditional source-derived algebraic cover only; no physical or native replay"},null,2));
