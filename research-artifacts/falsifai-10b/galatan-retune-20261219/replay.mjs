
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import {join} from "node:path";
import {verify} from "./verify.mjs";
const root=process.argv[2];
if(!root)throw Error("usage: node replay.mjs /path/to/pinned-grothendieck-lean");
const paths=["Grothe/LowerAnalytic/HalfTiltGlobal.lean","Grothe/LowerAnalytic/RadialTail/Cover.lean"];
const pins=["2753b87fd3a12a0f8147ac843072014f42af03fa","0e2f401fd61527d8c51796ef72181bcf7089773d"];
const texts=paths.map((p,i)=>{let b=readFileSync(join(root,p)),h=createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(h!==pins[i])throw Error("source blob mismatch "+p);return b.toString("utf8")});
console.log(JSON.stringify(verify(...texts),null,2));
