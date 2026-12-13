// Source-linked, no optimization step. Run only on lawful local clones.
import fs from "node:fs";
import {createHash} from "node:crypto";
import {execFileSync} from "node:child_process";
const req=(v,m)=>{if(!v)throw Error(m)};
const hash=(x,a)=>createHash(a).update(x).digest("hex");
const blob=x=>createHash("sha1").update(Buffer.from("blob "+x.length+"\0")).update(x).digest("hex");
req(process.argv.length===5,"usage: node prepare-reduced.mjs source.py private-clone public-clone");
const [source,priv,pub]=process.argv.slice(2), bytes=fs.readFileSync(source);
const sha="c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2";
req(hash(bytes,"sha256")===sha&&blob(bytes)==="7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc","source pin");
function read(repo,id){const b=execFileSync("git",["-C",repo,"cat-file","blob",id],{maxBuffer:16*1024*1024});req(blob(b)===id,"blob pin "+id);return b.toString("utf8")}
const load=(repo,id,name)=>{const s=read(repo,id),a="export {"+name+"};";req(s.split(a).length===2,"module anchor");return new Function(s.replace(a,"return "+name+";"))()};
const extract=load(pub,"65c665f8b5097d13a329823794f79b380814d88c","extractR3");
const cover=load(priv,"840de7774ffd6b68418ffdf2fe76d8f99ab34598","replayFrozenCover");
const audit=load(priv,"e0e9242050fb9d11bcf389a9d2941523c339813e","auditMajorants");
const packet=JSON.parse(read(pub,"f0dfc58b5015f5fff902fcdd9435f7f0387908f5"));
packet.meta={...packet.meta,target:"1.400951",leaves:136};
const leaves=["3ec5a2c2cb677ce99b0b51922a21e09efb701ec3","ad1a72d82047f531bcf6bb66e82667dc2fb1ba60","436d296515e47ec69efa0f48012f4a0e0a720c51","00f95d4e21091b036b518900cd4856b134615946"].flatMap(id=>JSON.parse(read(priv,id)));
const keys=JSON.parse(read(priv,"5ac6324bedd8d363db836c84ff88ed49a77c7d47")).result.selection.selection;
const data=extract(bytes.toString("utf8")),c=cover(data,packet,leaves),a=audit(data,c.usedPolys,keys);
req(c.pass&&c.leaves===136&&c.chainEndpoints===1786&&c.usedPolys.length===389&&c.minStrictSlack==="15581146445850529313047/51933253570000000000000000000000","cover gate");
req(a.pass&&a.price_node_uses===1866&&a.chords===32242&&a.tails===389&&a.bernstein_leaves===36188&&a.principal_minors===660,"majorant gate");
req(keys.length===1866&&new Set(keys).size===1866&&new Set(keys.map(k=>k.split("/").slice(0,2).join("/"))).size===864,"root coverage");
process.stdout.write(JSON.stringify({schema:"falsifai.10b.reduced-plan.v1",sourceSha256:sha,candidate:"1400951/1000000",minStrictSlack:c.minStrictSlack,keys,counts:{prices:1866,integrations:864},algebraPassed:true}));
