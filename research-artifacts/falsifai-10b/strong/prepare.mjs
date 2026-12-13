// Conditional source-linked reconstruction. No original data are redistributed.
import fs from "node:fs";
import {createHash} from "node:crypto";
import {execFileSync} from "node:child_process";
import {buildPlan} from "./build-plan.mjs";
function compose(data,packet,leaves,paths,tail,flex,union,replay,audit) {
const req=(v,m)=>{if(!v)throw Error(m)},key=(g,k,i)=>`${g}/${k}/${i}`,rat=v=>{let s=String(v);if(s.includes("/"))return s.split("/").map(BigInt);let m=s.match(/^(-?)(\d*)(?:\.(\d*))?$/);req(m,"bad rational");return [(m[1]?-1n:1n)*BigInt((m[2]||"0")+(m[3]||"")),10n**BigInt((m[3]||"").length)]},eq=(a,b)=>{let [n,d]=rat(a),[p,q]=rat(b);return n*q===p*d};
const c=replay(data,packet,leaves);
req(c.pass&&c.usedPolys.length===420,"cover");
const pathsById=new Map, tailKeys=new Set(tail.removed.map(t=>key(t.group,t.index,t.id))), changes=new Map, needed=new Set, initialMissing=new Set, actualMissing=new Set, endpoints=[];
for(const rec of paths.result.records)for(const p of rec.profiles){req(!pathsById.has(p.id),"duplicated profile");pathsById.set(p.id,{group:rec.group,kept:p.kept})}
for(const obj of [...flex.tight,...flex.accepted]){const t=obj.target,k=key(t.group,t.index,t.id);req(!changes.has(k)&&obj.routeOnly===true,"invalid flex record");changes.set(k,t)}
const prefix={0:5,1:0,6:100,7:56},seenTail=new Set,seenChange=new Set;
for(let id=0;id<data.length;id++){
 const g=data[id],group=g.parent_source,n=g.nodes.length, path=pathsById.get(id);
 let kept=path?path.kept.slice():Array.from({length:n},(_,i)=>i);
 req(!path||path.group===group,"wrong group");req(kept[0]===0&&kept.at(-1)===n-1&&kept.every((k,j)=>Number.isInteger(k)&&k>=0&&k<n&&(!j||k>kept[j-1])),"bad path");
 if(path)for(const k of kept)if(k>=prefix[group])initialMissing.add(key(group,k,id));
 let trimmed=kept.filter(k=>{let K=key(group,k,id);if(tailKeys.has(K)){seenTail.add(K);return false}return true});
 req(trimmed.length>=2&&trimmed.every((k,j)=>k===kept[j]),"non-tail deletion");
 let original=g.nodes;
 g.nodes=trimmed.map(k=>{
  const K=key(group,k,id);req(!needed.has(K),"duplicate endpoint");needed.add(K);
  if(path&&k>=prefix[group])actualMissing.add(K);
  let row=original[k].slice(),t=changes.get(K);
  if(t){req(eq(row[0],t.node)&&eq(row[1],t.originalCap),"changed cap not bound to source "+K);row[1]=t.cap;seenChange.add(K)}
  endpoints.push({key:K,profile:id,group,index:k,point:row[0],cap:row[1],originalCap:original[k][1],lambda:t?t.lambda:(g.transfer?"1":row[2]),classification:t?"S081_changed":(path&&k>=prefix[group]?"alternate_missing":"inherited")});
  return row;
 });
}
req(seenTail.size===tailKeys.size&&seenChange.size===changes.size,"unapplied tail/change");
const keys=union.history.flatMap(h=>h.removed).concat(union.finalG7.keys);req(keys.length===454&&new Set(keys).size===454&&initialMissing.size===454&&keys.every(k=>initialMissing.has(k)),"frozen missing keys mismatch");
req(actualMissing.size===446&&[...actualMissing].every(k=>initialMissing.has(k)&&!tailKeys.has(k)),"remaining key mismatch");
const a=audit(data,c.usedPolys);
req(a.pass&&a.polys===420&&a.price_node_uses===endpoints.length,"revised arc verification");
return {cover:{usedPolys:c.usedPolys.length,minSlack:c.minSlack,chainEndpoints:c.chainEndpoints},majorant:a,counts:{original:3173,retained:endpoints.length,omitted:3173-endpoints.length,initialMissing:initialMissing.size,tailRemoved:seenTail.size,changed:seenChange.size,remainingNumerical:actualMissing.size,inherited:endpoints.filter(e=>e.classification==="inherited").length},endpoints,scope:"Mathematical revised chord and tail proof conditional on all endpoint cap validity; no physical replay or Wick replay in this routine."}
}


function reconstruct(compact, data) {
 const require=(ok,msg)=>{if(!ok)throw Error(msg)};
 require(compact.schema==="falsifai.10b.public-selective-indices.v1"&&compact.candidate==="4378/3125","scope");
 require(compact.changes.length===9&&new Set(compact.changes.map(t=>[t.group,t.index,t.id].join("/"))).size===9,"change identity");
 const records=compact.changes.map(t=>{
   const g=data[t.id],n=g?.nodes[t.index];
   require(g&&n&&g.parent_source===t.group,"change source locator");
   const {group,index,id,cap,lambda}=t;
   const target={group,index,id,cap,lambda,node:n[0],originalCap:n[1]};
   return {target,donor:{key:[group,index,id].join("/"),profile:id,node:n[0],originalCap:n[1],cap,lambda,penalty:g.transfer?".74":".7414",donor:t.donor,changed:true}};
 });
 // These are routing records only, NOT numerical validation.
 // Actual altered cap validity must be freshly checked by the physical replay.
 return [{result:{records:compact.paths}},{removed:compact.tail},{tight:records.map(x=>({target:x.target,routeOnly:true})),accepted:[]},{history:[{removed:compact.missing}],finalG7:{keys:[]}},records.map(x=>x.donor)];
}


const compact={"schema":"falsifai.10b.public-selective-indices.v1","candidate":"4378/3125","paths":[{"group":0,"profiles":[{"id":0,"kept":[0,4,7,8,9,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,32,33,34,35,36,37,38,39,41,44,45,46,50,51,52,57,60,61,62,64,66,68,71,73,76,80,84,87,90,120,121,122,123,127]},{"id":19,"kept":[0,21,30,35,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,64,123,124,125,126,127]}]},{"group":1,"profiles":[{"id":1,"kept":[0,8,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,33,36,38,39,40,41,42,43,44,45,46,47,48,49,50,51,53,55,56,57,58,59,60,61,62,63,65,66,68,69,71,72,75,76,77,79,80,84,85,88,89,92,116,118,120,121,122,123,127]},{"id":20,"kept":[0,22,31,33,36,37,38,39,40,41,42,44,46,48,49,50,51,52,53,54,55,56,57,58,59,60,61,63,123,124,125,126,127]}]},{"group":6,"profiles":[{"id":6,"kept":[0,9,17,24,30,34,37,39,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,67,68,69,70,71,72,74,75,76,77,78,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96,97,98,99,100,101,102,103,104,107,108,109,110,111,112,113,117]},{"id":25,"kept":[0,9,17,24,30,34,37,39,41,42,43,44,45,46,47,48,49,51,54,59,63,65,67,68,69,70,71,73,74,75,76,78,80,81,82,83,84,85,86,87,88,90,91,92,93,95,97,98,99,104,111,112,113,114,115,116,117]}]},{"group":7,"profiles":[{"id":7,"kept":[0,8,17,25,31,36,39,43,46,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,70,71,72,73,74,76,78,79,80,81,82,83,84,85,86,87,88,89,90,91,92,93,95,96,97,98,99,100,101,102,103,104,105,106,107,108,109,110,111,115]},{"id":10,"kept":[0,4,11,17,21,26,30,33,36,38,39,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,70,71,72,73,74,76,78,79,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96,97,98,99,100,101,102,103,105,106,107,108,109,115]},{"id":13,"kept":[0,8,14,21,28,33,37,39,41,43,44,45,46,47,48,49,50,51,52,53,54,56,58,60,61,62,63,64,66,68,69,70,71,72,73,74,76,78,79,80,81,83,85,87,89,90,91,92,94,96,97,98,99,100,101,102,103,104,105,106,107,108,109,115]},{"id":17,"kept":[0,4,8,11,14,17,19,21,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,58,60,61,62,63,64,65,66,67,68,69,70,71,72,73,74,76,78,79,80,81,82,83,84,85,86,87,88,89,90,91,94,95,96,97,98,99,100,101,102,103,104,105,106,107,108,109,115]},{"id":26,"kept":[0,14,27,37,43,47,50,52,53,54,55,56,57,58,60,63,66,68,69,70,71,72,73,74,76,78,79,80,82,83,84,85,86,87,88,89,91,92,93,94,95,97,104,109,110,111,112,113,114,115]}]}],"tail":[{"group":0,"index":127,"id":0},{"group":1,"index":127,"id":1},{"group":6,"index":117,"id":6},{"group":6,"index":117,"id":25},{"group":7,"index":115,"id":7},{"group":7,"index":115,"id":10},{"group":7,"index":115,"id":13},{"group":7,"index":115,"id":17}],"missing":["0/127/0","1/127/1","6/117/6","6/117/25","7/115/7","7/115/10","7/115/13","7/115/17","7/81/13","7/84/17","7/85/13","7/85/17","7/86/17","7/87/13","7/87/17","7/89/13","7/90/13","7/91/13","7/91/17","7/91/26","7/92/13","7/92/26","7/94/13","7/94/17","7/95/17","7/96/13","7/96/17","7/97/13","7/97/17","7/98/13","7/98/17","7/99/13","7/99/17","7/100/13","7/100/17","7/101/13","7/101/17","7/102/10","7/102/17","7/103/10","7/103/13","7/103/17","7/104/13","7/104/17","7/104/26","7/105/10","7/105/13","7/105/17","7/106/10","7/106/13","7/106/17","7/107/10","7/107/13","7/107/17","7/108/13","7/108/17","7/109/10","7/109/13","7/109/17","7/109/26","7/110/26","7/111/26","7/112/26","7/113/26","7/114/26","7/115/26","0/121/0","0/122/0","0/123/0","0/123/19","0/124/19","0/125/19","0/126/19","0/127/19","1/121/1","1/122/1","1/123/1","1/123/20","1/124/20","1/125/20","1/126/20","1/127/20","6/113/25","6/114/25","6/115/25","6/116/25","0/52/0","0/52/19","0/53/19","0/54/19","0/55/19","0/56/19","0/57/0","0/57/19","0/58/19","0/59/19","0/60/0","0/60/19","0/61/0","0/61/19","0/62/0","0/62/19","0/64/0","0/64/19","0/66/0","0/68/0","0/71/0","0/73/0","0/76/0","0/80/0","0/84/0","0/87/0","0/90/0","0/120/0","1/66/1","1/68/1","1/69/1","1/71/1","1/72/1","1/75/1","1/76/1","1/77/1","1/79/1","1/80/1","1/84/1","1/85/1","1/88/1","1/89/1","1/92/1","1/116/1","1/118/1","1/120/1","6/100/6","6/101/6","6/102/6","6/103/6","6/104/6","6/104/25","6/107/6","6/108/6","6/109/6","6/110/6","6/111/6","6/111/25","6/112/6","6/112/25","6/113/6","0/7/0","0/8/0","0/9/0","0/11/0","0/12/0","0/13/0","0/14/0","0/15/0","0/16/0","0/17/0","0/18/0","0/19/0","0/20/0","0/21/0","0/21/19","0/22/0","0/23/0","0/24/0","0/25/0","0/26/0","0/27/0","0/28/0","0/29/0","0/30/0","0/30/19","0/32/0","0/33/0","0/34/0","0/35/0","0/35/19","0/36/0","0/37/0","0/37/19","0/38/0","0/38/19","0/39/0","0/39/19","0/40/19","0/41/0","0/41/19","0/42/19","0/43/19","0/44/0","0/44/19","0/45/0","0/45/19","0/46/0","0/46/19","0/47/19","0/48/19","0/49/19","0/50/0","0/50/19","0/51/0","0/51/19","1/0/1","1/0/20","1/8/1","1/12/1","1/13/1","1/14/1","1/15/1","1/16/1","1/17/1","1/18/1","1/19/1","1/20/1","1/21/1","1/22/1","1/22/20","1/23/1","1/24/1","1/25/1","1/26/1","1/27/1","1/28/1","1/29/1","1/30/1","1/31/1","1/31/20","1/33/1","1/33/20","1/36/1","1/36/20","1/37/20","1/38/1","1/38/20","1/39/1","1/39/20","1/40/1","1/40/20","1/41/1","1/41/20","1/42/1","1/42/20","1/43/1","1/44/1","1/44/20","1/45/1","1/46/1","1/46/20","1/47/1","1/48/1","1/48/20","1/49/1","1/49/20","1/50/1","1/50/20","1/51/1","1/51/20","1/52/20","1/53/1","1/53/20","1/54/20","1/55/1","1/55/20","1/56/1","1/56/20","1/57/1","1/57/20","1/58/1","1/58/20","1/59/1","1/59/20","1/60/1","1/60/20","1/61/1","1/61/20","1/62/1","1/63/1","1/63/20","1/65/1","7/56/7","7/56/10","7/56/13","7/56/17","7/56/26","7/57/7","7/57/10","7/57/26","7/59/7","7/59/10","7/58/7","7/58/10","7/58/13","7/58/17","7/58/26","7/60/7","7/60/10","7/60/13","7/60/17","7/60/26","7/61/7","7/61/10","7/61/13","7/61/17","7/62/7","7/62/10","7/62/13","7/62/17","7/63/7","7/63/10","7/63/13","7/63/17","7/63/26","7/64/7","7/64/10","7/64/13","7/64/17","7/65/7","7/65/10","7/65/17","7/66/7","7/66/10","7/66/13","7/66/17","7/66/26","7/67/7","7/67/10","7/67/17","7/68/7","7/68/10","7/68/13","7/68/17","7/68/26","7/69/7","7/69/10","7/69/13","7/69/17","7/69/26","7/70/7","7/70/10","7/70/13","7/70/17","7/70/26","7/71/7","7/71/10","7/71/13","7/71/17","7/71/26","7/72/7","7/72/10","7/72/13","7/72/17","7/72/26","7/73/7","7/73/10","7/73/13","7/73/17","7/73/26","7/74/7","7/74/10","7/74/13","7/74/17","7/74/26","7/76/7","7/76/10","7/76/13","7/76/17","7/76/26","7/78/7","7/78/10","7/78/13","7/78/17","7/78/26","7/79/7","7/79/10","7/79/13","7/79/17","7/79/26","7/80/7","7/80/10","7/80/13","7/80/17","7/80/26","7/81/7","7/81/10","7/81/17","7/82/7","7/82/10","7/82/17","7/82/26","7/83/7","7/83/10","7/83/13","7/83/17","7/83/26","7/84/7","7/84/10","7/84/26","7/85/7","7/85/10","7/85/26","7/86/7","7/86/10","7/86/26","7/87/7","7/87/10","7/87/26","7/88/7","7/88/10","7/88/17","7/88/26","7/89/7","7/89/10","7/89/17","7/89/26","7/90/7","7/90/10","7/90/17","7/91/7","7/91/10","7/92/7","7/92/10","7/93/7","7/93/10","7/93/26","7/94/10","7/94/26","7/95/7","7/95/10","7/95/26","7/96/7","7/96/10","7/97/7","7/97/10","7/97/26","7/98/7","7/98/10","7/99/7","7/99/10","7/100/7","7/100/10","7/101/7","7/101/10","7/102/7","7/102/13","7/103/7","7/104/7","7/105/7","7/106/7","7/107/7","7/108/7","7/108/10","7/109/7","7/110/7","7/111/7"],"changes":[{"group":7,"index":87,"id":13,"cap":"1.639378091937","lambda":"0.948549041086","donor":"8:88"},{"group":7,"index":91,"id":26,"cap":"1.730163606661","lambda":"0.913245417659","donor":"9:91"},{"group":7,"index":81,"id":13,"cap":"1.5088240644","lambda":"0.952803765996","donor":"8:82"},{"group":7,"index":85,"id":13,"cap":"1.5906957918","lambda":"0.946209567942","donor":"8:86"},{"group":7,"index":84,"id":17,"cap":"1.5721111718","lambda":"0.942797484717","donor":"8:85"},{"group":7,"index":85,"id":17,"cap":"1.5943722629","lambda":"0.938927672596","donor":"8:86"},{"group":7,"index":86,"id":17,"cap":"1.6178764081","lambda":"0.937990152185","donor":"8:87"},{"group":7,"index":87,"id":17,"cap":"1.6426096821","lambda":"0.937989509406","donor":"8:88"},{"group":7,"index":92,"id":26,"cap":"1.7579262732","lambda":"0.916362234517","donor":"9:92"}]};
if(process.argv.length!==5)throw Error("usage: node prepare.mjs /path/verify_r3.py /public-clone /public-clone");
const [source,unused,publicRepo]=process.argv.slice(2),bytes=fs.readFileSync(source);
const sha256=x=>createHash("sha256").update(x).digest("hex");
const blobHash=x=>createHash("sha1").update(Buffer.from("blob "+x.length+"\0")).update(x).digest("hex");
if(sha256(bytes)!=="c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2"||blobHash(bytes)!=="7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc")throw Error("source byte pin");
const pins=JSON.parse(fs.readFileSync(new URL("./PINS.json",import.meta.url),"utf8")),f={};
for(const [k,[repo,path,ref,sha]] of Object.entries(pins)){
 if(repo!=="zpsparks2026/optimizationproblems"||!/^[0-9a-f]{40}$/.test(ref)||!/^[0-9a-f]{40}$/.test(sha))throw Error("bad pin "+k);
 const buf=execFileSync("git",["-C",publicRepo,"show",ref+":"+path],{maxBuffer:16*1024*1024});
 if(blobHash(buf)!==sha)throw Error("blob mismatch "+k);f[k]=buf.toString("utf8");
}
const load=(k,name)=>{const a="export {"+name+"};";if(f[k].split(a).length!==2)throw Error("module anchor "+k);return new Function(f[k].replace(a,"return "+name+";"))()};
const extract=load("extract-r3-nodes.mjs","extractR3"),replay=load("replay-frozen-cover.mjs","replayFrozenCover"),audit=load("audit-r3-majorants.mjs","auditMajorants"),j=k=>JSON.parse(f[k]),src=bytes.toString("utf8");
const [paths,tail,flex,union,donors]=reconstruct(compact,extract(src));
let cover;
const out=compose(extract(src),j("packet.json"),[...j("leaves-a.json"),...j("leaves-b.json")],paths,tail,flex,union,(...args)=>(cover=replay(...args)),audit);
out.cover.minStrictSlack=cover.minStrictSlack;
process.stdout.write(JSON.stringify(buildPlan(out,extract(src),donors)));
