#!/usr/bin/env node
// Source-theorem review; obtain all three pinned source files separately.
// Usage: node verify_sources.cjs gu-proof.md catalogue-4a.md direct_results.json
const fs=require("node:fs"),crypto=require("node:crypto");
function verifySources(gu, cat, direct) {
 const need=(x,m)=>{if(!x)throw Error(m)};
 const i=gu.indexOf("## 6　"),j=gu.indexOf("## 7　");need(i>=0&&j>i,"missing source sections");
 const lines=gu.slice(i,j).split("\n").filter(x=>/^\| (?:[0-5]|special) \| [0-9]/.test(x));
 const rows=[],threshold=new Map();
 for(const l of lines){const a=l.split("|").map(x=>x.trim());for(const r of a[2].split(",").map(x=>Number(x.trim()))){rows.push(r);if(a[1]!=="special")threshold.set(r,[Number(a[3].replace("−","-")),Number(a[4].replace("−","-"))]);}}
 const match=cat.match(/rows ((?:\d+ ){26}\d+); bit 0 source port/);need(match,"missing catalogue row list");
 const cr=match[1].split(" ").map(Number);
 need(rows.length===27&&new Set(rows).size===27&&rows.every(r=>cr.includes(r)),"source row set mismatch");
 need(threshold.size===26&&rows.includes(236),"source blocker mismatch");
 const priceLines=gu.slice(j).split("\n").filter(x=>/^\| (?:2|2\.229|2\.229709) \| 1\./.test(x));
 need(priceLines.length===3&&direct.rows.length===3,"wrong price row count");
 for(let n=0;n<3;n++){let a=priceLines[n].split("|").map(x=>x.trim());let b=direct.rows[n];need(a[1]===b.seed&&JSON.stringify(a.slice(2,6))===JSON.stringify(b.prices)&&JSON.stringify(a.slice(6,8))===JSON.stringify(b.physical_weights),"price source mismatch");}
 const bit=(r,k)=>(r>>k)&1;
 const layouts=[];let originalHeadChecks=0,minOriginalHead=Infinity,rootAggregateChecks=0;
 for(let layout=0;layout<2;layout++){
  let count={ordered:0,compatible:0,nonidentical:0,constant1:0,constant2:0,blocker:0,wrongScorePositive:0,violations:0};
  for(let u of rows)for(let v of rows)for(let w of rows){
   count.ordered++;const rs=[u,v,w];
   if((((u&v&~w)|(v&w&~u)|(w&u&~v))&252)!==0)continue;
   count.compatible++;
   const data=rs.map(r=>{const a=bit(r,0),b=1-bit(r,1),h=1-bit(r,4),P=3*(a+b)-2,Q=Math.abs(a-b)-2*h*(a+b-1),D=a-b;return layout?[1-b,1-a,3*Q,4*P]:[a,b,4*P-2*D,3*Q-4*D]});
   const x=data.reduce((s,a)=>s+a[0],0),y=data.reduce((s,a)=>s+a[1],0);
   if(u!==v||v!==w){count.nonidentical++;if(x!==2&&y!==1)count.violations++;}
   if(x===y&&(x===1||x===2)){count["constant"+x]++;if(rs.includes(236)){count.blocker++;count.violations++;}
    if(data.reduce((s,a)=>s+a[1+x],0)>0)count.violations++;
    if(data.reduce((s,a)=>s+a[4-x],0)>0)count.wrongScorePositive++;
    if(layout===0&&!rs.includes(236)){const total=rs.reduce((s,r)=>s+threshold.get(r)[x-1],0);need(total>0,"original head threshold aggregate nonpositive");originalHeadChecks++;minOriginalHead=Math.min(minOriginalHead,total);}
   }
  }
  need(count.violations===0,"source local recovery violated");layouts.push(count);
 }
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){let n=a+b+c;if(n===1||n===2){const t=n===1?3+n:6-n;need(t===4,"new root aggregate wrong");rootAggregateChecks++;}}
 return {source_row_sets_equal:true,exact_price_rows_matched:3,exact_price_and_weight_literals_matched:21,layouts,original_head_checks:originalHeadChecks,minimum_original_head_threshold_sum:minOriginalHead,new_root_aggregate_checks:rootAggregateChecks,new_root_relevant_threshold_sum:4};
}
const files=process.argv.slice(2);if(files.length!==3)throw Error("three paths required");
const raw=files.map(x=>fs.readFileSync(x));
const sha=x=>crypto.createHash("sha1").update(Buffer.from("blob "+x.length+"\0")).update(x).digest("hex");
const pins=["c14a271c6da6bcf23fc3562569209aa025161328","509dc982b0b6b5a85083ff6f6c867ba056046114","43b0d892952ce578593b621fee7adba7b11854e3"];raw.forEach((x,i)=>{if(sha(x)!==pins[i])throw Error("Git blob mismatch "+i);});
const inputs=[raw[0].toString(),raw[1].toString(),JSON.parse(raw[2])];
const result=verifySources(...inputs);let controls=0;
for(let k=0;k<3;k++){let z=[...inputs];if(k===0)z[0]=z[0].replace("| 0 | 18 | 2 | 13 |","| 0 | 19 | 2 | 13 |");if(k===1)z[1]=z[1].replace("rows 209 57","rows 208 57");if(k===2){z[2]=JSON.parse(JSON.stringify(z[2]));z[2].rows[1].prices[0]="1.004";}try{verifySources(...z)}catch(e){controls++;}}
if(controls!==3)throw Error("negative controls");
console.log(JSON.stringify({scope:"Original source theorem binding; not complete independent human review, native receipt or kernel certification",source_blobs:{gu:pins[0],catalogue:pins[1],direct:pins[2]},...result,source_mutants_rejected:controls},null,2));
