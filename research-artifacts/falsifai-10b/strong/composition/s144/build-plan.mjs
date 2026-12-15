// Build a fresh execution plan from the exact revised mathematical cover.
// No stored PASS, original raw input or native receipt is accepted as proof.
export function buildPlan(out, sourceProfiles, donorRows) {
 const req=(v,m)=>{if(!v)throw Error(m)};
 const rat=x=>{let s=String(x);if(s.includes("/")){req(/^-?\d+\/[1-9]\d*$/.test(s),"fraction");return s.split("/").map(BigInt)}let m=s.match(/^(-?)(\d*)(?:\.(\d*))?$/);req(m&&(m[2]||m[3]),"rational");return [(m[1]?-1n:1n)*BigInt((m[2]||"0")+(m[3]||"")),10n**BigInt((m[3]||"").length)]};
 const cmp=(a,b)=>{let[n,d]=rat(a),[m,e]=rat(b);return n*e-m*d};
 const eq=(a,b)=>cmp(a,b)===0n;
 const validScale=x=>cmp(x,"1/4")>=0n&&cmp(x,"4")<=0n;
 const changed=new Map(),seen=new Set(),weights=new Set(),rows=[];
 req(out.counts.retained===2206&&out.endpoints.length===2206&&out.counts.changed===9&&out.cover.chainEndpoints===2684&&out.majorant.pass,"cover scope");
 req(eq(out.cover.minStrictSlack,"445731151101451/21890000000000000000000000")&&cmp(out.cover.minStrictSlack,0)>0,"strict transfer slack");
 req(sourceProfiles.length===28,"source profile count");
 for(let d of donorRows.filter(x=>x.changed)){req(!changed.has(d.key),"duplicate donor target");changed.set(d.key,d)}
 req(changed.size===9,"donor count");
 const lengths=new Map();
 for(let g of sourceProfiles){let n=lengths.get(g.parent_source);req(n===undefined||n===g.nodes.length,"source position count");lengths.set(g.parent_source,g.nodes.length)}
 let increases=0,decreases=0;
 for(let e of out.endpoints){
  let g=sourceProfiles[e.profile],n=g?.nodes[e.index];
  req(g&&Number.isInteger(e.index)&&e.index>=0&&n&&g.parent_source===e.group,"source row");
  req(e.key===[e.group,e.index,e.profile].join("/")&&!seen.has(e.key),"duplicate or invalid root");seen.add(e.key);
  req(eq(n[0],e.point)&&eq(n[1],e.originalCap),"source point/cap");
  let originalScale=g.transfer?"1":String(n[2]),scale=originalScale,wg=e.group,wi=e.index,route="original";
  req(validScale(originalScale),"source scale");
  if(e.classification==="S081_changed"){
   let d=changed.get(e.key);req(d&&eq(d.node,e.point)&&eq(d.originalCap,e.originalCap)&&eq(d.cap,e.cap)&&eq(d.lambda,e.lambda)&&d.profile===e.profile,"changed tuple");
   req(eq(d.penalty,g.transfer?".74":".7414")&&validScale(d.lambda),"donor penalty/scale");
   if(cmp(e.cap,e.originalCap)<0n){
    req(/^\d+:\d+$/.test(d.donor),"donor locator");[wg,wi]=d.donor.split(":").map(Number);
    req(lengths.has(wg)&&wi>=0&&wi<lengths.get(wg),"donor bounds");
    scale=String(d.lambda);route="donor";decreases++;
   }else{req(cmp(e.cap,e.originalCap)>0n,"unchanged changed cap");increases++}
   changed.delete(e.key);
  }else{req(eq(e.cap,e.originalCap)&&eq(e.lambda,originalScale),"unmodified cap/scale")}
  weights.add(wg+"/"+wi);
  rows.push({key:e.key,group:e.group,index:e.index,profile:e.profile,point:String(e.point),cap:String(e.cap),originalCap:String(e.originalCap),originalScale,weightGroup:wg,weightIndex:wi,scale,route});
 }
 req(!changed.size&&seen.size===2206&&weights.size===952&&increases===7&&decreases===2,"changed completeness");
 return {schema:"falsifai.10b.selective-conventional-plan.v1",candidate:"4378/3125",minStrictSlack:out.cover.minStrictSlack,sourceSha256:"c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2",counts:{prices:rows.length,integrations:weights.size,increases,decreases,omittedPriceUses:967},rows,scope:"Fresh original pinned physical reconstruction for retained endpoints, original scales for seven increased caps, positive donor scaling for two decreased caps. Not execution or a receipt."};
}
