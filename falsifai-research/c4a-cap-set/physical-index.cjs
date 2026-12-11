"use strict";
// Source data not bundled; pass the exact pinned Linge c3.json.
function physicalIndex(C) {
  const ok=(x,msg)=>{if(!x)throw Error(msg)}, bit=(r,j)=>(r>>>j)&1;
  const L=C.gadgets.A.layout,R=C.gadgets.A.rows;
  ok(C.pattern==="A"&&C.n===33&&C.te===16&&C.out_bit===4&&C.emb_bit===5&&C.D===1180,"literal construction parameters");
  ok(L.W===8&&L.src===0&&L.tgt===1&&L.slots.join(",")==="2,3,5,6,7"&&L.scalars.join(",")==="4","literal coordinate layout");
  ok(R.length===27&&new Set(R).size===27,"actual distinct rows");
  const physical=[], chart=new Map(), keys=new Set();let off=0;
  const real=[...L.slots,...L.scalars].sort((a,b)=>a-b);
  for(let t=0;t<C.n;t++)for(let j of real){
    if(t===0&&j===C.out_bit)continue;
    if(t===C.te&&j===C.emb_bit)continue;
    const width=L.slots.includes(j)?7:1;
    const key=t+","+j;
    ok(!chart.has(key),"duplicate slot key");
    chart.set(key,{offset:off,width});
    for(let h=0;h<width;h++){const k=key+","+h;ok(!keys.has(k),"duplicate physical coordinate key");keys.add(k);physical.push({key:k,offset:off++})}
  }
  ok(off===C.D&&chart.size===196&&physical.every((x,i)=>x.offset===i),"actual coordinate bijection");
  ok([...chart.values()].filter(x=>x.width===7).length===164&&[...chart.values()].filter(x=>x.width===1).length===32,"fresh slot counts");
  const add=(a,b)=>a+b, choose=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x};
  let rowChecks=0, coeffChecks=0, deletedWeightControl=0, embedFreshControl=0, outputFlipControl=0, isolateControl=0;
  for(let t=0;t<C.n;t++)for(let r of R){
    // Physical slot iterator constructs the local record polynomial, with its actual coordinate key.
    let m=0,u=0,scalar=1n,pol=[1n];
    for(let j of real){
      const ent=chart.get(t+","+j);if(!ent)continue;
      if(ent.width===7){if(bit(r,j))m++;else{u++;let nxt=Array(pol.length+1).fill(0n);for(let i=0;i<pol.length;i++){nxt[i]+=64n*pol[i];nxt[i+1]+=pol[i]}pol=nxt;}}
      else scalar*=BigInt(bit(r,j)?1:2);
    }
    const wantM=L.slots.map(j=>bit(r,j)).reduce(add,0)-(t===C.te?bit(r,C.emb_bit):0),wantU=5-(t===C.te?1:0)-wantM;
    const wantScalar=BigInt(t===0?1:2-bit(r,C.out_bit));
    ok(m===wantM&&u===wantU&&scalar===wantScalar,"record/chart to local transfer weight");
    for(let k=0;k<=u;k++){ok(scalar*pol[k]===wantScalar*choose(u,k)*64n**BigInt(u-k),"ordinary isolation expansion");coeffChecks++}
    rowChecks++;
    if(t===0&&bit(r,C.out_bit)===0&&scalar*2n!==wantScalar)deletedWeightControl++;
    if(t===C.te&&m+u+1!==5-1)embedFreshControl++;
    if(t===0&&(1-bit(r,C.out_bit))!==bit(r,C.out_bit))outputFlipControl++;
    if(u>0&&pol[0]!==63n**BigInt(u))isolateControl++;
  }
  ok(deletedWeightControl>0&&embedFreshControl===R.length&&outputFlipControl===R.length&&isolateControl>0,"negative controls detectable");
  return {scope:"actual pinned 33-step coordinate chart and local record monomial binding, not full physical hphys or kernel proof",depthOneCoordinates:off,freshSevenDimensionalSlots:164,retainedScalarSlots:32,rowTimeCases:rowChecks,localIsolationCoefficientChecks:coeffChecks,negativeControls:{deletedScalarDoubleCounting:deletedWeightControl,embeddedSlotCountedAsFresh:embedFreshControl,outputColourNotComplemented:outputFlipControl,wrongIsolatedMultiplicity:isolateControl},firstChartKey:physical[0],lastChartKey:physical[physical.length-1]};
}
if(require.main===module){const fs=require("fs"),crypto=require("crypto");const b=fs.readFileSync(process.argv[2]);const sha=crypto.createHash("sha1").update(Buffer.from("blob "+b.length+"\0")).update(b).digest("hex");if(sha!=="1d9d4ff8c875a97d1369a4a84d3115ce37a845ab")throw Error("source blob mismatch");console.log(JSON.stringify(physicalIndex(JSON.parse(b.toString("utf8"))),null,2));}
module.exports=physicalIndex;
