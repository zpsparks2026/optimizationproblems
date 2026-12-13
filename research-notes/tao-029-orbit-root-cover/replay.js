'use strict';
// Full deterministic replay. Node.js, no dependencies or proprietary inputs.
function replay(load){
 const orb=load('./orbit_records.js').run(),r1=load('./psd_orbit_replay.js').verify(orb),r1exact=load('./exact_rank_one.js').check(orb,r1),r2=load('./rank_two_replay.js').replay(orb,r1exact),r2scaled=load('./scaled_rank_two.js').replay(orb,r2),anti=load('./exact_antipodal_box.js').replay(orb,r2scaled);
 const ck=(x,s)=>{if(!x)throw Error(s)},D=10000n,E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],size=new Map(orb.records.map(r=>[r.v.join(','),r.size])),removed=new Set();let total=0,traceChecks=0,antiChecks=0;
 for(const r of [...r1.removed,...r1exact.removed,...r2.removed,...r2scaled.removed]){
  const k=r.v.join(','),B=r.v.map(i=>orb.slots[i]);ck(!removed.has(k)&&size.get(k)===r.size,'duplicate or orbit weight');removed.add(k);total+=r.size;
  const V=r.z?[r.z]:[r.f,r.g],A=V.map(v=>v.map(BigInt));let t=D*A.flat().reduce((s,x)=>s+x*x,0n);
  for(let i=0;i<6;i++){let [a,b]=E[i],c=2n*A.reduce((s,v)=>s+v[a]*v[b],0n);t+=c*BigInt(c>=0n?B[i].h:B[i].l)}
  ck(t<0n&&String(t)===r.upper,'independent exact witness');traceChecks++;
 }
 for(const r of anti.removed){const k=r.v.join(',');ck(!removed.has(k)&&size.get(k)===r.size,'antipodal duplicate');removed.add(k);total+=r.size;
  ck(k==='0,8,11,12,11,6'&&r.edge===0&&r.a.l===-5000&&r.a.h===-5000&&r.b.l===0&&r.b.h===0&&r.c.h===-8700,'antipodal scope');
  ck(D*D-5000n**2n-8700n**2n===-690000n,'exact triple minor');antiChecks++;
 }
 ck(orb.orbits===4624&&traceChecks===527&&antiChecks===1&&removed.size===528,'expected exclusion counts');
 ck(anti.remaining.length===4096&&anti.remainingLabelled===80941&&total===9468,'expected root cover');
 ck(anti.remaining.every(v=>!removed.has(v.join(',')))&&anti.remaining.length+removed.size===orb.orbits,'partition');
 return {rawLabelled:orb.raw,triangleAdmissible:orb.accepted,triangleOrbits:orb.orbits,burnside:orb.burnside,orbitSizeHistogram:orb.orbitSizeHistogram,exactActionComparisons:orb.exactActionComparisons,integerRankOne:r1.removed.length,completeRankOneAdditional:r1exact.removed.length,orthants:r1exact.orthants,singularOrthants:r1exact.singular,rankTwo:r2.removed.length,scaledRankTwo:r2scaled.removed.length,antipodal:anti.removed.length,independentTraceChecks:traceChecks,independentAntipodalMinorChecks:antiChecks,excludedLabelled:total,remainingLabelled:anti.remainingLabelled,remainingOrbits:anti.remainingOrbits,within4096:anti.within4096};
}
if(require.main===module)console.log(JSON.stringify(replay(require),null,2));module.exports={replay};