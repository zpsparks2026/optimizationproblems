"use strict";
// Independent closed-form source binding; obtain the original pinned file lawfully.
function audit(source) {
  const must=(b,msg)=>{if(!b)throw Error(msg)};
  const m=source.match(/def\s+outgoing\s*:\s*Array\s+ℕ\s*:=\s*#\[(.*?)\]/s);must(m,"outgoing");
  const masks=m[1].match(/\d+/g).map(Number);must(masks.length===200&&masks.every(x=>x>=0&&x<512),"shape");
  const width=[1,2,2,1,1],radix=[1,2,10,50,100],base=[0,1,4,7,8];
  const pow=(n)=>2**n, sum=a=>a.reduce((x,y)=>x+y,0), surj=r=>[1,7,42,168][r];
  const H=new Map(),rankProfiles=Array(8).fill(0),rankSpaces=Array(8).fill(0),rankMass=Array(4).fill(0),blockMass=Array(5).fill(0),rankAll=Array(4).fill(0),rankInside=Array(4).fill(0);
  let total=0,edges=0,validEdges=0,allCount=0,insideCount=0,removed=0;
  for(let p=0;p<200;p++){
    const ds=radix.map((r,i)=>Math.floor(p/r)%(width[i]===1?2:5));
    const rs=ds.map(d=>d===0?0:d===4?2:1), r=sum(rs), free=width.map((w,i)=>w-rs[i]);
    const later=free.map((_,i)=>sum(free.slice(i+1))), sh=sum(rs.map((v,i)=>v*later[i])), nV=pow(sh);
    rankProfiles[r]++;rankSpaces[r]+=nV;
    let validMask=0,exterior=0;
    for(let j=0;j<5;j++){
      const nd=pow(free[j])-1;
      for(let d=0;d<nd;d++){
        const bit=pow(base[j]+d);validMask+=bit;exterior+=pow(r+later[j]);
        if(r>3)continue;
        validEdges++;
        const e=sh+r+later[j],cost=pow(e)*surj(r);
        allCount+=cost;rankAll[r]+=cost;
        if(masks[p]&bit){const key=r+","+e;H.set(key,(H.get(key)||0)+1);edges++;total+=cost;rankMass[r]+=cost;blockMass[j]+=cost;if(!removed)removed=cost}
      }
    }
    must(exterior===128-pow(r),"quotient mass partition");
    must((masks[p]&~validMask)===0&&(r<=3||masks[p]===0),"invalid source edge");
    if(r<=3){const c=nV*surj(r)*pow(r);insideCount+=c;rankInside[r]+=c}
  }
  const gaussian=(n,r)=>{let a=1n,b=1n;for(let i=0;i<r;i++){a*=2n**BigInt(n)-2n**BigInt(i);b*=2n**BigInt(r)-2n**BigInt(i)}must(a%b===0n,"gaussian");return Number(a/b)};
  must(rankSpaces.every((v,r)=>v===gaussian(7,r)),"subspace mass");
  for(let r=0;r<4;r++){must(rankAll[r]===rankSpaces[r]*surj(r)*(128-pow(r)),"rank exterior");must(rankInside[r]===rankSpaces[r]*surj(r)*pow(r),"rank inside")}
  must(allCount+insideCount===2**28,"matrix mass conservation");
  must(edges===114&&total===90979456,"pinned total");
  const hist=[...H].map(([k,n])=>[...k.split(",").map(Number),n]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  must(sum(hist.map(([r,e,n])=>n*pow(e)*surj(r)))===total,"hist count");
  const planes=[];for(let a=1;a<8;a++)for(let c=0;c<2;c++){const xs=Array.from({length:8},(_,i)=>i).filter(i=>{let v=i&a,p=0;while(v){p^=1;v&=v-1}return p===c});must(xs.length===4,"plane size");planes.push(xs)}
  const shifts=planes.map(xs=>sum(xs)-6).sort((a,b)=>a-b);
  must(shifts.join(",")===[0,4,6,8,8,8,8,8,8,8,8,10,12,16].join(","),"normal-class shifts");
  let shiftNumerator=sum(shifts.map(s=>2**(16-s)));must(shiftNumerator===72785,"shift sum");
  for(let i=0;i<14;i++)for(let j=i+1;j<14;j++)must(planes[i].filter(x=>planes[j].includes(x)).length<=2,"plane distance");
  const etaNum=10661655n,etaDen=33554432n;must(15n*BigInt(total)*etaDen===16n*2n**28n*etaNum,"eta");
  let pn=1n,pd=1n;for(let j=1n;j<=32n;j++){pn*=2n**j-1n;pd*=2n**j}
  pn*=2n**32n-1n;pd*=2n**32n;
  let bin=1n,tail=1n;for(let j=1n;j<=4n;j++){bin=bin*(132n-j)/j;tail+=bin}
  let probN=pn*72785n*(2n**131n-2n*tail),probD=pd*65536n*2n**131n;
  must(probN*10n**12n>probD*(320731000000n+224073n),"nozero margin");
  must(224073n*2n**135n>10n**12n,"cutoff loss");
  return {edges,selectedWindowCount:total,hist,rankProfiles,rankSpaces,rankMass,blockMass,validEdges,rankAll,rankInside,allCount,insideCount,completeMass:allCount+insideCount,removedFirstEdge:total-removed,planeShifts:shifts,shiftNumerator,shiftDenominator:65536,eta:"10661655/33554432",nozeroSlackLower:"224073/1000000000000",status:"scoped combinatorial count and probability bridge; not native or full cap"};
}
if(require.main===module){const fs=require("fs"),crypto=require("crypto");const raw=fs.readFileSync(process.argv[2]);const sha=crypto.createHash("sha1").update(Buffer.from("blob "+raw.length+"\0")).update(raw).digest("hex");if(sha!=="57f231d7846da6195f0bce23b5779efb80757313")throw Error("pinned source Git blob mismatch");console.log(JSON.stringify(audit(raw.toString("utf8")),null,2));}
module.exports={audit};
