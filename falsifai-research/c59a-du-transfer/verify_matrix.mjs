// Independent BigInt checker; no original certificate bytes included.
// Usage: node S003-DU-MATRIX-REPLAY.mjs /path/to/pinned/lower-bound-lean/BidiscBohr
// Source pin: math-optimization-problems/c59a-bidisc-bohr f471853a0a46d3bf26b132b6d80ce0d8521d6351.
// Run on lawful local checkout only; no redistribution of source data.
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {createHash} from 'node:crypto';
const root=process.argv[2], N=91, mons=[];
for(let d=0;d<=12;d++)for(let a=d;a>=0;a--)mons.push([a,d-a]);
const shift=mons.map(([a,b])=>mons.findIndex(([c,d])=>c===a+1&&d===b)),sw=mons.map(([a,b])=>mons.findIndex(([c,d])=>c===b&&d===a));
const parse=s=>{let m=new Map();for(const l of s.split("\n")){let a=l.match(/^def (\w+) : .*? := (\[[0-9a-fx,\[\] ]*\]|\d+|swapMat91 \w+)$/);if(a)m.set(a[1],a[2][0]==="["?JSON.parse(a[2].replace(/(0x[0-9a-f]+|\d+)/g,'"$1"')):a[2]);}return m};
const nat=x=>typeof x==="string"?BigInt(x):x.map(nat), get=(m,k)=>{if(m.has(k)){let v=m.get(k);if(typeof v==="string"&&v.startsWith("swapMat91 ")){let h=get(m,v.slice(10));return sw.map(i=>sw.map(j=>h[i][j]))}return nat(v)}let a=[];for(let j=0;m.has(k+"_"+j);j++)a.push(...nat(m.get(k+"_"+j)));if(!a.length)throw Error(k);return a};
const sum=a=>a.reduce((s,x)=>s+x,0n),eq=(x,y)=>x.length===y.length&&x.every((v,i)=>v===y[i]),O=2n**29n,OH=2n**62n,W=2n**76n,ones=sum(Array.from({length:N},(_,j)=>W**BigInt(j))),pack=a=>{let s=0n;for(let j=a.length-1;j>=0;j--)s=(s<<76n)+a[j];return s},dot=(a,b)=>sum(a.map((v,j)=>v*b[j])),sh=(H,i,j)=>shift[i]<0||shift[j]<0?OH:H[shift[i]][shift[j]],ok=(v,m)=>{if(!v)throw Error(m)};
const pins={
 "Cert/MainData.lean":"14c8dc685b8cbd5761ccee3fd08596d329bf0c1d",
 "Cert/AssemblyCheck.lean":"3b747e675539e352a7905fdd8d91c19eef1f01da"
};
["a4bac3afdd56bb3b3fba17ade0bc39780f0b9549","dfaedac81276f138715060fcff95e12644b2c8fb","7605ddf455c9823254f31bf014f60de05f6b406d","be01b764c461156fdfa5febbf7a80aacb3795e40","1609f81e5216cbcd769f48b36160414a9f8680a9","ec1a145d806959253f766cd3f5ac2de500181bdf","3b2845064e2165ef36af6e3047f32d9781247a31","6b2b03286cf28d0e4c3554f48bd0f767996973c2","d2a2d39289d4735f6f8b7f628f51e6503045f308","0bb7816dceb5157a0ad0d36daaf056e7ab142835","200f59a2d14ad567319f3c12106010ecf5f8d992","3a89ce1fe5099267163a334dbd1c3f143b353120","2e9400107fd0d27382d994602c6c5275a421d009","bd8c11fcd98aaf01e7ad0bdde2c623088ccb679a","e3fee25b0ba08e0bf11acf65c7560f3749861688","3bdaf97fa8d073465b7c18fa6201fbeb85c1af4f","68e15a8f6a48c39d8f40146fd95dc1ad10730760","5bfa480008a35b4a3c0707a169020a26fd7c736e","378e8423911d0f476c81fc0612daabca32de8054","6d399c85474029206daa0a09364382c7a1e25c6a","2881382d654f2e8075880a59fb5aedf80c68b438","1be28f0e836ef91187962d68aff1efe667eb82ad"].forEach((v,i)=>pins["Cert/Shard"+String(i).padStart(2,"0")+".lean"]=v);
const read=n=>{let b=readFileSync(join(root,n));let h=createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");ok(h===pins[n],"source pin "+n);console.log(n,h);return parse(b.toString("utf8"))};
function auditShard(m,t){
 let ids=[...m.keys()].filter(k=>/^R_\d+$/.test(k)).map(k=>Number(k.slice(2))),pos=Array(N).fill(0n),sab=Array(N).fill(0n),nr=0,totalR=0n,cap=0n;
 for(const k of ids){
 let R=Number(get(m,"R_"+k)),A=get(m,"Au_"+k),B=get(m,"Bu_"+k),H=get(m,"Hu_"+k),P=get(m,"Epos_"+k),Q=get(m,"Eneg_"+k),dp=get(m,"dP_"+k),dq=get(m,"dQ_"+k),sa=get(m,"sA_"+k),sb=get(m,"sB_"+k),ac=get(m,"Acols_"+k),bc=get(m,"Bcols_"+k);
 ok(k>=0&&k<88&&Number.isSafeInteger(R)&&R>0&&R<=1024,"index");
 let mats=[A,B,H,P,Q];ok(mats.every((a,i)=>a.length===N&&a.every(row=>row.length===(i<2?R:N))),"shape "+k);
 ok([dp,dq,sa,sb].every(x=>x.length===N)&&ac.length===R&&bc.length===R,"vector");
 ok(A.every((a,i)=>sum(a)===sa[i]&&a.every(v=>v<2n**30n))&&B.every((a,i)=>sum(a)===sb[i]&&a.every(v=>v<2n**30n)),"rows");
 ok(ac.every((v,j)=>v===pack(A.map(row=>row[j])))&&bc.every((v,j)=>v===pack(B.map(row=>row[j]))),"cols");
 let n=mons[k+3][0]+mons[k+3][1],power=OH/2n*2101n**BigInt(n),den=6938n**BigInt(n),rh=H[k+3][0]-OH;
 ok(-den<rh*den-power&&rh*den-power<den,"r enclosure "+k);
 ok(H[0].every(v=>v===OH)&&H.every((row,i)=>row[0]===OH+(i===k+3?rh:0n)&&row.every(v=>v<2n**63n)),"H");
 ok(P.every((row,i)=>row.every((v,j)=>v<2n**40n&&Q[i][j]<2n**40n)&&sum(row.map((v,j)=>v+Q[i][j]))+(i===k+3?1n:0n)===dp[i]),"error row");
 ok(dq.every((v,j)=>v===sum(P.map((row,i)=>row[j]+Q[i][j]))+(j===0?1n:0n)),"error col");
 // Each nonnegative base-W digit on both sides is strictly below W.
 ok(BigInt(R)*(2n**60n+O*O)+2n**63n+2n**40n<W&&2n*BigInt(R)*O*2n**30n+2n**63n+2n**40n<W,"AB no carry");
 for(let i=0;i<N;i++){
 let lhs=dot(A[i],bc)+pack(P[i])+pack(H[i])+BigInt(R)*O*O*ones,rhs=pack(Array.from({length:N},(_,j)=>sh(H,i,j)))+pack(Q[i])+O*sa[i]*ones+O*pack(sb);
 ok(lhs===rhs,"AB "+k+" "+i);
 pos[i]+=dot(A[i],ac)+dot(B[i],bc)+2n*BigInt(R)*O*O*ones+(dp[i]+dq[i])*W**BigInt(i);
 sab[i]+=sa[i]+sb[i];nr++}
 totalR+=BigInt(R);cap+=2n*BigInt(R)*(2n**60n+O*O)+4n*BigInt(N)*2n**40n+2n;
 }
 for(const k of ids){const h=get(m,"Hu_"+k),other=get(m,"Hu_"+(sw[k+3]-3));ok(h.every((row,i)=>row.every((v,j)=>v===other[sw[i]][sw[j]])),"H swap "+k);}
 ok(ids.length===4&&eq(pos,get(m,"shardPosRows"))&&eq(sab,get(m,"shardSAB")),"shard sum");
 console.log("shard",t,ids,nr);return {ids,pos,sab,totalR,cap};
}
function auditMain(m){
 const Z=get(m,"Z0u"),P=get(m,"ResPos"),Q=get(m,"ResNeg"),L=get(m,"Lu"),sl=get(m,"sL"),lc=get(m,"Lcols");
 ok([Z,P,Q,L].every(a=>a.length===N&&a.every(row=>row.length===N)),"shape main");
 let margin=[];
 for(let i=0;i<N;i++){
 for(let j=0;j<N;j++){
 ok(Z[i][j]===Z[j][i]&&Z[i][j]===Z[sw[i]][sw[j]]&&Z[i][j]<2n**63n,"Z symmetry");
 ok(P[i][j]<2n**40n&&Q[i][j]<2n**40n&&P[i][j]-Q[i][j]===P[j][i]-Q[j][i],"res symmetry");
 }
 let d=P[i][i]-sum(P[i].map((v,j)=>j===i?0n:v+Q[i][j]))-(i<3?2n:0n);
 ok(Q[i][i]===0n&&d>0n,"res dom");margin.push(d)}
 const rh=Z[0][1]-OH;
 ok(Z[0][0]===OH-2305838586471120896n&&Z[0][2]===Z[0][1]&&Z[0].slice(3).every(v=>v===OH),"Z row");
 ok(-6938n<rh*6938n-OH/2n*2101n&&rh*6938n-OH/2n*2101n<6938n,"Z r");
 ok(2305838586471120896n*2n**32n===4294959058n*(OH/2n),"budget");
 ok(sl.length===N&&L.every((row,i)=>sum(row)===sl[i]&&row.every(v=>v<2n**30n))&&lc.length===N&&lc.every((v,j)=>v===pack(L.map(row=>row[j]))),"L");
 console.log("main minimum residual margin",String(margin.reduce((a,b)=>a<b?a:b)));
 return {Z,P,Q,L,sl,lc};
}
function auditGlobal(a,m,shards){
 const {Z,P,Q,L,sl,lc}=m,ids=shards.flatMap(x=>x.ids);
 ok(ids.length===88&&new Set(ids).size===88&&ids.every(k=>k>=0&&k<88),"full cube coverage");
 const pos=Array.from({length:N},(_,i)=>sum(shards.map(x=>x.pos[i]))),sab=Array.from({length:N},(_,i)=>sum(shards.map(x=>x.sab[i])));
 ok(eq(pos,get(a,"totPosRows"))&&eq(sab,get(a,"totSAB")),"global totals");
 let cap=sum(shards.map(x=>x.cap)),totalR=sum(shards.map(x=>x.totalR));
 ok(cap+BigInt(N)*(2n**60n+O*O)+2n**63n+2n**40n<W&&2n*O*(2n*totalR+BigInt(N))*2n**30n+2n**63n+2n**40n<W,"global no carry");
 for(let i=0;i<N;i++){
 const lhs=pack(P[i])+pack(Z[i])+pos[i]+dot(L[i],lc)+BigInt(N)*O*O*ones;
 const rhs=pack(Q[i])+pack(Array.from({length:N},(_,j)=>sh(Z,i,j)))+O*(sab[i]+sl[i])*ones+O*pack(sab.map((v,j)=>v+sl[j]));
 ok(lhs===rhs,"global assembly "+i)}
 console.log("all 88 cube blocks; total factor rank",String(totalR),"global rows",N);
}
const main=auditMain(read("Cert/MainData.lean"));
const shards=[];for(let t=0;t<22;t++)shards.push(auditShard(read("Cert/Shard"+String(t).padStart(2,"0")+".lean"),t));
auditGlobal(read("Cert/AssemblyCheck.lean"),main,shards);
