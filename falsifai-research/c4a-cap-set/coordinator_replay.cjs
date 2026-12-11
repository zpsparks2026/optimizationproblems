"use strict";
const fs=require("fs"), crypto=require("crypto");
const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex")!=="1d9d4ff8c875a97d1369a4a84d3115ce37a845ab")throw Error("source hash");
const C=JSON.parse(raw), expectedCoeffs=require("./INDEPENDENT_COUNT_RESULTS.json").result.coefficients, {ROUNDS:rounds}=require("./minimal-certificate.cjs");
const R=C.gadgets.A.rows.map(mask=>({mask,s:mask&1,t:1-((mask>>1)&1),m:[2,3,5,6,7].reduce((a,i)=>a+((mask>>i)&1),0),sc:2-((mask>>4)&1),o:1-((mask>>4)&1),emb:(mask>>5)&1}));
let live=new Set(),T=[[],[],[]],ntrip=0;for(let a of R)for(let b of R)for(let c of R){if(a===b&&b===c)continue;ntrip++;const w=Array.from({length:8},(_,i)=>((a.mask>>i)&1)+((b.mask>>i)&1)+((c.mask>>i)&1));if(!w.includes(2))throw Error("row");if(w.slice(2).includes(2))continue;const u=w[0],v=3-w[1];if(u!==2&&v!==1)throw Error("port");if(u===v){if(u!==1&&u!==2)throw Error("bad state");for(const r of [a,b,c])live.add(r.mask);T[u].push([a,b,c]);}}
const type=r=>[r.s,r.t,r.m,r.sc-1,r.o].join("");
const types=[...new Set(R.filter(r=>live.has(r.mask)).map(type))].sort();let heads=[];for(let a of types)for(let b of types)if(a[1]===b[0])heads.push(a+b);
let max=-Infinity,min=Infinity;for(let st of [1,2])for(let a of T[st])for(let b of T[st]){if(a.some((r,i)=>r.t!==b[i].s))continue;let score=a.reduce((s,r,i)=>s+(st===1?C.upper:C.lower)[heads.indexOf(type(r)+type(b[i]))],0);if(st===1)max=Math.max(max,score);else min=Math.min(min,score);}
if(max>=124||min<=62)throw Error("head proof");
const bins=Array.from({length:2},()=>Array.from({length:2},()=>Array(165).fill(0n)));
const add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
const W=64,BLOCK=63;let states=0;
for(let start=0;start<2;start++)for(let emb=0;emb<2;emb++){let dp=[new Map(),new Map()];dp[start].set(0,1n);for(let j=2;j<33;j++){let out=[new Map(),new Map()];for(let st=0;st<2;st++)for(let r of R){if(r.s!==st||(j===16&&r.emb!==emb))continue;let k=r.m-(j===16?emb:0),delta=2-r.s-r.t,blocked=!live.has(r.mask);for(let [key,val] of dp[st]){let m=Math.floor(key/W),score=key%W;let sc=blocked||score===BLOCK?BLOCK:score+delta;add(out[r.t],(m+k)*W+sc,val*BigInt(r.sc));}}dp=out;states+=dp[0].size+dp[1].size;}
for(let a of R)for(let b of R){if(a.t!==b.s||b.t!==start)continue;let h=heads.indexOf(type(a)+type(b)),blocked=!live.has(a.mask)||!live.has(b.mask);if(!blocked&&h<0)throw Error("head");for(let [key,v] of dp[a.s]){let m=Math.floor(key/W),score=key%W;if(blocked||score===BLOCK||(score>=C.lower[h]&&score<=C.upper[h]))bins[a.o][emb][m+a.m+b.m]+=v*BigInt(b.sc)}}}
let compared=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<165;k++){if(bins[i][j][k]!==BigInt(expectedCoeffs[i][j][k]))throw Error("mismatch");compared++}
const Q=10n**100n,ceil=(a,b)=>(a+b-1n)/b;
const iv=x=>{let a,b;if(String(x).includes("/"))[a,b]=String(x).split("/").map(BigInt);else{let [p,q=""]=String(x).split(".");a=BigInt(p+q);b=10n**BigInt(q.length)}return [a*Q/b,ceil(a*Q,b)]};
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],times=(a,b)=>[a[0]*b[0]/Q,ceil(a[1]*b[1],Q)],div=(a,b)=>[a[0]*Q/b[1],ceil(a[1]*Q,b[0])],muln=(a,k)=>a.map(x=>x*BigInt(k)),powers=(x,n)=>{let v=[iv(1)];for(let i=1;i<=n;i++)v.push(times(v[i-1],x));return v},pow=(x,n)=>powers(x,n)[n];
const f=iv("5573/2500"),t=iv("1000001/1000000"),f7=pow(f,7),scale=div(iv(1),pow(f,32));
function matrix(X,Y){const xp=powers(div(X,f7),164),yp=powers(div(plus(iv(64),Y),f7),164);return bins.flat().map(k=>times(k.reduce((a,w,j)=>plus(a,times(xp[j],yp[164-j]).map(v=>v*w)),iv(0)),scale))}
function compare(M,T,lead){let [a,b,c,d]=M;if(lead){let h=T[1];return a[0]>=h||d[0]>=h||b[0]*c[0]>(h-a[0])*(h-d[0]);}let h=T[0];return h>a[1]&&h>d[1]&&(h-a[1])*(h-d[1])>b[1]*c[1]}
let checks=0,priceChecks=0;const floors={144:["313436531305/1000000000000","328092514121/1000000000000"],182:["313436531305/1000000000000","328035264355/1000000000000"],252:["313436531305/1000000000000","327984670844/1000000000000"],641:["313436531305/1000000000000","327904358794/1000000000000"]};
for(let r of rounds){let z=iv(r.z),[s,v,p,q]=r.witnesses.map(iv),beta=div(z,iv(3)),D=plus(iv(12),muln(s,44)),N=plus(iv(48),muln(times(D,v),2)),x=div(plus(iv(4),muln(z,4)),N),y=iv("1/16");
function price(b,u,h){let [eta,B]=floors[b].map(iv);let right=plus(times(times(times(beta,eta),u),h),times(times(times(beta,beta),eta),B));if(times(h,h)[1]>=right[0])throw Error("price");priceChecks++}
function bottom(b,a,c){let [eta,B]=floors[b].map(iv),U=times(times(beta,eta),plus(muln(x,a),muln(y,c)));return [U,div(times(beta,B),U)]}
let [u,r1]=bottom(144,138,6),[v2,r2]=bottom(182,6,176);
price(252,iv("251/22"),pow(s,251));price(641,div(iv(640),D),pow(v,640));price(144,plus(plus(muln(x,135),muln(y,7)),r1),div(times(pow(p,273),pow(q,13)),u));price(182,plus(plus(muln(x,3),muln(y,177)),r2),div(times(pow(p,9),pow(q,353)),v2));
let X=times(N,p),Y=muln(q,128),target=pow(div(iv(r.target),f),1180);for(let [m,l] of [[matrix(X,Y),true],[matrix(div(X,pow(t,353)),times(Y,pow(t,9))),false],[matrix(times(X,pow(t,13)),div(Y,pow(t,273))),false]]){if(!compare(m,target,l))throw Error("spectral");checks++}}
let ss=iv(C.seed.s),vv=iv(C.seed.v),pp=iv(C.seed.p),qq=iv(C.seed.q);let XX=times(plus(iv(48),muln(times(plus(iv(12),muln(ss,44)),vv),2)),pp),YY=muln(qq,128),ML=matrix(XX,YY);
let lower="222964960591276843043191/100000000000000000000000",upper="222964960591276843043192/100000000000000000000000";
if(!compare(ML,pow(div(iv(lower),f),1180),true)||!compare(ML,pow(div(iv(upper),f),1180),false)||!compare(ML,pow(div(iv(rounds.at(-1).target),f),1180),false))throw Error("comparator");
console.log(JSON.stringify({orderedNonconstantTriples:ntrip,live:live.size,headTypes:heads.length,maxU:max,minL:min,dpStates:states,coefficientsCompared:compared,priceChecks,spectralChecks:checks,lingeRateEnclosure:[lower,upper],strictGainLower:"9020336956808/100000000000000000000000"},null,2));