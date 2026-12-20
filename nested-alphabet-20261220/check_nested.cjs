'use strict';
function check(t) {
 const req=(p,m)=>{if(!p)throw Error(m)}, keys=o=>Object.keys(o).map(Number), neg=(a,b)=>{let c=0,w=1;for(let i=0;i<7;i++,w*=3,a=Math.floor(a/3),b=Math.floor(b/3))c+=((6-a%3-b%3)%3)*w;return c};
 const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const lines=A=>{let s=new Set(A),l=[];A=[...s].sort((a,b)=>a-b);for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){let k=neg(A[i],A[j]);if(k>A[j]&&s.has(k))l.push([A[i],A[j],k])}return l};
 const parts=(A,f)=>[-1,0,1].map(k=>A.filter(x=>f(x)===k));
 const degree=(A,L)=>A.map(x=>L.filter(l=>l.includes(x)).length);
 const rainbow=(L,f)=>L.every(l=>new Set(l.map(f)).size===3);
 const preserves=(L,f)=>L.every(l=>l.reduce((s,x)=>s+f(x),0)%3===0);
 const valid=A=>A.every(x=>Number.isInteger(x)&&0<=x&&x<2187)&&new Set(A).size===A.length;
 const O=[...keys(t.ordinary),...t.ordinary_isolated], M=keys(t.marked), P=new Set(t.positive), OL=lines(O), ML=lines(M);
 req(valid(O)&&valid(M)&&O.length===200&&M.length===183&&P.size===100&&[...P].every(x=>O.includes(x)),"alphabet sizes/sign domain");
 req(OL.length===80&&eq(parts(keys(t.ordinary),x=>t.ordinary[x]).map(x=>x.length),[64,8,64]),"ordinary counts");
 req(new Set(OL.flat()).size===136&&t.ordinary_isolated.every(x=>!OL.some(l=>l.includes(x))),"ordinary isolated");
 req(rainbow(OL,x=>t.ordinary[x]),"ordinary rainbow");
 req(OL.every(l=>new Set(l.map(x=>P.has(x))).size===1),"ordinary sign constancy");
 req(ML.length===427&&preserves(ML,x=>t.marked[x]),"marked outer zero sum");
 const m=parts(M,x=>t.marked[x]); req(eq(m.map(a=>a.length),[83,17,83]),"marked outer counts");
 const fans=[];
 for(const [mp,outer] of [[t.minus,m[0]],[t.plus,m[2]]]){
   const A=keys(mp), L=lines(outer), S=new Set(L.flat());
   req(A.length===59&&S.size===59&&A.every(x=>S.has(x))&&L.length===35,"marked inner domain");
   req(preserves(L,x=>mp[x]),"marked inner zero sum");
   const Q=parts(A,x=>mp[x]);req(eq(Q.map(a=>a.length),[29,1,29]),"marked inner counts");
   for(const F of [Q[0],Q[2]]){const L=lines(F), ds=degree(F,L), c=F.filter((x,i)=>ds[i]===11);
      req(L.length===11&&c.length===1&&ds.filter(x=>x===1).length===22&&ds.filter(x=>x===0).length===6&&L.every(l=>l.includes(c[0])),"marked fan");
      fans.push({points:29,lines:11,isolated:6,endpoints:22,centers:1});
   }
 }
 const I=new Set([9,18,81,162]), f=x=>((Math.floor(x/3)%3)+(Math.floor(x/729)%3))%3, mid=[0,1,2].map(k=>m[1].filter(x=>f(x)===k)), L=lines(mid[0]), midL=lines(m[1]);
 req(eq(mid.map(a=>a.length),[9,4,4])&&preserves(midL,f)&&midL.length===16,"middle colors");
 req([...I].every(x=>mid[0].includes(x))&&midL.every(l=>!l.some(x=>I.has(x))||new Set(l.map(f)).size===1),"active position condition");
 req(lines(mid[1]).length===0&&lines(mid[2]).length===0,"middle outer caps");
 req(L.length===4&&L.every(l=>l.includes(0))&&new Set(L.flat()).size===9&&degree(mid[0],L).filter(x=>x===1).length===8,"middle fan");
 req(L.filter(l=>l.filter(x=>x!==0).every(x=>I.has(x))).length===2&&L.every(l=>l.filter(x=>x!==0).every(x=>I.has(x))||l.every(x=>!I.has(x))),"middle weighted pairs");
 return {ordinary:{points:200,lines:80,isolated:64,fibres:[64,8,64],signs:[100,100]},marked:{points:183,lines:427,outer:[83,17,83],inner:[29,1,29],isolatedPerOuter:24,fans,middle:{fibres:[9,4,4],lines:16,innerLines:4,inactiveEndpoints:4,activeEndpoints:4,activeCenter:1}},formula:{ordinary:"64+B182(128,8)",fanPair:"12+B250(44,2)",markedOuterSum:"48+2*B639(c,1)",markedMiddle:"8*beta+B107(4+4*beta,beta)",marked:"B141(n,markedMiddle)"}};
}
function negatives(t) {
 const clone=()=>JSON.parse(JSON.stringify(t)), cases=[];
 const mutations=[["ordinary duplicate",x=>x.ordinary_isolated[0]=Number(Object.keys(x.ordinary)[0])],["ordinary sign flip preserving cardinality",x=>{const s=new Set(x.positive), a=Number(Object.keys(x.ordinary).find(k=>s.has(Number(k)))), b=Number(Object.keys(x.ordinary).find(k=>!s.has(Number(k))));x.positive[x.positive.indexOf(a)]=b;}],["ordinary colour",x=>{const a=Object.keys(x.ordinary)[0];x.ordinary[a]=x.ordinary[a]===1?-1:1;}],["marked outer colour",x=>x.marked[0]=1],["marked inner colour",x=>{const a=Object.keys(x.plus)[0];x.plus[a]=0;}]];
 for(const [name,mut] of mutations){const x=clone();mut(x);let rejected=null;try{check(x)}catch(e){rejected=String(e)}if(!rejected)throw Error("negative control accepted: "+name);cases.push({name,rejected})}return cases;
}
const fs=require('node:fs'),crypto=require('node:crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source SHA256');const t=JSON.parse(raw);console.log(JSON.stringify({...check(t),negativeControls:negatives(t)},null,2));
