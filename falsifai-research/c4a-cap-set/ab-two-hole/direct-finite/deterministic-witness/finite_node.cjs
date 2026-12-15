"use strict";
// Independently authored deterministic evaluator of Gu's finite simultaneous node law.
// Input: lawful pinned Wu FlagTable.lean text, binary columns as BigInts,
// least significant bit = first row. Symbols: 0, 1, 2 = 0,+1,-1.
// No third-party table is embedded. The universal proof is the cited node-law note.
const widths=[1,2,2,1,1], offsets=[0,1,3,5,6], rad=[1,2,10,50,100], base=[0,1,4,7,8];
const bit=(v,i)=>Number((v>>BigInt(i))&1n);
const low=(v)=>{if(v===0n)throw Error("zero has no pivot");return (v&-v).toString(2).length-1};
const parity=(n)=>{let p=0;while(n){p^=1;n&=n-1}return p};
const key=p=>p.reduce((a,d,i)=>a+d*rad[i],0);
const digits=n=>rad.map((r,i)=>Math.floor(n/r)%(widths[i]===1?2:5));
const same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const localSet=d=>d===0?[0]:d===4?[0,1,2,3]:[0,d];
function table(text){
  const hit=text.match(/def\s+outgoing\s*:\s*Array\s+ℕ\s*:=\s*#\[(.*?)\]/s);
  if(!hit)throw Error("missing outgoing table");
  const masks=hit[1].match(/\d+/g).map(Number);if(masks.length!==200)throw Error("bad table length");
  const out=Array.from({length:200},()=>[]), inc=Array.from({length:200},()=>[]);
  for(let p=0;p<200;p++)for(let i=0;i<5;i++)for(let d=0;d<(widths[i]===2?3:1);d++){
    if(!(masks[p]&(1<<(base[i]+d))))continue;
    const ds=digits(p),lo=ds[i];
    if(lo===4||(widths[i]===1&&lo===1)||(lo!==0&&d!==0))throw Error("invalid edge");
    ds[i]=lo===0?d+1:4;const q=key(ds);
    const e={p,q,i};out[p].push(e);inc[q].push(e);
  }
  const edges=out.flat();if(edges.length!==114)throw Error("edge count");
  for(const e of [...out,...inc])if(e.length>2||e.some(x=>x.i!==e[0].i))throw Error("endpoint degree/block");
  return {out,inc};
}
function space(columns,inds){
  const b=new Map();
  for(const i of inds){
    let v=columns[i];
    for(const [p,u] of [...b].sort((x,y)=>x[0]-y[0]))if(bit(v,p))v^=u;
    if(v===0n)continue;
    const p=low(v);
    for(const [q,u] of b)if(bit(u,p))b.set(q,u^v);
    b.set(p,v);
  }
  return {b,p:[...b.keys()].sort((x,y)=>x-y)};
}
const restrict=(v,start,width)=>Number((v>>BigInt(start))&((1n<<BigInt(width))-1n));
function prof(V,start){
  return widths.map((w,i)=>{
    const s=start+offsets[i],vs=V.p.filter(p=>p>=s&&p<s+w).map(p=>restrict(V.b.get(p),s,w));
    return vs.length===0?0:vs.length===2?4:vs[0];
  });
}
const prefix=(V,h)=>h===3?0:V.p[h-4]+1;
function codewords(k,b){
  if(k<5||k>b-5)return [];
  const pre=Array.from({length:k-4},(_,i)=>i),ans=[];
  for(let a=0;a<8;a++)for(let d=a+1;d<8;d++)for(let e=d+1;e<8;e++)for(let f=e+1;f<8;f++)
    if((a^d^e^f)===0)ans.push([...pre,...[a,d,e,f].map(x=>x+k-4)]);
  return ans;
}
function decode(P,k,b,add){
  const found=codewords(k,b).filter(C=>add?P.every(x=>C.includes(x)):C.every(x=>P.includes(x)));
  if(found.length>1)throw Error("code ambiguity");
  if(!found.length)return null;
  return add?found[0].find(x=>!P.includes(x)):P.find(x=>!found[0].includes(x));
}
function reader(V,h,b,T,upper){
  const start=prefix(V,h),P=prof(V,start),p=key(P);
  const candidates=upper?T.inc[p]:T.out[p];
  const e=decode(V.p,upper?h+2:h-1,b,upper);
  if(e==null||!candidates.length)return 0;
  const i=candidates[0].i,s=start+offsets[i],w=widths[i],inside=e>=s&&e<s+w;
  if(inside){
    if(w!==2||P[i]===0||P[i]===4)return 0;
    const other=P.slice();other[i]=upper?0:4;
    const options=upper?T.out[key(other)]:T.inc[key(other)];
    const ordered=options.slice().sort((a,b)=>(upper?a.q-b.q:a.p-b.p));
    const n=ordered.findIndex(x=>(upper?x.q:x.p)===p);
    return n<0?0:n;
  }
  if(upper){
    const lower=candidates.map(x=>localSet(digits(x.p)[i]));
    const u=localSet(P[i]).find(v=>lower.every(L=>!L.includes(v)));
    if(u==null)return 0;
    let z=0n;for(const j of V.p)if(j>=s&&j<s+w&&(u&(1<<(j-s))))z^=V.b.get(j);
    return bit(z,e);
  }
  const lo=localSet(P[i]),hi=candidates.map(x=>localSet(digits(x.q)[i]));
  let ell=0;
  for(let a=1;a<(1<<w);a++)if(lo.every(v=>parity(a&v)===0)&&hi.every(L=>L.some(v=>parity(a&v)===1))){ell=a;break}
  if(!ell)return 0;
  return parity(ell&restrict(V.b.get(e),s,w));
}
function node(columns,b,T){
  const R=2*b+4,mask=(1n<<BigInt(R))-1n,all=Array.from({length:b},(_,i)=>i);
  if(columns.length!==b||columns.some(v=>v<0n||v>>BigInt(R+7)))throw Error("matrix shape");
  const full=space(columns.map(v=>v&mask),all).p.length===b;
  if(!full)return ()=>null;
  return (word,swap=0)=>{
    if(word.length!==b||word.some(x=>x!==0&&x!==1&&x!==2))throw Error("word shape");
    const zeros=all.filter(i=>word[i]===0);
    if(zeros.length>1)return null;
    let S=all.filter(i=>word[i]===1);
    if(!zeros.length)return codewords(S.length,b).some(C=>same(C,space(columns,S).p))?0:null;
    if(S.length<3)S=all.filter(i=>word[i]===2);
    const h=S.length;if(h<3)return null;
    const V=space(columns,S),W=space(columns,[...S,zeros[0]]),start=prefix(V,h);
    if(!same(V.p.filter(p=>p<start),W.p.filter(p=>p<start)))return null;
    const p=key(prof(V,start)),q=key(prof(W,start));
    if(!T.out[p].some(e=>e.q===q))return null;
    return 1+(reader(V,h,b,T,false)^reader(W,h,b,T,true)^swap);
  }
}
if(typeof module!=="undefined")module.exports={table,space,prof,node,codewords,decode};
