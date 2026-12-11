function audit(mtext,rtext){
 const A=(x,msg)=>{if(!x)throw Error(msg)};
 A(mtext.length===196912&&rtext.length===3780011,"input size");
 const t=new Int16Array(32768), readers=new Map();
 for(const l of mtext.trim().split(/\r?\n/).slice(1)){const [m,w,h,d]=l.split("\t");if(+m===7){const a=parseInt(h,16);A(+w===15&&!t[a],"table");t[a]=+d}}
 for(const l of rtext.trim().split(/\r?\n/).slice(1)){const [m,g,h,rs]=l.split("\t");readers.set([m,g,parseInt(h,16)].join(","),rs.split(",").map(Number))}
 A(readers.size===207654,"reader count");
 const B=i=>1n<<BigInt(i-1), has=(x,i)=>Boolean(x&B(i)), mask=p=>p.reduce((v,i)=>v+B(i),0n), range=n=>Array.from({length:n},(_,i)=>i+1), without=(p,x)=>p.filter(y=>y!==x), flip=(x,n)=>range(n).reduce((s,i)=>has(x,i)?s|B(n+1-i):s,0n);
 function target(p){const a=p[p.length-8];let h=0;for(const i of p.slice(-7)){const d=i-a;if(d<=15)h|=1<<(d-1)}return t[h]?a+t[h]:0}
 function requests(p){const del=[],add=[];for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){const d=p[i],e=p[j];if(target(p.filter((_,k)=>k!==i&&k!==j))===d)del.push([d,e])}for(const a of range(32)){if(p.includes(a))continue;const d=target(p.concat(a).sort((x,y)=>x-y));if(d>a&&d<=32)add.push([a,d])}return {del,add}}
 // Left-to-right elimination of physical columns; carry original-column coefficient mask throughout.
 function reduce(cols,n){
  const v=new Map(), c=new Map();
  for(let j=0;j<cols.length;j++){let x=cols[j],m=B(j+1);for(let i=1;i<=n;i++){if(!has(x,i))continue;if(v.has(i)){x^=v.get(i);m^=c.get(i)}else{v.set(i,x);c.set(i,m);break}}}
  const p=Array.from(v.keys()).sort((a,b)=>a-b);
  for(let k=p.length-1;k>=0;k--){const i=p[k];for(let l=0;l<k;l++){const j=p[l];if(has(v.get(j),i)){v.set(j,v.get(j)^v.get(i));c.set(j,c.get(j)^c.get(i))}}}
  for(const i of p){let x=0n;for(let j=0;j<cols.length;j++)if(has(c.get(i),j+1))x^=cols[j];A(x===v.get(i),"coefficient reconstruction");A((x&mask(p))===B(i),"pivot unit")}
  return {p,v,c}
 }
 const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
 let seed=0x7e61b80d;function bit(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1}
 function make(p,n){const f=range(n).filter(i=>!p.includes(i)), v=new Map();for(const i of p){let x=B(i);for(const j of f)if(j>i&&bit())x|=B(j);v.set(i,x)}return {p,f,v}}
 function xorRead(x,rs){return rs.reduce((a,r)=>a^(has(x,r)?1:0),0)}
 function directCase(pr,del,pair,rs,n,offset){
  const [a,d]=pair.map(x=>x+offset), reads=rs.map(x=>x+offset), {p,f,v}=pr;
  let c1,c2,both,old,expected,actual,wrong;
  if(del){
    const [d0,e]=[a,d];
    const cols=p.map(i=>i===e?v.get(e)^v.get(d0):v.get(i));const ie=p.indexOf(e),id=p.indexOf(d0);
    c1=reduce(cols.filter((_,i)=>i!==ie),n);c2=reduce(cols.filter((_,i)=>i!==id),n);both=reduce(cols.filter((_,i)=>i!==ie&&i!==id),n);
    const q=without(p,e);A(eq(c1.p,q)&&eq(c2.p,q)&&eq(both.p,without(q,d0)),"deletion ranks");
    const diff=c1.v.get(d0)^c2.v.get(d0);A(diff===v.get(e),"deletion physical difference");
    expected=xorRead(v.get(e),reads);actual=xorRead(diff,reads);wrong=has(diff,d0)?1:0;
  }else{
    const cols=p.map(i=>v.get(i)),u=B(a),w=B(a)|B(d);
    c1=reduce(cols.concat(u),n);c2=reduce(cols.concat(w),n);both=reduce(cols.concat(u,w),n);
    const q=p.concat(a).sort((x,y)=>x-y);A(eq(c1.p,q)&&eq(c2.p,q)&&eq(both.p,q.concat(d).sort((x,y)=>x-y)),"addition ranks");
    expected=reads.reduce((z,r)=>z^(r===a?1:(has(v.get(r),a)?1:0)),0);
    actual=0;wrong=0;for(const r of reads){const diff=c1.v.get(r)^c2.v.get(r);A(diff===(r===a||has(v.get(r),a)?B(d):0n),"addition physical difference");actual^=has(diff,d)?1:0;wrong^=has(diff,a)?1:0}
  }
  A(actual===expected,"actual reader mismatch");return {actual,wrong}
 }
 function dual(pr,n){
  const cols=pr.p.map(i=>pr.v.get(i)).concat(pr.f.map(B)), r=reduce(cols,n);A(r.p.length===n,"full basis");
  // V inverse columns are the coefficient masks of ambient unit vectors.
  const invT=range(n).map(j=>range(n).reduce((s,i)=>has(r.c.get(i),j)?s|B(i):s,0n));
  const actual=reduce(invT.slice(pr.p.length).map(x=>flip(x,n)),n);
  const expected=pr.f.map(f=>n+1-f).sort((x,y)=>x-y);A(eq(actual.p,expected),"dual pivots");
  for(const f of pr.f){let x=B(f);for(const i of pr.p)if(has(pr.v.get(i),f))x|=B(i);A(actual.v.get(n+1-f)===flip(x,n),"dual free transpose")}
  return {p:actual.p,f:range(n).filter(i=>!actual.p.includes(i)),v:actual.v}
 }
 let profiles=0, selected=0, cases=0, delCases=0, addCases=0, nonideal=0, xorCases=0, deepCases=0, wrongRejected=0, dualChecks=0, paddedCases=0, fullArityDuals=0, actualPass=0, actualFail=0;
 const examples=[];
 function visit(p){
  profiles++;const q=range(32).filter(i=>!p.includes(i)).map(i=>33-i).reverse(), a=requests(p), b=requests(q);
  let special=false;for(const [mode,legs] of [["same",[[p,a.del,true],[p,a.add,false]]],["upper",[[p,a.del,true],[q,b.del,true]]],["lower",[[p,a.add,false],[q,b.add,false]]]])for(let g=0;g<2;g++){const [pr,list,del]=legs[g];for(const pair of list){const e=del?pair[1]:pair[0], k=[mode,g,Number(mask(pr)+(del?-B(e):B(e)))].join(","), rs=readers.get(k);A(rs,"reader missing");const depth=del?pr.length-pr.indexOf(pair[0]):pair[1]-pr.filter(i=>i<pair[1]).length;if(rs.length===2||depth>10)special=true}}
  if(profiles%97!==1&&!special)return;selected++;
  for(const n of (selected<=3?[32,144]:[32])){
   const offset=(n-32)/2,pad=range(offset), full=pad.concat(p.map(i=>i+offset)), pr=make(full,n), dr=dual(pr,n);dualChecks++;if(n===144)fullArityDuals++;
   A(eq(dr.p,pad.concat(q.map(i=>i+offset))),"padded reverse pivots");
   for(const [mode,legs] of [["same",[[p,a.del,true,pr],[p,a.add,false,pr]]],["upper",[[p,a.del,true,pr],[q,b.del,true,dr]]],["lower",[[p,a.add,false,pr],[q,b.add,false,dr]]]])for(let g=0;g<2;g++){
    const [local,list,del,flag]=legs[g];for(const pair of list){const e=del?pair[1]:pair[0], key=[mode,g,Number(mask(local)+(del?-B(e):B(e)))].join(","),rs=readers.get(key);
     const z=directCase(flag,del,pair,rs,n,offset);cases++;if(del)delCases++;else addCases++;if(n===144)paddedCases++;
     if(rs.length!==1||rs[0]!==e)nonideal++;if(rs.length===2)xorCases++;
     const depth=del?local.length-local.indexOf(pair[0]):pair[1]-local.filter(i=>i<pair[1]).length;if(depth>10)deepCases++;
     if(z.actual)actualPass++;else actualFail++;if(z.actual!==z.wrong){wrongRejected++;if(examples.length<2)examples.push({n,profile:p,mode,leg:g,pair,reader:rs,actual:z.actual,wrong:z.wrong})}
    }
   }
  }
 }
 function gen(p,last,delta){if(p.length===16){visit(p);return}for(let z=last;z<=16&&delta+(16-p.length)*z<=30;z++)gen(p.concat(p.length+1+z),z,delta+z)}gen([],0,0);
 A(profiles===26103&&cases>0&&xorCases>0&&deepCases>0&&paddedCases>0&&wrongRejected>0,"coverage");
 return {profiles,selected,cases,delCases,addCases,nonideal,xorCases,deepCases,wrongRejected,dualChecks,paddedCases,fullArityDuals,actualPass,actualFail,examples,scope:"Actual pinned-source requests, direct ambient GF2 column elimination with coefficient masks, constructed witnesses per request; deterministic regression not universal proof or native evidence."}
}
const fs=require("fs"), crypto=require("crypto");
function pinned(p,b){const raw=fs.readFileSync(p);if(crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex")!==b)throw Error("blob mismatch");return raw.toString("utf8")}
console.log(JSON.stringify(audit(pinned(process.argv[2],"a433193c06f45de389e13a50a155a2d18e3e4adc"),pinned(process.argv[3],"5ac14565bbb83c857a56df1f42d30599a97d2e69")),null,2));
