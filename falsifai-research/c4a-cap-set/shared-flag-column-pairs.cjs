function sharedFlag(mtext,rtext){
 const A=(x,m)=>{if(!x)throw Error(m)}, n=32, b=i=>1n<<BigInt(i-1), rng=n=>Array.from({length:n},(_,i)=>i+1), bit=(x,i)=>Boolean(x&b(i)), mask=p=>p.reduce((s,i)=>s|b(i),0n), eq=(a,z)=>a.length===z.length&&a.every((x,i)=>x===z[i]), sort=p=>p.sort((a,z)=>a-z);
 A(mtext.length===196912&&rtext.length===3780011,"source lengths");
 const mt=new Int16Array(32768),rr=new Map();
 for(const l of mtext.trim().split(/\r?\n/).slice(1)){const [m,w,h,d]=l.split("\t");if(+m===7){A(+w===15,"window");mt[parseInt(h,16)]=+d}}
 for(const l of rtext.trim().split(/\r?\n/).slice(1)){const [m,g,h,v]=l.split("\t");rr.set([m,g,parseInt(h,16)].join(","),v.split(",").map(Number))}
 function target(p){const a=p[p.length-8];let h=0;for(const i of p.slice(-7)){const d=i-a;if(d<=15)h|=1<<(d-1)}return mt[h]?a+mt[h]:0}
 function red(cols){
  const v=new Map(),c=new Map();for(let j=0;j<cols.length;j++){let x=cols[j],y=b(j+1);for(let i=1;i<=n;i++){if(!bit(x,i))continue;if(v.has(i)){x^=v.get(i);y^=c.get(i)}else{v.set(i,x);c.set(i,y);break}}}
  const p=sort([...v.keys()]);for(let i=p.length-1;i>=0;i--)for(let j=0;j<i;j++)if(bit(v.get(p[j]),p[i])){v.set(p[j],v.get(p[j])^v.get(p[i]));c.set(p[j],c.get(p[j])^c.get(p[i]))}
  return {p,v,c}
 }
 let seed=0x51a2e1cf;function next(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
 function mix(v){for(let i=0;i<180;i++){const a=next()%v.length,d=next()%v.length;if(a!==d)v[a]^=v[d]}return v}
 function flag(p){const f=rng(n).filter(i=>!p.includes(i));let pos=p.map(i=>f.reduce((x,j)=>j>i&&(next()&1)?x|b(j):x,b(i)));pos=mix(pos);const neg=mix(f.map(b)).map(x=>pos.reduce((z,y)=>(next()&1)?z^y:z,x));const all=pos.concat(neg),full=red(all);A(full.p.length===n,"flag basis");const dual=rng(n).map(j=>rng(n).reduce((s,i)=>bit(full.c.get(i),j)?s|b(n+1-i):s,0n));return {pos,neg,dualPos:dual.slice(pos.length),dualNeg:dual.slice(0,pos.length)}}
 function hi(x){for(let i=n;i>0;i--)if(bit(x,i))return i;throw Error("zero form")}
 function lo(x){for(let i=1;i<=n;i++)if(bit(x,i))return i;throw Error("zero quotient")}
 function read(x,rs){return rs.reduce((a,r)=>a^(bit(x,r)?1:0),0)}
 const totals={flags:0,orientationFlags:0,pairs:0,deletionPairs:0,additionPairs:0,sharedEndpointPairs:0,selectedPairs:0,readerComparisons:0,readerGood:0,readerBad:0,wrongReaderDetected:0};const examples=[];
 function leg(pos,neg,del,labels){
  const W=red(pos),P=W.p,F=rng(n).filter(i=>!P.includes(i));A(P.length===16,"rank");
  const forms=pos.map((_,j)=>P.reduce((s,p)=>bit(W.c.get(p),j+1)?s|b(p):s,0n));
  const quot=neg.map(x=>P.reduce((s,p)=>bit(x,p)?s^W.v.get(p):s,x));
  // These are the actual basis/quotient coordinates, not pair-specific constructed flags.
  const cols=del?pos:neg, ends=cols.map((x,i)=>del?red(pos.filter((_,j)=>j!==i)):red(pos.concat(x)));
  for(let i=0;i<cols.length;i++)for(let j=i+1;j<cols.length;j++){
   totals.pairs++;totals[del?"deletionPairs":"additionPairs"]++;
   const R=ends[i],S=ends[j], same=eq(R.p,S.p);
   let a,d,pred=false;
   if(del){const ei=hi(forms[i]),ej=hi(forms[j]);pred=ei===ej;if(pred){a=hi(forms[i]^forms[j]);d=ei}}
   else {const ai=lo(quot[i]),aj=lo(quot[j]);pred=ai===aj;if(pred){a=ai;d=lo(quot[i]^quot[j])}}
   A(same===pred,"common endpoint iff");
   if(!same)continue;totals.sharedEndpointPairs++;
   const both=del?red(pos.filter((_,k)=>k!==i&&k!==j)):red(pos.concat(cols[i],cols[j]));
   const actualNew=del?R.p.filter(x=>!both.p.includes(x)):both.p.filter(x=>!R.p.includes(x));
   A(actualNew.length===1&&actualNew[0]===(del?a:d),"actual second pivot");
   const predictedSelected=del?target(P.filter(x=>x!==a&&x!==d))===a:target(sort(P.concat(a)))===d;
   const actualSelected=target(del?both.p:R.p)===actualNew[0];
   A(predictedSelected===actualSelected,"matching status");
   if(!actualSelected)continue;totals.selectedPairs++;
   for(const [mode,g] of labels){
    const key=[mode,g,Number(mask(R.p))].join(","),rs=rr.get(key);A(rs,"missing source reader "+key);
    let actual,expected,wrong;
    if(del){const diff=R.v.get(a)^S.v.get(a);A(diff===W.v.get(d),"deletion reader vector");actual=read(diff,rs);expected=read(W.v.get(d),rs);wrong=bit(diff,a)?1:0}
    else{actual=0;expected=0;wrong=0;for(const p of rs){const diff=R.v.get(p)^S.v.get(p);actual^=bit(diff,d)?1:0;expected^=p===a?1:(bit(W.v.get(p),a)?1:0);wrong^=bit(diff,a)?1:0}}
    A(actual===expected,"actual reader value");totals.readerComparisons++;totals[actual?"readerGood":"readerBad"]++;if(actual!==wrong){totals.wrongReaderDetected++;if(examples.length<2)examples.push({P,del,i,j,a,d,key,rs,actual,wrong})}
   }
  }
 }
 let profileCount=0;function visit(P){profileCount++;if(profileCount!==1&&profileCount%809!==0)return;const f=flag(P);A(eq(red(f.pos).p,P),"input pivot profile");const dp=red(f.dualPos).p;A(eq(dp,rng(n).filter(i=>!P.includes(i)).map(i=>n+1-i).reverse()),"dual profile");totals.flags++;totals.orientationFlags+=2;
 leg(f.pos,f.neg,true,[["same",0],["upper",0]]);leg(f.pos,f.neg,false,[["same",1],["lower",0]]);leg(f.dualPos,f.dualNeg,true,[["same",0],["upper",1]]);leg(f.dualPos,f.dualNeg,false,[["same",1],["lower",1]])}
 function gen(p,last,delta){if(p.length===16){visit(p);return}for(let z=last;z<=16&&delta+(16-p.length)*z<=30;z++)gen(p.concat(p.length+1+z),z,delta+z)}gen([],0,0);
 A(profileCount===26103&&totals.selectedPairs&&totals.readerBad&&totals.readerGood&&totals.wrongReaderDetected,"coverage");
 return {profileCount,...totals,examples,scope:"Deterministic nonuniform shared invertible flags on actual priced profiles; all actual column pairs on each flag in both orientations, no statistical or native claim."}
}
const fs=require("fs"), crypto=require("crypto");
function pinned(p,b){const raw=fs.readFileSync(p);if(crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex")!==b)throw Error("blob mismatch");return raw.toString("utf8")}
console.log(JSON.stringify(sharedFlag(pinned(process.argv[2],"a433193c06f45de389e13a50a155a2d18e3e4adc"),pinned(process.argv[3],"5ac14565bbb83c857a56df1f42d30599a97d2e69")),null,2));
