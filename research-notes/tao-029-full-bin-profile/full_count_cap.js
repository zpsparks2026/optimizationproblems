'use strict';
function audit(inherited,weak){
 const D=500000000, T=[8624,870,900,950,970,990,995,1000], U0=6032359920;
 function ck(x,s){if(!x)throw Error(s)}
 function safe(x){ck(Number.isSafeInteger(x),"unsafe integer");return x}
 function row(c,cs,pen){ck(cs.every(x=>Number.isSafeInteger(x)&&x>=0),"harmonic");const U=safe(172*(100000000+42*c+cs.reduce((a,b)=>a+b,0)));const w=Array(8).fill(0);for(const [t,x] of pen){ck(T.includes(t)&&Number.isSafeInteger(x)&&x>=0,"threshold/weight");w[T.indexOf(t)]+=safe(5*x)}ck(U>=0&&safe(U+21*w.reduce((a,b)=>a+b,0))<Number.MAX_SAFE_INTEGER,"range");return {U,w,terms:w.map((v,i)=>[i,v]).filter(x=>x[1])}}
 const cum=[3500000,8200000,25000000,36500000,52000000,52000000,61600000];
 const base=row(-10458050,[47777360,138146190,112670130,61056830,14659450],cum.map((x,i)=>[T[i+1],x-(i?cum[i-1]:0)]));
 ck(base.U===U0,"base cap normalization");
 const old=[base,...inherited.single.map(r=>row(r[2],r.slice(4),[[r[0],r[3]]])),...inherited.joint.map(r=>row(r[4],r.slice(7),[[r[0],r[5]],[r[1],r[6]]]))];
 const newer=weak.rows.map(r=>row(r[0],r.slice(1,12),[[8624,r[12]],[870,r[13]],[990,r[14]]]));
 ck(old.length===51&&newer.length===36&&weak.den===100000000,"row count");
 const cProof=old.find(r=>r.w[5]>0&&r.U<20*r.w[5]);ck(!!cProof,"C<=19 missing");
 function cap(rows,counts){let v=U0;for(const r of rows){let s=r.U;for(const [i,w]of r.terms)s-=w*counts[i];v=Math.min(v,s)}return v}
 function bigCap(rows,counts){let v=BigInt(U0);for(const r of rows){let s=BigInt(r.U);for(let i=0;i<8;i++)s-=BigInt(r.w[i])*BigInt(counts[i]);if(s<v)v=s}return v}
 const Ks=Array.from({length:22},()=>new Set());
 let graphs=0;
 function rec(i,left,a){if(i===5){if(left%5)return;let v=[...a,left/5],K=v[1]+2*v[2]+3*v[3]+4*v[4];for(let B=0;B<=v[1];B++){graphs++;Ks[B].add(K)}return}for(let j=0;j*i<=left;j++)rec(i+1,left-i*j,[...a,j])}rec(1,43,[]);
 ck(graphs===12336,"graph profile count");
 const coarse=new Map();
 for(let B=0;B<=21;B++)for(const K of Ks[B])for(let C=0;C<=Math.min(B,19);C++){
  const cnt=[K,B,C,C,C,C,0,0],a=cap(old,cnt),b=cap(newer,cnt);
  coarse.set(`${K},${B},${C}`,{a,b,v:Math.min(a,b)})
 }
 const levels=[0,4*D,9*D], uppers=[4*D,9*D,U0];
 const stats=Array.from({length:6},(_,i)=>({branch:i,oldRetained:0,newRetained:0,removed:0,strictlyLowerUpper:0,maxReduction:0,example:null}));
 let typed=0,joint=0,cOut=0,bigChecks=0,strict=0,negative=0,oldnegative=0,maxFullGap=0,maxFullExample=null;
 function inspect(B,m){
  typed++;
  let c=[0,B];for(let j=0;j<6;j++)c.push(c.at(-1)-m[j]);
  const C=c[5];ck(c.length===8&&c[7]===m[6]&&C===m[4]+m[5]+m[6],"nested counts");
  if(C>19){cOut++;return}
  const f=cap(old,c); // no K coefficients in old
  if(typed%1021===0){ck(BigInt(f)===bigCap(old,c),"independent BigInt full");bigChecks++}
  for(const K of Ks[B]){
   joint++;const p=coarse.get(`${K},${B},${C}`);const v=Math.min(f,p.b);ck(v<=p.v,"not a tightening");
   if(v<p.v){strict++;if(p.v-v>maxFullGap){maxFullGap=p.v-v;maxFullExample={K,B,C,m:[...m],old:p.v,new:v}}}
   if(v<0)negative++;if(p.v<0)oldnegative++;
   if(typed%1021===0){let cc=[...c];cc[0]=K;ck(BigInt(v)===bigCap([...old,...newer],cc),"independent BigInt joint");bigChecks++}
   for(let i=0;i<3;i++){
    const s=stats[2*i+(C>=6?1:0)],l=levels[i],u=uppers[i],a=Math.min(u,p.v),b=Math.min(u,v);
    if(a>=l){s.oldRetained++;if(b<l){s.removed++;if(!s.example)s.example={K,B,C,m:[...m],oldUpper:a,newUpper:b,lower:l}}else{ s.newRetained++;if(b<a){s.strictlyLowerUpper++;s.maxReduction=Math.max(s.maxReduction,a-b)}}}
   }
  }
 }
 function types(B,i,left,a){if(i===6){inspect(B,[...a,left]);return}for(let j=0;j<=left;j++)types(B,i+1,left-j,[...a,j])}
 for(let B=0;B<=21;B++)types(B,0,B,[]);
 ck(typed===1184040,"typed profile count");
 ck(stats.every(s=>s.oldRetained===s.newRetained+s.removed),"partition count");
 ck(stats[5].newRetained===0,"prior empty branch");
 ck(strict>0&&stats.some(s=>s.removed>0),"no improvement");
 return {denominator:D,rows:87,graphProfiles:graphs,distinctKB:Ks.reduce((a,x)=>a+x.size,0),typedProfiles:typed,excludedCAbove19:cOut,jointProfiles:joint,strictCaps:strict,negativeFullCaps:negative,negativeCoarseCaps:oldnegative,maximumCapReduction:maxFullGap,maximumExample:maxFullExample,bigIntCrossChecks:bigChecks,capCProof:cProof,branches:stats}
}
if(require.main===module) console.log(JSON.stringify(audit(require('./inherited_coefficients.json'),require('./weak_coefficients.json')),null,2));
module.exports=audit;
