'use strict';
function integrate(pins,wPins,assembly,large,turn,ext) {
 const need=(x,m)=>{if(!x)throw Error(m)};let checks=0;
 const req=(x,m)=>{need(x,m);checks++};
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n};
 const q=(a,b=1n)=>{if(Array.isArray(a))return a;let s=String(a);if(s.includes("/"))[a,b]=s.split("/");a=BigInt(a);b=BigInt(b);need(b>0n,"denominator");let g=gcd(a,b);return[a/g,b/g]};
 const add=(a,b)=>{a=q(a);b=q(b);return q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])};
 const mul=(a,b)=>{a=q(a);b=q(b);return q(a[0]*b[0],a[1]*b[1])};
 const sub=(a,b)=>add(a,mul(b,-1));
 const div=(a,b)=>{b=q(b);need(b[0]>0n,"positive divisor");return mul(a,q(b[1],b[0]))};
 const cmp=(a,b)=>{let n=sub(a,b)[0];return n<0n?-1:n>0n?1:0};
 const eq=(a,b,m)=>req(cmp(a,b)===0,m);
 const str=a=>q(a).join("/");
 const pow=(a,n)=>{a=q(a);return q(a[0]**BigInt(n),a[1]**BigInt(n))};
 const fac=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z};
 const sum=a=>a.reduce(add,q(0));
 const prod=a=>a.reduce(mul,q(1));
 const revision="c575eb63575aa1634cbf98afc3a47627136a9fce";
 req(pins.revision===revision,"source revision");
 req(pins.families.length===30&&wPins.length===38,"source inventory");
 const wm=new Map(wPins.map(x=>[x.path,x.blob]));req(wm.size===38,"duplicate W");
 let typed=[],counts=new Set,used=new Set;
 const profile=(family,sha,scope)=>{
  const [n,a,w,hi]=scope;req(a+w===n&&[25,26].includes(n)&&Number.isInteger(a)&&a>=0&&w>=0,"profile");
  req(hi===(n===25?"2.2403":"2.3"),"radial endpoint");
  req(wm.get(pins.root+"families/"+family)===sha,"W/PSD/continuous source mismatch "+family);
  used.add(sha);counts.add(n+":"+a);
  let signs=[];for(let k of [2,3])for(let j=k;j>=0;j--)if(j<=a&&k-j<=w)signs.push(Array(j).fill(0).concat(Array(k-j).fill(1)).join(","));
  typed.push({key:"typed-"+family,count:signs.length,signs});
 };
 for(const x of pins.families)profile(x.family,x.sha,x.scope);
 const [bf,bs]=pins.sources.binding,[ef,es]=pins.sources.extension;
 req(wm.get(pins.root+bf)===bs&&wm.get(pins.root+ef)===es,"binding/extension W");
 req(pins.families.some(x=>x.sha===es&&x.scope.join()==="26,22,4,2.3"),"extension base scope");
 req(!used.has(bs),"binding duplicate");used.add(bs);
 for(let i=7;i<=26;i++)req(counts.has("26:"+i),"26 scope "+i);
 for(let i=15;i<=25;i++)if(i!==22)req(counts.has("25:"+i),"25 scope "+i);
 req(counts.size===30&&used.size===31,"distinct retained W sources");
 let allSigns=["0,0","0,1","1,1","0,0,0","0,0,1","0,1,1","1,1,1"];
 typed.push({key:"typed-binding",count:7,signs:allSigns},{key:"typed-extension",count:7,signs:allSigns});
 const tasks=["psd","diagonal","onebody","assembly","pair-far","pair-low","pair-inner","pair-blend",...typed.map(x=>x.key)];
 req(tasks.length===40&&new Set(tasks).size===40&&typed.reduce((a,b)=>a+b.count,0)===206,"reduced scope");
 const L="3655185507559476189842074227/1125899906842624000000000000";
 eq(assembly.L,L,"assembly crop");
 req(assembly.checks===32316&&assembly.strip===15485,"assembly counts");
 eq(large.L,L,"replacement crop");
 req(large.integer_profiles_covered===132565&&large.breakpoint_evaluations===8879,"large coverage");
 req(cmp(large.maximum,L)<0&&cmp(large.slack,0)>0,"large branch margin");eq(add(large.maximum,large.slack),L,"large margin identity");
 req(turn.totalCoefficients===75&&turn.rows.turn.coefficients===35&&Object.keys(turn.rows).length===5,"turn scope");
 for(const v of Object.values(turn.rows))req(v.nonpositive===0&&cmp(v.min,0)>0,"turn positivity");
 req(turn.controls===3&&turn.vertexRatio==="26129/84671","turn controls");
 const Emax=q("27/25"),thresholds=["0/1","1/5","2/5","3/5","4/5","23/25","26/25","27/25"];
 const zs=[null,"19/40","93/200","451/1000","87/200","211/500","407/1000","77/200"];
 req(ext.rows.length===8&&ext.polynomial.length===6&&ext.quotient.length===9,"exterior scope");
 // Independently recompute every raw moment and the final fraction from the displayed coefficients.
 let floors=[],etas=[],moments=0,terms=0;
 for(let j=0;j<8;j++){
  const row=ext.rows[j],E=q(thresholds[j]);req(cmp(E,Emax)<=0,"turn domain");
  const T=div(add(40,E),25);eq(row.T,T,"threshold");
  req(row.z===zs[j],"share parameter");
  const D=Array.from({length:4},(_,i)=>sub(T,q(2*i,i+1))),delta=D[3],b=D.map(x=>div(delta,x)),c=b.map((x,i)=>i?sub(x,b[i-1]):x);
  req(c.every(x=>cmp(x,0)>0),"moment coefficients");eq(sum(c),1,"moment mass");
  let m=[];
  for(let n=0;n<=5;n++){
   let z=q(0);for(let u=0;u<=n;u++)for(let v=0;v<=n-u;v++)for(let s=0;s<=n-u-v;s++){
    let a=n-u-v-s, multinom=fac(n)/(fac(a)*fac(u)*fac(v)*fac(s));
    let k=mul(multinom,prod([pow(c[0],a),pow(c[1],u),pow(c[2],v),pow(c[3],s)]));
    z=add(z,mul(k,q(6,(2*s+1)*(2*v+2*s+2)*(2*u+2*v+2*s+3))));terms++;
   }eq(z,row.m[n],"moment "+j+":"+n);moments++;m.push(z);
  }
  const F=mul(div(pow(delta,4),prod(D)),sum(m.map((x,i)=>mul(x,ext.polynomial[i]))));
  eq(F,row.F,"floor "+j);req(cmp(F,0)>0&&(!j||cmp(F,floors[j-1])>0),"monotone floor");floors.push(F);
  if(j){const eta=div(row.z,add("3/2",mul(2,row.z)));eq(eta,row.eta,"share "+j);etas.push(eta)}else req(row.eta===null,"base share");
 }
 let exterior=floors[0];for(let j=1;j<8;j++)exterior=add(exterior,mul(etas[j-1],sub(floors[j],floors[j-1])));
 eq(exterior,ext.q,"combined exterior");
 const pi=q("314159265358979323846/100000000000000000000"),p2=pow(pi,2),den=sub(mul("9/8",p2),L);
 req(cmp(den,0)>0&&cmp(exterior,1)<0,"transfer denominator");
 const upper=div(mul(div(p2,2),sub(1,exterior)),den);
 eq(upper,ext.upper,"exact density transfer");
 const rounded="156956151073/250000000000",C="953508762529962502477561014205553/1518750000000000000000000000000000";
 eq(ext.rounded,rounded,"rounded bound");eq(ext.comparator,C,"comparator");req(cmp(upper,rounded)<0&&cmp(rounded,C)<0,"strict upper and competitor");eq(sub(C,rounded),ext.margin,"comparator margin");
 req(terms===1008&&moments===48,"moment coverage");
 return {checks,retainedOriginalShards:tasks.length,retainedTypedSigns:206,retainedTypedFamilies:32,uniqueRequiredWSources:used.size,unusedWSourcePins:wm.size-used.size,omittedOriginalShards:["pair-large","exterior"],replacements:["large-family-cut","turning-simplex","exterior-polynomial"],tasks,moments,terms,L,largeSlack:large.slack,upper:str(upper),rounded,comparator:C,margin:ext.margin,scope:"Exact integrated interface/endpoint checks. Requires actual retained crop execution and proof review; no native or full-theorem receipt."};
}
module.exports=integrate;
