"use strict";
// Independently reconstruct the exact finite objective and relaxation schedule.
// No prior private archive required to generate the schedule. Continuous proofs
// (typed/PSD/W/scalar/exterior) remain separate hypotheses of this arithmetic.
function makeVerifier(){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n};
 class F {
  constructor(x,y=1){if(x instanceof F){this.n=x.n;this.d=x.d;return}if(typeof x==="string"&&x.includes("/"))[x,y]=x.split("/");else if(typeof x==="string"&&x.includes(".")){let s=x.split("."),z=10n**BigInt(s[1].length);x=BigInt(s[0])*z+BigInt(s[1])*(s[0].startsWith("-")?-1n:1n);y=z}x=BigInt(x);y=BigInt(y);if(y===0n)throw Error("zero denominator");if(y<0n){x=-x;y=-y}let g=gcd(x,y);this.n=x/g;this.d=y/g}
  add(x){x=q(x);return q(this.n*x.d+x.n*this.d,this.d*x.d)} sub(x){x=q(x);return q(this.n*x.d-x.n*this.d,this.d*x.d)} mul(x){x=q(x);return q(this.n*x.n,this.d*x.d)} div(x){x=q(x);return q(this.n*x.d,this.d*x.n)}
  cmp(x){x=q(x);let d=this.n*x.d-x.n*this.d;return d<0n?-1:d>0n?1:0} str(){return this.n+"/"+this.d}
 }
 const q=(x,y=1)=>new F(x,y), min=(...x)=>x.reduce((a,b)=>a.cmp(b)<=0?a:b),max=(...x)=>x.reduce((a,b)=>a.cmp(b)>=0?a:b);
 const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z};
 const L=q("7139008064413322930837688400090719/2199023255552000000000000000000000"),cap=q("5471880213640047/576460752303423488"),theta=q("31801/200000"),bt=q("2202652827762/2000000000000"),one=q(1);
 const keys=[["0,0","0,1","1,1"],["0,0,0","0,0,1","0,1,1","1,1,1"]];
 const count=(a,w,key)=>{let parts=key.split(","),k=parts.length,j=parts.filter(x=>x==="0").length;return C(a,j)*C(w,k-j)};
 function objective(j,a,w){if(j.M!==a+w)throw Error("M");let v=q(j.constants.W[0]).mul(a).add(q(j.constants.W[1]).mul(w));for(let k of [0,1])for(const key of keys[k]){let n=count(a,w,key);if(n){let t=q(j.constants[k?"kappa":"beta"][key]).mul(n);v=k?v.add(t):v.sub(t)}}return v}
 function derive(j,a,w,blend){
  let n=a+w,base=objective(j,a,w),[c0,c1,c2]=blend.bounds.map(x=>q(x.m));let margins=[];
  for(let c=0;c<=(n===25?3:2);c++)for(let b=0;b<=(n===26&&w>0?1:0);b++){
   let d=L.sub(cap.mul(c)),z=b?d:max(d,L.sub(bt).sub(c0.mul(a)).sub(c1.mul(w)).sub(c2.mul(c)).div(one.sub(theta)));
   margins.push({b,c,m:z.sub(base)});
  }
  let m=min(...margins.map(x=>x.m));if(m.cmp(0)<=0)throw Error("nonpositive margin");
  return {objective:base.str(),min_margin:m.str(),relax_pair:m.div(2*C(n,2)).str(),relax_triple:m.div(4*C(n,3)).str(),upper:base.add(m.mul("3/4")).str(),profiles:margins.length};
 }
 function transfer(j,a0,blend){
 const w0=25-a0;
 if(j.M!==25||j.lo.join()!=="2.0,2.0161"||j.hi.join()!=="2.0161,2.2403"||![24,25].includes(a0))throw Error("cross source scope");
 const row=derive(j,a0,w0,blend),dp=q(row.relax_pair),dt=q(row.relax_triple);
 const [c0,c1,c2]=blend.bounds.map(x=>q(x.m));
 const cases=a0===24?[[25,1,0]]:[[25,0,1],[26,0,0]];
 let result=[];
 for(const [a,w,b] of cases){
  if(a+w<25||a+w+b!==26||q(j.lam[0]).cmp(0)<0||(w&&q(j.lam[1]).cmp(0)<0))throw Error("cross active lambda");
  let u=q(j.constants.W[0]).mul(a).add(q(j.constants.W[1]).mul(w));
  for(let k of [0,1])for(const key of keys[k]){
   const n=count(a,w,key);if(!n)continue;
   if(!count(a0,w0,key))throw Error("unverified cross label "+key);
   const t=q(j.constants[k?"kappa":"beta"][key]);u=k?u.add(t.add(dt).mul(n)):u.sub(t.sub(dp).mul(n));
  }
  for(let c=0;c<=2;c++){
   let deletion=u.add(q("217/10000").mul(b)).add(cap.mul(c));
   let coupled=one.sub(theta).mul(u).add(bt).add(c0.mul(a)).add(c1.mul(w)).add(c2.mul(c)).sub(q("43/10000").mul(b));
   result.push({profile:[26,a,w,b,c].join(":"),source:"25:"+a0,bound:min(deletion,coupled).str()});
  }
 }
 return result;
 }
 function assemble(derived,src){
  let checks=0,controls=0;function req(x,m){if(!x)throw Error(m);checks++}
  const [c0,c1,c2]=src.blend.bounds.map(x=>q(x.m)),[f0,f1,f2]=src.far.bounds.map(x=>q(x.m)),[m0,m1]=src.low.bounds.map(x=>q(x.m)),t=q(src.low.t).div(2),ft=q(src.far.t).div(2);
  req(q(src.blend.theta).cmp(theta)===0&&q(src.blend.t).div(2).cmp(bt)<=0,"blend pins");
  req(f0.cmp(f1)>=0&&f1.cmp(f2)>=0&&f2.cmp(0)<0,"ordered far weights");
  let dmap=new Map();for(const row of derived){let [n,a,w]=row.scope;req(a+w===n&&!dmap.has(n+":"+a),"scope");let base=q(row.objective),m=q(row.min_margin);req(m.cmp(0)>0&&q(row.relax_pair).mul(C(n,2)).cmp(m.div(2))===0&&q(row.relax_triple).mul(C(n,3)).cmp(m.div(4))===0,"relaxation");dmap.set(n+":"+a,base.add(m.mul("3/4")))}
  req(dmap.size===28&&!dmap.has("26:25")&&!dmap.has("26:26"),"28 retained families");for(let a=7;a<=24;a++)req(dmap.has("26:"+a),"26 profile");for(let a=15;a<=25;a++)if(a!==22)req(dmap.has("25:"+a),"25 profile");
  const base=q(src.direct),ceiling=q("278863530999534667/85899345920000000");
 const cross=new Map();for(const row of src.cross){req(!cross.has(row.profile),"duplicate cross profile");req(q(row.bound).cmp(ceiling)<=0,"cross bound");cross.set(row.profile,q(row.bound))}
 req(cross.size===9,"nine cross profiles");let crossUsed=0;
  req(base.cmp(ceiling)<0,"direct compact bound");
  const coupled=(P,a,w,c)=>one.sub(theta).mul(P).add(bt).add(c0.mul(a)).add(c1.mul(w)).add(c2.mul(c));
  const rows={},args={};function put(k,v,x){req(v.cmp(ceiling)<=0,"branch "+k);if(!(k in rows)||v.cmp(rows[k])>0){rows[k]=v;args[k]=x}}
  let n26=0,n25=0;
  for(let c=0;c<=2;c++)for(let a=0;a<=26;a++)for(let w=0;w<=26-a;w++){
   let b=26-a-w,P=t.add(q("1015851/10000000").mul(a)).add(q("920131/10000000").mul(w));
   let v=min(P.add(q("217/10000").mul(b)).add(cap.mul(c)),coupled(P,a,w,c).sub(q("43/10000").mul(b)),ft.add(f0.mul(a)).add(q("98729/1000000").mul(w)).add(f1.mul(b)).add(f2.mul(c)));
   if(a>=25&&b<=1){let z=cross.get([26,a,w,b,c].join(":"));req(z!==undefined,"missing cross profile");v=min(v,z);crossUsed++}
   else if(a>=7&&b<=1){let z=dmap.get("26:"+a),d=z.add(cap.mul(c));v=min(v,b?d:min(d,coupled(z,a,26-a,c)))}
   put("26 inner + "+c+" outer",v,[a,w,b,c]);n26++;
  }
  for(let c=0;c<=3;c++)for(let a=0;a<=25;a++){
   let w=25-a,P=a<=14?t.add(m0.mul(a)).add(m1.mul(w)):a===22?base:dmap.get("25:"+a);
   let v=P.add(cap.mul(c));if(c>=2)v=min(v,coupled(P,a,w,c));
   put("25 compact + "+c+" outer",v,[a,w,0,c]);n25++;
  }
  put("<=23",q("3197/1000"),["cap sum"]);for(let M=24;M<=28;M++)put("far "+M,ft.add(f0.mul(24)).add(M>=25?f1:0).add(f2.mul(Math.max(0,M-25))),[M]);
  let I=M=>q(src.inner.t).div(2).add(q(src.inner.bounds[0].m).mul(M));
  put("27 inner",I(27),[27,0]);put("27 inner + 1 outer",I(27).add(cap),[27,1]);put("28 inner",I(28),[28,0]);
  put(">=29",q(src.largeMax),["proved large-family maximum"]);
  req(Object.keys(rows).length===17,"17 classes");
  // Symbolic cover does not require enumeration of arbitrary cardinalities.
  // Check the finite nontrivial strip and all boundary alternatives separately.
  let strip=0;for(let M=25;M<=28;M++)for(let a=0;a<=M;a++)for(let w=0;w<=M-a;w++)for(let b=0;b<=M-a-w;b++){
   let c=M-a-w-b,nu=M-c;let k;if(nu>=27){req((nu===27&&c<=1)||(nu===28&&c===0),"large inner");k=nu===28?"28 inner":c?"27 inner + 1 outer":"27 inner"}else if(nu===26){req(c<=2,"26 inner");k="26 inner + "+c+" outer"}else if(a+w>=25){req(a+w===25&&nu===25&&b===0&&c<=3,"compact");k="25 compact + "+c+" outer"}else{req(a+w<=24&&nu<=25,"far");k="far "+M}req(k in rows,"strip coverage");strip++
  }
  let pi=q("314159265358979323846/100000000000000000000"),p2=pi.mul(pi),exterior=q(src.exterior),compar=q("0.6278220686657682");
  function endpoint(L){return p2.div(2).mul(one.sub(exterior)).div(p2.mul("9/8").sub(L))}
  let V=endpoint(ceiling);req(V.cmp("627821604210/1000000000000")<0&&V.cmp(compar)<0,"strict endpoint");
  // Negative controls are insufficient routes, not geometric counterexamples.
  req(crossUsed===9,"all nine substitutions consumed");
  return {checks,controls,crossUsed,n26,n25,strip,rows:Object.fromEntries(Object.entries(rows).map(([k,v])=>[k,v.str()])),argmax:args,L:ceiling.str(),density:V.str(),scope:"independent finite arithmetic; conditional on continuous witnesses, PSD, W and exterior"};
 }
 return {derive,assemble,transfer};
}
if(typeof module!=="undefined")module.exports=makeVerifier;
