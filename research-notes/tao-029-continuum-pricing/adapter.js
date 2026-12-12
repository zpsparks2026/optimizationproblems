'use strict';
const A=require('./pricing.js');
const H=require('./pair_harmonic.js');
// Dependency is immutable, see README. Override only for a verified mirror.
const W=require(process.env.TAO29_WEIGHTED_COMPILER || '../GPT_CELL_CUT_COMPILER_20261211/weighted_compiler.js');
const {q,Z,edges,choose,constant,add,scale,typedBV,partition,typeH,bounds,prunePSD,profileMin,profiles43,ck}=A;
const typeCuts=['-87/100','-9/10','-19/20','-97/100','-99/100','-199/200','-1'];
const weak=q('-4312/5000'),strong=q('-87/100');
function graphLift(N,x){
 const e=edges.map((v,i)=>({v,K:q(x[i]).cmp(weak)<=0,B:q(x[i]).cmp(strong)<=0}));
 const lift=m=>q(choose(N,m)).div(choose(4,m));
 let K=Z,B=Z,W=Z,T=Z,KK=Z,KB=Z,BB=Z;
 for(let a of e){if(a.K)K=K.add(lift(2));if(a.B)B=B.add(lift(2));for(let b of e){let n=new Set([...a.v,...b.v]).size;if(a.K&&b.K){KK=KK.add(lift(n));if(n===3)W=W.add(lift(3).div(2));}if(a.K&&b.B)KB=KB.add(lift(n));if(a.B&&b.B)BB=BB.add(lift(n));}}
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)if(new Set([a,b,c,d]).size===4&&[A.edge(a,b),A.edge(b,c),A.edge(c,d)].every(i=>e[i].K))T=T.add(lift(4).div(2));
 return [K,B,W,T,KK,KB,BB];
}
function dot(a,b){return a.reduce((s,x,i)=>s.add(q(x).mul(b[i])),Z)}
function polynomial(N,flags,factors,beta,cache){
 let hs=factors.map(f=>flags.map(x=>f.kind==='pair'?String(H.hValue(x,f.types)):typeH(x,f.type))),g=beta?graphLift(N,flags):null;
 let key=JSON.stringify([N,factors.map(f=>f.kind==='pair'?['pair',f.l,f.types.map(x=>String(q(x))),String(q(f.weight))]:['bv',f.k,f.type,f.vec.map(x=>String(q(x))),String(q(f.weight))]),beta&&beta.map(x=>String(q(x))),hs,g&&g.map(String)]),p=cache.get(key);
 if(p)return p;
 p=constant(g?dot(g,beta):0);
 for(let j=0;j<factors.length;j++){let f=factors[j],w=q(f.weight);ck(w.cmp(0)>=0,'negative PSD factor weight');p=add(p,scale(f.kind==='pair'?H.typedPair(N,f.l,f.types,flags):typedBV(N,f.k,f.vec,+(f.type===0),hs[j]),w));}
 cache.set(key,p);return p;
}
function intEndpoint(x,D){x=q(x).mul(D);ck(x.d===1n&&x.n>=-BigInt(D)&&2n*x.n<=BigInt(D),'cell endpoint off declared exact grid');return Number(x.n)}
function priceCell(N,D,ibox,factors,items,beta=null,profiles=null,maxStates=4096,cache=new Map()){
 ck(Number.isSafeInteger(D)&&D>=2&&D<=1e9&&D%10000===0,'D must be multiple of 10000, at most 1e9');
 ck(Number.isSafeInteger(N)&&N>=4&&N<=1000&&ibox.length===6&&ibox.every(([a,b])=>Number.isSafeInteger(a)&&Number.isSafeInteger(b)&&a>=-D&&a<=b&&2*b<=D),'invalid box');
 ck(Number.isSafeInteger(maxStates)&&maxStates>=1,'budget');ck(!beta||(beta.length===7&&profiles&&profiles.length),'missing seven-dimensional exact profiles');
 for(let f of factors){ck(q(f.weight).cmp(0)>=0,'negative PSD factor weight');if(f.kind==='pair'){ck(Number.isSafeInteger(f.l)&&f.l>=0&&f.l<=12&&Array.isArray(f.types)&&f.types.length===8,'invalid pair factor');f.types.forEach(q);}else{ck(f.kind===undefined||f.kind==='bv','unknown factor kind');ck(Number.isSafeInteger(f.k)&&f.k>=0&&f.k<=6&&Number.isInteger(f.type)&&f.type>=0&&f.type<=7&&Array.isArray(f.vec)&&f.vec.length>0&&f.vec.length<=7,'invalid factor');}}
 // Partition only at boundaries of the types actually used.
 let relevant=factors.flatMap(f=>f.kind==='pair'?H.pairCuts(f.types):f.type===0?[typeCuts[0]]:f.type===7?[typeCuts[6]]:[typeCuts[f.type-1],typeCuts[f.type]]);
 let cuts=[...relevant,...(beta?[String(weak),String(strong)]:[])];
 let states=ibox.map(([a,b])=>partition(q(a).div(D),q(b).div(D),cuts));
 let count=states.reduce((a,b)=>a*BigInt(b.length),1n),min=beta?profileMin(profiles,beta):Z;
 if(count>BigInt(maxStates))return {status:'UNRESOLVED_STATE_BUDGET',count:String(count),minimum:String(min)};
 let S=Array(6),top=null,pruned=0,priced=0,cutFallback=0;
 function walk(i){if(i<6){for(let s of states[i]){S[i]=s;walk(i+1)}return;}
  let box=S.map(s=>s.box);if(prunePSD(box)){pruned++;return;}
  let p=polynomial(N,S.map(s=>s.sample),factors,beta,cache),upper=bounds(p,box).upper;
  if(items.length){let d=W.compileWeightedCell(N,D,box.map(b=>b.map(t=>intEndpoint(t,D))),items);upper=upper.add(d.upper);if(d.mode!=='joint')cutFallback++;}
  priced++;if(top===null||top.cmp(upper)<0)top=upper;
 }
 walk(0);ck(BigInt(priced+pruned)===count,'incomplete state cover');
 return {status:top===null?'PRUNED_ALL':top.cmp(min)<0?'STRICT_CELL':'UNRESOLVED',upper:top===null?null:String(top),minimum:String(min),count:String(count),priced,pruned,cutFallback};
}
module.exports={priceCell,graphLift,polynomial};
