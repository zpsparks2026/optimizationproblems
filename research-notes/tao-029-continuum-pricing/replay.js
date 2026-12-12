'use strict';
const A=require('./pricing.js');
const replay=function replay(A){
 const {q,Z,O,edges,edge,choose,typedBV,value,bounds,prunePSD,partition,typeH,profileMin,profiles43,mixedUpper,constant,ck}=A;
 const dot=(a,b)=>a.reduce((s,x,i)=>s.add(q(x).mul(b[i])),Z);
 let X=[[1,0,0,0,0],["-112/113","15/113",0,0,0]];for(let j=1;j<5;j++)for(let s of [-1,1])X.push(Array.from({length:5},(_,i)=>i===j?s:0));
 const N=X.length, D=X.map(a=>X.map(b=>dot(a,b)));ck(D.every((r,i)=>r.every((v,j)=>i===j?v.cmp(1)===0:v.cmp("1/2")<=0)),"positive control invalid");
 const cases=[{k:0,v:[1,"-1/3"],type:0},{k:1,v:[1,"-1/3"],type:1},{k:2,v:[1],type:6},{k:2,v:[1,"1/2"],type:7},{k:1,v:[1,2],type:7},{k:0,v:[1],type:0}];
 function scalarF(u,v){return v.reduce((s,c,i)=>s.add(q(c).mul(u.mul(2).pow(i))),Z)}
 function scalarZ(k,u,v,t){let a=O;if(!k)return a;let w=t.sub(u.mul(v)),z=O.sub(u.pow(2)).mul(O.sub(v.pow(2))),b=w.mul(2);for(let i=1;i<k;i++){let c=w.mul(2).mul(b).sub(z.mul(a));a=b;b=c}return b.div(k+1)}
 let out=[],single=0,boxChecks=0,strictGain=0,negativeControl=0,cache=new Map();
 let subsets=[];for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++)subsets.push([a,b,c,d]);
 for(let {k,v,type}of cases){
  let c=+(type===0),full=Z,total=Z;
  for(let x=0;x<N;x++){let g=q(c);for(let p=0;p<N;p++)if(p!==x)g=g.add(typeH(D[x][p],type));ck(g.cmp(0)>=0&&g.cmp(1)<=0,"bad type");for(let y=0;y<N;y++)for(let z=0;z<N;z++){let u=D[x][y],w=D[x][z];full=full.add(g.mul(scalarF(u,v)).mul(scalarF(w,v)).mul(scalarZ(k,u,w,D[y][z])))}}
  let i=0;for(let S of subsets){let x=edges.map(([a,b])=>D[S[a]][S[b]]),h=x.map(t=>typeH(t,type)),key=[k,v,type,h].join("|"),p=cache.get(key);if(!p){p=typedBV(N,k,v,c,h);cache.set(key,p)}let exact=value(p,x);total=total.add(exact);
   if(i++%35===0){let b=x.map(t=>[t,t]),s=bounds(p,b);ck(s.upper.cmp(exact)===0&&s.lower.cmp(exact)===0,"singleton mismatch");single++;
    let wide=x.map(t=>[t.sub("1/100"),t.add("1/100")]),r=bounds(p,wide);ck(r.lower.cmp(exact)<=0&&r.upper.cmp(exact)>=0,"box center");if(r.upper.cmp(r.naive[1])<0)strictGain++;for(let j=0;j<5;j++){let pt=wide.map(([a,b],i)=>a.add(b.sub(a).mul(q((j+i)%5).div(4))));let val=value(p,pt);ck(r.lower.cmp(val)<=0&&r.upper.cmp(val)>=0,"offgrid outside bound");boxChecks++}
   }
  }total=total.div(choose(N,4));ck(total.cmp(full)===0&&full.cmp(0)>=0,"full-code normalization or positivity");out.push({k,type,v,full:String(full),lifted:String(total)})
 }
 let pr=prunePSD(Array.from({length:6},(_,i)=>i===0||i===1||i===3?["-9/10","-4/5"]:["0","0"]));ck(pr!==null,"bad Gram cell not pruned");negativeControl++;
 let feasible=prunePSD(Array(6).fill(["0","0"]));ck(feasible===null,"identity pruned");negativeControl++;
 let P=profiles43();ck(P.length===7075,"S48 profile count mismatch");let mn=profileMin(P,[1,-1,0,0,0,0,0]);ck(mn.cmp(0)===0,"profile minimum");
 let T=partition("-1","1/2",["-87/100","-9/10","-19/20","-97/100","-99/100","-199/200","-1"]);let checks=0;for(let s of T)for(let type=0;type<8;type++){let h=typeH(s.sample,type);for(let t of [s.box[0].mul(3).add(s.box[1]).div(4),s.box[0].add(s.box[1].mul(3)).div(4)]){ck(typeH(t,type)===h,"mask state");checks++}}
 let demo=mixedUpper(constant("-2"),Array(6).fill(["0","0"]),q("1/2"),mn);ck(demo.strict&&String(demo.upper)==="-3/2","strict synthetic pricing");let blocked=mixedUpper(constant("-2"),Array(6).fill(["0","0"]),q("3"),mn);ck(!blocked.strict,"positive pricing false pass");negativeControl++;
 return {N,subsets:subsets.length,fullCodeEqualities:out,polynomialCache:cache.size,singletonChecks:single,offgridChecks:boxChecks,centeredStrictImprovements:strictGain,invalidPSDControl:{ids:pr.ids,upper:String(pr.upper)},negativeControls:negativeControl,profileCount:P.length,profileMinimum:String(mn),thresholdStates:T.length,maskChecks:checks,syntheticPricing:{strict:String(demo.upper),rejected:String(blocked.upper)}}
};
console.log(JSON.stringify(replay(A),null,2));
