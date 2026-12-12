'use strict';
const A=require('./pricing.js');
const {q,Z,edges,edge,choose,constant,variable,add,sub,mul,scale,typeH,ck}=A;
const cuts=['-87/100','-9/10','-19/20','-97/100','-99/100','-199/200','-1'];
function pairCuts(v){ck(v.length===8,'eight type coefficients required');return cuts.filter((_,i)=>q(v[i]).cmp(v[i+1])!==0);}
function hValue(t,v){return v.reduce((s,w,i)=>s.add(q(w).mul(typeH(t,i))),Z)}
// Dimension-five normalized Gegenbauer recurrence, including repeated point arguments.
function gegenbauer(l,t){ck(Number.isSafeInteger(l)&&l>=0&&l<=12,'pair harmonic degree');let a=constant(1);if(!l)return a;let b=t;for(let j=1;j<l;j++){let c=scale(sub(scale(mul(t,b),2*j+3),scale(a,j)),q(1).div(j+3));a=b;b=c;}return b;}
function typedPair(N,l,v,x){ck(v.length===8&&x.length===6,'pair factor shape');let h=x.map(t=>hValue(t,v)),c=q(v[0]),out=constant(0);let lift=(L)=>q(choose(N,new Set(L).size)).div(choose(4,new Set(L).size));
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  let w=c.mul(c).mul(lift([i,j]));
  for(let a=0;a<4;a++)if(a!==i){w=w.add(c.mul(h[edge(i,a)]).mul(lift([i,j,a])));for(let b=0;b<4;b++)if(b!==j)w=w.add(h[edge(i,a)].mul(h[edge(j,b)]).mul(lift([i,j,a,b])));}
  for(let b=0;b<4;b++)if(b!==j)w=w.add(c.mul(h[edge(j,b)]).mul(lift([i,j,b])));
  let P=gegenbauer(l,i===j?constant(1):variable(edge(i,j)));out=add(out,scale(P,w));
 }return out;
}
module.exports={pairCuts,hValue,gegenbauer,typedPair};
