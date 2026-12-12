'use strict';
const {compileCell,point,cap,rows}=require('./cell_compiler.js');
const {compileWeightedCell,weightedPoint}=require('./weighted_compiler.js');
function ok(x,s){if(!x)throw Error(s)}

function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let z=a%b;a=b;b=z}return a}

function ratio(a,b){let g=gcd(a,b);return [String(a/g),String(b/g)]}

function massReplay(W){
 let output=[],controls=0;
 for(let [name,w] of W){
  let D=20000*w.den,A=w.support.map(x=>[x.slice(0,6).map(t=>20000*t),BigInt(x[6])]),den=BigInt(w.weights_den);
  ok(A.reduce((s,a)=>s+a[1],0n)===den,"normalization");
  let ts=[...new Set(A.flatMap(a=>a[0]))].sort((a,b)=>a-b),R=rows(D,ts),groups=R.map(row=>[{row,weight:1}]);
  for(let i=0;i<R.length;i++){let r=R[i];if(r.form==="F")groups.push([{row:r,weight:1},{row:R[i+1],weight:1}]);if(r.kind==="robust"&&r.c[0]===2)groups.push(R.slice(i,i+4).map(row=>({row,weight:1})))}
  let global=new Map(),results=[];
  const evalBox=(box,I)=>I.length===1?BigInt(compileCell(w.N,D,box,I[0].row).upper):compileWeightedCell(w.N,D,box,I).upper;
  for(let width of [D/10000,D/1000,D/100]){
   let best=null,neg=0,checks=0,all=0;
   for(let I of groups){let vals=A.map(([x])=>evalBox(x.map(t=>[Math.max(-D,t-width),Math.min(D/2,t+width)]),I)),gap=vals.reduce((s,v,i)=>s+v*A[i][1],0n);checks+=vals.length;
    if(gap>=0n)continue;neg++;
    let key=JSON.stringify(I),U0=global.get(key);if(U0===undefined){U0=evalBox(Array.from({length:6},()=>[-D,D/2]),I);global.set(key,U0)}
    ok(vals.every(v=>v<=U0),"global bound dominates cell bound");
    let umin=vals.reduce((a,b)=>a<b?a:b),umax=U0,range=umax-umin;
    if(range===0n){ok(U0<0n,"constant negative global cut");throw Error("global contradiction requires special review")}
    let numerator=-gap,denom=range*den;
    if(best===null||numerator*best.denom>best.numerator*denom){best={numerator,denom,range,gap,U0,umin,I,vals};}
   }
   ok(best,"positive robust mass radius");
   // Integer perturbation control: move mass from a minimum-coefficient cell to leakage.
   let i=best.vals.findIndex(v=>v===best.umin),move=(-best.gap-1n)/best.range;
   if(move>A[i][1])move=A[i][1];
   let pert=best.gap+move*best.range;ok(pert<0n,"TV control");controls++;
   let [n,d]=ratio(best.numerator,best.denom);
   results.push({radius:width+"/"+D,negativeGroups:neg,totalGroups:groups.length,checks,tv:[n,d],tvApprox:Number(n)/Number(d),gap:String(best.gap),globalUpper:String(best.U0),minimumCell:String(best.umin),range:String(best.range),rowGroup:best.I,control:{transferNumerator:String(move),upperAfterTransfer:String(pert)}})
  }output.push({name,weightDen:String(den),atoms:A.length,results})
 }
 let bad=0;for(let weight of [-1,1.5,Number.MAX_SAFE_INTEGER+1,"0.5"]){try{let row={kind:"union",form:"F",a:-20000,b:10000,l:8000,h:10000};compileWeightedCell(43,20000,Array(6).fill([0,0]),[{row,weight}])}catch{bad++}}ok(bad===4,"exact multiplier controls");
 return {witnesses:output,controls,invalidWeightControls:bad}
}
module.exports={massReplay};
if(require.main===module){let fs=require('fs');const W=process.argv.slice(2).map(f=>[require('path').basename(f).replace('_WITNESS.json',''),JSON.parse(fs.readFileSync(f,'utf8'))]);console.log(JSON.stringify(massReplay(W),null,2));}
