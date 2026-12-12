'use strict';
const {compileCell,point,cap,rows,configurations}=require('./cell_compiler.js');
const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const E=[[1,3,2,4,5],[0,3,2,5,4],[0,4,1,5,3],[0,1,4,5,2],[0,2,3,5,1],[1,2,3,4,0]];
function ok(x,s){if(!x)throw Error(s)}

function sharedStates(lo,hi,D,items){
 const xs=[...new Set([lo,hi,...items.flatMap(({row:r})=>[r.a,r.b,r.l,r.h]).filter(x=>lo<=x&&x<=hi)])].sort((a,b)=>a-b),L=new Map();
 function add(mid,right){
  const s=items.map(({row:r})=>{const A=+(mid>=2*r.l),B=+(mid>=2*r.h),T=+(mid>=2*r.a&&mid<=2*r.b);return [A,B,T,T&&r.kind!=="robust"?cap(right,D,r.l,r.h,r.kind):0]});
  const key=s.map(a=>a.slice(0,3).join("")).join("|");const old=L.get(key);if(old){for(let i=0;i<s.length;i++)old[i][3]=Math.max(old[i][3],s[i][3]);}else L.set(key,s)
 }
 for(let i=0;i<xs.length;i++){add(2*xs[i],xs[i]);if(i+1<xs.length)add(xs[i]+xs[i+1],xs[i+1])}
 return [...L.values()]
}

function f(N,M,A,B,r){return r.form==="F"?2*M-(N-2)*(A+B):(M-1)*(A+B)-2*(N-3)*A*B}

function term(N,S,e,j,r){
 let T=S[e][j];if(!T[2])return 0;
 let [a,b,c,d,z]=E[e].map(i=>S[i][j]);
 if(r.kind==="robust"){let A=a[1]*b[1],B=c[1]*d[1],[u,v,w]=r.c;return v*(A+B)+(N-3)*(w-u*z[1])*A*B}
 if(r.kind==="oriented")return f(N,T[3],a[0]*b[1],c[0]*d[1],r)+f(N,T[3],a[1]*b[0],c[1]*d[0],r);
 return f(N,T[3],a[0]*b[0]*(a[1]||b[1]),c[0]*d[0]*(c[1]||d[1]),r)
}

function compileWeightedCell(N,D,box,items,maxStates=200000){
 ok(Number.isSafeInteger(maxStates)&&maxStates>=1,"budget");
 let I=items.map(x=>{ok(typeof x.weight==="bigint"||(typeof x.weight==="number"&&Number.isSafeInteger(x.weight))||(typeof x.weight==="string"&&/^-?[0-9]+$/.test(x.weight)),"exact integer multiplier required");return {row:x.row,weight:BigInt(x.weight)}});ok(I.every(x=>x.weight>=0n),"negative cut multiplier");
 I=I.filter(x=>x.weight>0n);ok(I.length>0,"empty dual");
 let separate=I.reduce((s,x)=>s+x.weight*BigInt(compileCell(N,D,box,x.row).upper),0n);
 let L=box.map(([a,b])=>sharedStates(a,b,D,I)), total=L.reduce((s,x)=>s*BigInt(x.length),1n);
 if(total>BigInt(maxStates))return {upper:separate,separate,mode:"safe-rowwise-fallback",states:String(total)};
 let S=Array(6),best=null;
 function rec(k){
  if(k===6){let val=0n;for(let j=0;j<I.length;j++){let v=0;for(let e=0;e<6;e++)v+=term(N,S,e,j,I[j].row);val+=I[j].weight*BigInt(v)}if(best===null||val>best)best=val;return}
  for(let v of L[k]){S[k]=v;rec(k+1)}
 }
 rec(0);ok(best!==null&&best<=separate,"weighted domination");return {upper:best,separate,mode:"joint",states:String(total)}
}

function weightedPoint(N,D,x,I){return I.reduce((s,y)=>s+BigInt(y.weight)*BigInt(point(N,D,x,y.row)),0n)}

function testWeighted(W){
 let D=20000,R=rows(D,[-D,-D/2,0,D/2]),seed=6729;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 let stress=0,improved=0,maxGain=0n,ex=null,exact=0,fall=0;
 for(let i=0;i<600;i++){
  let I=Array.from({length:2+rnd(4)},()=>({row:R[rnd(R.length)],weight:1+rnd(9)}));
  let box=P.map(()=>{let x=-D+rnd(3*D/2+1),w=rnd(9000);return [Math.max(-D,x-w),Math.min(D/2,x+w)]});
  let q=compileWeightedCell(43,D,box,I,100000);
  let fallback=compileWeightedCell(43,D,box,I,1);ok(fallback.upper>=q.upper,"fallback sound");if(fallback.mode!=="joint")fall++;
  if(q.upper<q.separate){improved++;let gap=q.separate-q.upper;if(gap>maxGain){maxGain=gap;ex={box,items:I,upper:String(q.upper),separate:String(q.separate),states:q.states}}}
  for(let k=0;k<12;k++){let x=box.map(([a,b])=>a+rnd(b-a+1));let v=weightedPoint(43,D,x,I);ok(v<=q.upper,"weighted stress");stress++;if(k===0){ok(compileWeightedCell(43,D,x.map(t=>[t,t]),I).upper===v,"weighted point");exact++}}
 }
 ok(improved>0,"no useful improvement");
 let negative=false;try{compileWeightedCell(43,D,Array(6).fill([0,0]),[{row:R[0],weight:-1}])}catch{negative=true}ok(negative,"negative weight control");
 let D5=0,atoms=configurations(D);
 for(let j=0;j<12;j++){
  let I=Array.from({length:3},()=>({row:R[rnd(R.length)],weight:1+rnd(5)}));let v=0n,u=0n;for(let [x,n] of atoms){let p=weightedPoint(40,D,x,I),b=x.map(t=>[Math.max(-D,t-2),Math.min(D/2,t+2)]),q=compileWeightedCell(40,D,b,I);ok(q.upper>=p,"D5 weighted");v+=p*BigInt(n);u+=q.upper*BigInt(n);D5++}ok(u>=v&&v>=0n,"D5 count")
 }
 let historical=[];
 for(let [name,w] of W){
  let D=20000*w.den,a=w.support.map(x=>[x.slice(0,6).map(t=>20000*t),BigInt(x[6])]),ts=[...new Set(a.flatMap(x=>x[0]))].sort((a,b)=>a-b),R=rows(D,ts),stats=[];
  // Adjacent F/G rows in each bin, plus robust groups of four. These are
  // predeclared integer multiplier tests, not optimized duals.
  let groups=[];for(let i=0;i<R.length;i++){let r=R[i];if(r.form==="F")groups.push([{row:r,weight:1},{row:R[i+1],weight:1}]);if(r.kind==="robust"&&r.c[0]===2)groups.push(R.slice(i,i+4).map(row=>({row,weight:1})))}
  for(let width of [D/10000,D/1000,D/100]){
   let jointNeg=0,separateNeg=0,improvements=0,newRejections=0,worst=null,maxGain=0n,count=0;
   for(let I of groups){let u=0n,s=0n,v=0n;for(let [x,n] of a){let box=x.map(t=>[Math.max(-D,t-width),Math.min(D/2,t+width)]),q=compileWeightedCell(w.N,D,box,I);let p=weightedPoint(w.N,D,x,I);ok(q.upper>=p&&q.separate>=q.upper,"history weighted");u+=q.upper*n;s+=q.separate*n;v+=p*n;count++}ok(u>=v&&s>=u,"history total");if(u<0n)jointNeg++;if(s<0n)separateNeg++;if(u<s)improvements++;if(u<0n&&s>=0n)newRejections++;if(worst===null||u<worst)worst=u;if(s-u>maxGain)maxGain=s-u;}
   stats.push({radius:width+"/"+D,groups:groups.length,jointNeg,separateNeg,newRejections,improvements,maxGain:String(maxGain),worst:String(worst),checks:count})
  }historical.push({name,stats});
 }
 return {stress,exact,improved,maxGain:String(maxGain),example:ex,fallbackChecks:600,fallbackTriggered:fall,negativeWeightRejected:negative,D5,history:historical}
}
module.exports={compileWeightedCell,weightedPoint};
if(require.main===module){const fs=require('fs');const W=process.argv.slice(2).map(f=>[require('path').basename(f).replace('_WITNESS.json',''),JSON.parse(fs.readFileSync(f,'utf8'))]);console.log(JSON.stringify(testWeighted(W),null,2));}
