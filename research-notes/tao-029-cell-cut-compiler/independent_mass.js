'use strict';
function assert(a,m){if(!a)throw Error(m)}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){let r=a%b;a=b;b=r}return a}
function R(n,d=1n){n=BigInt(n);d=BigInt(d);assert(d!==0n,"zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>R(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],sq=a=>mul(a,a),cube=a=>mul(a,sq(a));
function A3(s){
 if(cmp(s,R(-1))<0n)return 1;if(cmp(s,R(-1,2))<0n)return 2;if(cmp(s,R(-1,3))<0n)return 3;if(cmp(s,R(0))<0n)return 4;
 if(cmp(s,R(1,3))>=0n){assert(cmp(s,R(2,5))<0n,"A3 domain");return 9;}
 if(cmp(sq(add(mul(R(7),s),R(1))),R(8))>=0n)return 8;
 if(cmp(add(sub(sub(mul(R(3),cube(s)),mul(R(9),sq(s))),mul(R(3),s)),R(1)),R(0))<=0n)return 7;
 return 6
}
function one(q){let c=cmp(q,R(1));return c>0n?0:c===0n?1:A3(div(sub(R(1,2),q),sub(R(1),q)))}
function cap(t,D,l,h,kind){
 if(t===-D)return 0;let T=R(t,D),L=R(l,D),H=R(h,D),X=div(sq(add(L,H)),mul(R(2),add(R(1),T))),Y=div(sq(sub(H,L)),mul(R(2),sub(R(1),T))),q=add(X,Y),m=one(q);
 if(kind==="oriented"||m===0||cmp(q,R(1))===0n)return m;
 let sym=one(div(mul(R(2),sq(L)),add(R(1),T))),sc=div(add(sub(R(1,2),X),Y),sub(R(1),q)),M=Math.min(sym,2*m,A3(sc));
 for(let k=M;k>=0;k--)if(cmp(mul(R(2),add(mul(R(k*k),X),mul(R(k%2),Y))),R(k*(k+1)))<=0n)return k;
 throw Error("unreachable")
}
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
function rowFromStates(S,N,r){
 let table=Array.from({length:4},()=>Array(4));pairs.forEach(([a,b],i)=>table[a][b]=table[b][a]=S[i]);
 let v=0;
 for(let [a,b] of pairs){let M=table[a][b][0];if(M===null)continue;let [c,d]=[0,1,2,3].filter(i=>i!==a&&i!==b);
 let I=z=>{let p=table[a][z][1],q=table[b][z][1];return +(p>=1&&q>=1&&(p===2||q===2))};let A=I(c),B=I(d);
 v+=r.form==="F"?2*M-(N-2)*(A+B):(M-1)*(A+B)-2*(N-3)*A*B
 }return v
}
function independent(W,obs){
 let monotone=0;for(let l=40;l<=50;l++)for(let h=l;h<=50;h++)for(let kind of ["oriented","union"]){let prev=0;for(let t=-100;t<=50;t++){let c=cap(t,100,l,h,kind);assert(c>=prev,"cap order");prev=c;monotone++}}
 let reports=[],globalStates=0,cellChecks=0;
 for(let [name,w] of W){
  let O=obs.witnesses.find(z=>z.name===name),D=20000*w.den,N=w.N,den=BigInt(w.weights_den);
  for(let rec of O.results){
   assert(rec.rowGroup.length===1&&rec.rowGroup[0].row.kind==="union","single winning union row");let r=rec.rowGroup[0].row,width=Number(rec.radius.split("/")[0]),C=cap(r.b,D,r.l,r.h,"union");
   // For these particular winning cells, no predicate crosses a boundary.
   let vals=w.support.map(x=>{let S=x.slice(0,6).map(v=>{let t=v*20000,a=Math.max(-D,t-width),b=Math.min(D/2,t+width);
    const inBin=a>=r.a&&b<=r.b,outBin=b<r.a||a>r.b;assert(inBin||outBin,"anchor predicate crossed");
    const type=z=>z>=r.h?2:z>=r.l?1:0;assert(type(a)===type(b),"neighbor predicate crossed");
    return [inBin?cap(b,D,r.l,r.h,"union"):null,type(a)]});
    cellChecks++;return rowFromStates(S,N,r)});
   let gap=vals.reduce((s,v,i)=>s+BigInt(v)*BigInt(w.support[i][6]),0n),mn=Math.min(...vals);
   // All winning anchor bins are strictly negative and disjoint from positive thresholds.
   assert(r.b<r.l,"global categorical assumption");
   let L=[[null,0],[C,0],[null,1],[null,2]],S=Array(6),global=-Infinity;
   function go(j){if(j===6){global=Math.max(global,rowFromStates(S,N,r));globalStates++;return}for(let s of L){S[j]=s;go(j+1)}}go(0);
   assert(String(gap)===rec.gap&&String(mn)===rec.minimumCell&&String(global)===rec.globalUpper,"independent scalar mismatch");
   let tv=R(-gap,BigInt(global-mn)*den);assert(tv.map(String).join()===rec.tv.join(),"TV mismatch");
   reports.push({name,radius:rec.radius,gap:String(gap),minimumCell:mn,globalUpper:global,tv:tv.map(String)})
  }
 }
 return {monotone,cellChecks,globalStates,verified:reports};
}
if(require.main===module){const fs=require('fs'),path=require('path'),obs=JSON.parse(fs.readFileSync(path.join(__dirname,'mass_observed.json'),'utf8')),W=process.argv.slice(2).map(f=>[path.basename(f).replace('_WITNESS.json',''),JSON.parse(fs.readFileSync(f,'utf8'))]);console.log(JSON.stringify(independent(W,obs),null,2));}
