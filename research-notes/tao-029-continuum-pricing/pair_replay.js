'use strict';
const A=require('./pricing.js'),H=require('./pair_harmonic.js'),B=require('./adapter.js');
const {q,Z,O,edges,choose,typeH,value,ck}=A;
let X=[[1,0,0,0,0],['-112/113','15/113',0,0,0]];
for(let j=1;j<5;j++)for(let s of [-1,1])if(j!==4||s===1)X.push(Array.from({length:5},(_,i)=>i===j?s:0));
let N=X.length,G=X.map(a=>X.map(b=>a.reduce((s,x,i)=>s.add(q(x).mul(b[i])),Z)));
ck(G.every((r,i)=>r.every((v,j)=>i===j?v.cmp(1)===0:v.cmp('1/2')<=0)),'invalid code');
let vs=[[1,1,1,1,1,1,1,1],[2,0,0,0,0,'-1/3',0,'1/2'],[0,0,0,0,0,1,0,-1]];
let out=[],cache=new Map(),sumChecks=0;
function P(l,t){let a=O;if(!l)return a;let b=t;for(let j=1;j<l;j++){let c=t.mul(b).mul(2*j+3).sub(a.mul(j)).div(j+3);a=b;b=c;}return b}
for(let l=0;l<=6;l++)for(let v of vs){let g=G.map((r,i)=>q(v[0]).add(r.reduce((s,t,j)=>j===i?s:s.add(v.reduce((a,w,k)=>a.add(q(w).mul(typeH(t,k))),Z)),Z))),full=Z,sum=Z;
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)full=full.add(g[i].mul(g[j]).mul(P(l,G[i][j])));
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++){let S=[a,b,c,d],r=edges.map(([i,j])=>G[S[i]][S[j]]),f={kind:'pair',l,types:v,weight:1},p=B.polynomial(N,r,[f],null,cache);sum=sum.add(value(p,r));sumChecks++;}
 sum=sum.div(choose(N,4));ck(sum.cmp(full)===0&&full.cmp(0)>=0,'pair lift');out.push({l,types:v,full:String(full)});
}
let D=20000,ibox=Array(6).fill([0,0]),f={kind:'pair',l:2,types:vs[1],weight:1},p=B.polynomial(43,Array(6).fill(Z),[f],null,new Map()),u=B.priceCell(43,D,ibox,[f],[],null,null,1);ck(u.upper===String(value(p,Array(6).fill(Z))),'adapter pair singleton');
console.log(JSON.stringify({N,quartets:Number(choose(N,4)),sumChecks,fullEqualities:out,cache:cache.size,adapterSingleton:u},null,2));
