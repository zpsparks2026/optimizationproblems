'use strict';
const A=require('./pricing.js'),B=require('./adapter.js');
const W=require(process.env.TAO29_WEIGHTED_COMPILER || '../GPT_CELL_CUT_COMPILER_20261211/weighted_compiler.js');
const {q,Z,edges,choose,typeH,value,ck}=A;
const D=20000,N=10;
const X=[[1,1,0,0,0],[1,0,1,0,0],[1,0,0,1,0],[1,0,0,0,1],[-1,-1,0,0,0],[-1,0,-1,0,0],[0,1,1,0,0],[0,1,0,1,0],[0,0,1,1,0],[0,0,0,1,1]];
const G=X.map(a=>X.map(b=>a.reduce((s,x,i)=>s+x*b[i],0)*D/2));
ck(G.every((r,i)=>r.every((v,j)=>i===j?v===D:v<=D/2)),'invalid D5 subset');
const factors=[{k:0,vec:[1,'-1/3'],type:0,weight:1},{k:1,vec:[1,2],type:7,weight:2}];
const items=[{row:{kind:'robust',a:8000,b:10000,l:10000,h:10000,c:[2,1,1]},weight:3},{row:{kind:'union',a:-10000,b:10000,l:8000,h:10000,form:'G'},weight:2}];
const beta=[2,-1,3,-1,'1/7','-1/5','1/3'];
// Derive graph profile directly from actual code, without the lifted formula.
let es=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(G[i][j]<=-17248)es.push([i,j]);
let K=es.length,H=es.filter(([i,j])=>G[i][j]<=-17400).length,deg=Array(N).fill(0);for(let [i,j]of es){deg[i]++;deg[j]++;}
ck(deg.every(x=>x<=1),'positive control must be matching');
const prof=[K,H,0,0,K*K,K*H,H*H];
const min=prof.reduce((s,x,i)=>s.add(q(x).mul(beta[i])),Z);
function f(u,v){return v.reduce((s,c,i)=>s.add(q(c).mul(u.mul(2).pow(i))),Z)}
let full=Z;
for(let r of factors)for(let x=0;x<N;x++){let g=q(+(r.type===0));for(let p=0;p<N;p++)if(p!==x)g=g.add(typeH(q(G[x][p]).div(D),r.type));for(let y=0;y<N;y++)for(let z=0;z<N;z++){let u=q(G[x][y]).div(D),v=q(G[x][z]).div(D),t=q(G[y][z]).div(D);full=full.add(g.mul(f(u,r.vec)).mul(f(v,r.vec)).mul(r.k===0?1:t.sub(u.mul(v))).mul(r.weight));}}
let cache=new Map(),n=0,priced=0,pruned=0,boxChecks=0,offgridChecks=0,exactCut=0,exactP=Z,exactC=Z,exactG=Array(7).fill(Z),strictGain=0;
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++){
 let S=[a,b,c,d],x=edges.map(([i,j])=>G[S[i]][S[j]]),r=x.map(t=>q(t).div(D)),P=B.polynomial(N,r,factors,beta,cache),v=value(P,r),C=W.weightedPoint(N,D,x,items),exact=v.add(C);exactP=exactP.add(v);exactC=exactC.add(C);B.graphLift(N,r).forEach((g,i)=>exactG[i]=exactG[i].add(g));
 let box=x.map(t=>[t,t]),U=B.priceCell(N,D,box,factors,items,beta,[prof],4096,cache);ck(U.pruned===0&&q(U.upper).cmp(exact)===0,'mixed singleton exactness');n++;exactCut++;
 if(n%30===1){let b=x.map(t=>[Math.max(-D,t-20),Math.min(D/2,t+20)]),u=B.priceCell(N,D,b,factors,items,beta,[prof],4096,cache);ck(u.upper!==null&&q(u.upper).cmp(exact)>=0,'mixed box center');priced+=u.priced;pruned+=u.pruned;boxChecks++;
 for(let j=0;j<6;j++){let z=b.map(([a,b],i)=>a+Math.floor((b-a)*((i+j)%6)/5)),s=z.map(t=>q(t).div(D)),w=value(B.polynomial(N,s,factors,beta,cache),s).add(W.weightedPoint(N,D,z,items));
 // These deterministic perturbations may be non-PSD. Only require domination when no exact minor test rejects the point.
 if(!A.prunePSD(s.map(t=>[t,t]))){ck(q(u.upper).cmp(w)>=0,'mixed offgrid upper');offgridChecks++;}
 }
 }
}
let Q=choose(N,4);exactG=exactG.map(t=>t.div(Q));ck(exactG.every((t,i)=>t.cmp(prof[i])===0),'graph profile lift');ck(exactP.div(Q).cmp(full.add(min))===0,'full BV+profile lift');ck(full.cmp(0)>=0&&exactC.cmp(0)>=0,'necessary row positivity');
// Independent graph-only control with nonzero wedges and paths; not a feasible Gram matrix.
let H0=Array.from({length:N},()=>Array(N).fill(0));for(let [i,j] of [[0,1],[1,2],[2,3],[4,5],[5,6],[7,8]])H0[i][j]=H0[j][i]=(i===7?-18000:-17300);
let gp=Array(7).fill(Z);for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++){let S=[a,b,c,d],r=edges.map(([i,j])=>q(H0[S[i]][S[j]]).div(D));B.graphLift(N,r).forEach((v,i)=>gp[i]=gp[i].add(v));}gp=gp.map(t=>t.div(Q));ck(gp.every((v,i)=>v.cmp([6,1,3,1,36,6,1][i])===0),'nonzero path graph lift');
let z=Array(6).fill(q(0)),p1=B.polynomial(N,z,[{k:0,vec:[1],type:0,weight:1}],null,cache),p2=B.polynomial(N,z,[{k:0,vec:[1],type:0,weight:2}],null,cache);ck(value(p2,z).cmp(value(p1,z).mul(2))===0&&value(p1,z).cmp(0)>0,'cache dual isolation');
let budget=B.priceCell(43,D,Array(6).fill([-D,D/2]),factors,items,beta,A.profiles43(),1);ck(budget.status==='UNRESOLVED_STATE_BUDGET','partial cover must fail closed');
let bad=false;try{B.priceCell(N,D,Array(6).fill([0,0]),[{...factors[0],weight:-1}],items)}catch(e){bad=true}ck(bad,'negative PSD weight control');
console.log(JSON.stringify({N,quartets:n,mixedSingletonExact:exactCut,graphProfile:prof,graphLift:exactG.map(String),nonzeroPathGraphLift:gp.map(String),cacheIsolation:true,fullBV:String(full),fullWeightedCutSum:String(exactC),profileBeta:String(min),mixedMean:String(exactP.add(exactC).div(Q)),boxes:boxChecks,substatesPriced:priced,substatesPruned:pruned,PSDOffgridChecks:offgridChecks,negativePSDWeightRejected:bad,wholeDomainBudgetControl:budget,cache:cache.size},null,2));
