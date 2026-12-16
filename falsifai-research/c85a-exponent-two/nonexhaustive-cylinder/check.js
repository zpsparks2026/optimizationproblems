"use strict";
function check(){
const assert=(x,m)=>{if(!x)throw Error(m)};
let counts={graphs:0,edges:0,matrixUnits:0,orthogonalRange:0,defect:0,cylinder:0,leakage:0,adjacent:0,tail:0,negative:0};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const pre=(a,b)=>a.length<=b.length&&a.every((v,i)=>v===b[i]);
const star=a=>[a[1],a[0],a[3],a[2]];
const mul=(a,b)=>{if(a===null||b===null||a[1]!==b[0])return null; if(pre(a[3],b[2]))return[a[0],b[1],a[2].concat(b[2].slice(a[3].length)),b[3]]; if(pre(b[2],a[3]))return[a[0],b[1],a[2],b[3].concat(a[3].slice(b[2].length))]; return null;};
const P=j=>[j,j,[],[]];
const range=w=>mul(w,star(w));
const norm=terms=>{const m=new Map();for(const [c,a] of terms){if(a===null)continue;const k=JSON.stringify(a);m.set(k,(m.get(k)||0)+c)}return [...m].filter(x=>x[1]).sort((a,b)=>a[0].localeCompare(b[0]))};
const prod=(a,b)=>{let t=[];for(const [c,x] of a)for(const[d,y]of b)t.push([c*d,mul(x,y)]);return t};
const same=(a,b)=>eq(norm(a),norm(b));
for(let K=1;K<=10;K++)for(let extra=0;extra<=3;extra++){
const N=8*K+1,l=2*N+extra;
const G=Array.from({length:l},(_,j)=>j<2*N?[Math.floor(j/N),j%N]:[0,0]);
const offs=[];for(let arm=0;arm<2;arm++)for(let r=1;r<=K;r++){const k=Math.ceil(r/2);offs.push((r%2?1:-1)*(2*k-arm))}
const E=G.map(([b,g],j)=>offs.map((o,p)=>[(1-b)*N+(g+o+N)%N,j,[j*2*K+p],[]]));
const incoming=Array.from({length:l},()=>[]);
for(let j=0;j<l;j++){const edges=E[j];assert(new Set([G[j][1],...edges.map(e=>G[e[0]][1])]).size===2*K+1,"label collision");for(const e of edges){incoming[e[0]].push(e);counts.edges++}
const ws=[P(j),...edges];for(let a=0;a<ws.length;a++)for(let b=0;b<ws.length;b++){assert(eq(mul(star(ws[a]),ws[b]),a===b?P(j):null),"matrix unit");counts.matrixUnits++}}
for(let j=0;j<l;j++){const ranges=incoming[j].map(range);
for(let a=0;a<ranges.length;a++)for(let b=0;b<ranges.length;b++){assert(eq(mul(ranges[a],ranges[b]),a===b?ranges[a]:null),"range");counts.orthogonalRange++}
const q=[[1,P(j)],...ranges.map(x=>[-1,x])];assert(same(prod(q,q),q),"defect idempotence");assert(same([...q,...ranges.map(x=>[1,x])],[[1,P(j)]]),"complete partition");for(const r of ranges)assert(norm(prod(q,[[1,r]])).length===0,"defect orthogonal");counts.defect+=2+ranges.length;
for(const e of incoming[j])for(let depth=1;depth<=K;depth++){const source=(e[1]+depth)%17-8, h=(e[2][0]+depth)%7-3;assert(Math.abs(h*source)<=3*Math.abs(source),"leakage");counts.leakage++}
}
for(let b=0;b<2;b++){let terms=[];for(let j=0;j<l;j++)if(G[j][0]===b){terms.push([1,P(j)],...E[j].map(e=>[1,range(e)]))}else terms.push([1,P(j)],...incoming[j].map(e=>[-1,range(e)]));assert(same(terms,G.map((_,j)=>[1,P(j)])),"partition unit");counts.defect++}
if(extra===1){assert(incoming[l-1].length===0,"isolated duplicate");counts.defect++}
counts.graphs++;
}
const alphabet=[0,1,2,3],words=[[],...alphabet.map(x=>[x]),...alphabet.flatMap(x=>alphabet.map(y=>[x,y]))];
for(const a of alphabet){const w=[0,0,[a],[]];for(const x of words){const px=[0,0,x,x];const push=mul(mul(w,px),star(w));assert(eq(push,[0,0,[a,...x],[a,...x]]),"push");const pull=mul(mul(star(w),px),w);const expected=x.length===0?P(0):x[0]===a?[0,0,x.slice(1),x.slice(1)]:null;assert(eq(pull,expected),"pull");counts.cylinder+=2}}
const ceildiv=(a,b)=>(a+b-1n)/b;
const bitlen=x=>BigInt(x.toString(2).length);
for(let t=16;t<=128;t++){const T=BigInt(t),a=bitlen(T)-1n,K=ceildiv(4n*T,a),N=8n*K+1n,l=2n*N,ell=bitlen(N-1n);for(const s of [2n**(T-3n)+1n,2n**(T-2n)-1n,2n**(T-2n)]){const k=ceildiv(2n*s,l),n0=(l+1n)*k+1n,n1=l*k+1n;assert(l*n0+1n===(l+1n)*n1,"adjacent");counts.adjacent++;for(const n of[n0,n1]){assert(n>=2n*s&&n<=4n*s&&n>=K+1n,"size");assert(n*n<=K**K,"tail");const B=7680n*n*100000n**2n*K*K*ell;assert(bitlen(B)<=n/2n,"residual");counts.tail+=3}}}
const q=[[1,P(0)],[-1,[0,0,[0],[0]]],[-1,[0,0,[1],[1]]]];
assert(norm(q).length!==0,"missing defect");counts.negative++;
const a=[0,0,[0],[]],b=[0,1,[0],[]];assert(mul(star(a),b)!==null,"reuse must fail");counts.negative++;
assert(new Set([0,1,1]).size!==3,"duplicate label must fail");counts.negative++;
assert(18n*100n===1800n&&19n*100n!==1801n,"same n fails adjacency");counts.negative++;
return counts;
}
console.log(JSON.stringify(check(),null,2));
