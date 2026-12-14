'use strict';
// Independently authored exact fixed-cardinality residual checker.
// Common positive denominator for all residual polynomials; no floating arithmetic.
// Six edges are 12,13,14,23,24,34. Exponents <=20, packed in base 32.
// Verifies correction membership only; not kernel PSD, SOS, certificate completeness,
// source-to-residual binding, admission, or a kissing-number bound.
const pairs=[[0],[1],[2],[3],[4],[5]], triples=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]];
const pair3=[[0],[1],[2]];
const M=()=>new Map(), C=x=>x===0n?M():new Map([[0,BigInt(x)]]);
function add(...ps){const q=M();for(const p of ps)for(const [k,v] of p){const s=(q.get(k)||0n)+v;if(s===0n)q.delete(k);else q.set(k,s);}return q;}
function sc(p,a){a=BigInt(a);return a===0n?M():new Map([...p].map(([k,v])=>[k,v*a]));}
function mul(p,q){let r=M();for(const [k,v]of p)for(const [j,w]of q){let u=k+j,z=(r.get(u)||0n)+v*w;if(z===0n)r.delete(u);else r.set(u,z);}return r;}
function pow(p,n){let r=C(1n);for(let i=0;i<n;i++)r=mul(r,p);return r;}
function exp(k,i){return Math.floor(k/2**(5*i))%32;}
function emb(p,idx){const q=M();for(const [k,v]of p){let z=0;for(let i=0;i<idx.length;i++)z+=exp(k,i)*2**(5*idx[i]);if(q.has(z))throw Error('embedding not injective');q.set(z,v);}return q;}
function lift(p,idx){return add(...idx.map(I=>emb(p,I)));}
function eq(p,q){return add(p,sc(q,-1n)).size===0;}
function variable(i){return new Map([[2**(5*i),1n]]);}
function degree(k){let d=0;for(let i=0;i<6;i++)d+=exp(k,i);return d;}
function symmetric3(p){return [[0,2,1],[1,0,2]].every(I=>eq(p,emb(p,I)));}
function shape(p,n,d){for(const [k,v]of p){if(!Number.isSafeInteger(k)||k<0||k>=2**(5*n)||degree(k)>d||typeof v!=='bigint'||v===0n)return false;}return true;}
function verify(N,H,d=20,D=1n){
 if(!Number.isSafeInteger(N)||N<4||!Number.isSafeInteger(d)||d<0||d>20||typeof D!=='bigint'||D<=0n||!Array.isArray(H)||H.length!==4)return false;
 const [h1,h2,h3,h4]=H;if(!H.every((p,i)=>p instanceof Map&&shape(p,[0,1,3,6][i],d))||!symmetric3(h3))return false;
 const n=BigInt(N), a=n-1n,b=n-2n,c=n-3n;
 // Multiplication by the positive common denominator a*b*c*D.
 const lhs=add(sc(h4,a*b*c),sc(lift(h3,triples),a*b),sc(lift(h2,pairs),2n*a),sc(h1,24n));
 return lhs.size===0;
}
function recover(N,H,D=1n,d=20){
 if(!verify(N,H,d,D))throw Error('invalid residual correction');
 const [h1,h2,h3]=H,a=BigInt(N-1),b=BigInt(N-2),c=BigInt(N-3);
 return {den:a*b*c*D,g:[sc(h1,-b*c),sc(add(sc(h1,2n),sc(h2,a)),-c),sc(add(sc(h1,6n),sc(lift(h2,pair3),a),sc(h3,a*b)),-1n)]};
}
// Direct source-form forward map, independently checked against eliminated identity.
function forward(N,g){const [g1,g2,g3]=g,a=BigInt(N-1),b=BigInt(N-2),c=BigInt(N-3);
 return [sc(g1,-a),add(sc(g1,2n),sc(g2,-b)),add(lift(g2,pair3),sc(g3,-c)),lift(g3,triples)];}
function evalP(p,x){let s=0n;for(const[k,v]of p){let t=v;for(let i=0;i<x.length;i++)t*=BigInt(x[i])**BigInt(exp(k,i));s+=t;}return s;}
function rec(x,scale,n){if(n===0)return 1n;if(n===1)return x;let a=1n,b=x;for(let i=2;i<=n;i++){let c=2n*x*b-scale*a;a=b;b=c;}return b;}
function seq(p,scale,n){let q=[C(1n),p];for(let i=2;i<=n;i++)q.push(add(sc(mul(p,q[i-1]),2n),sc(q[i-2],-scale)));return q;}
function decode(obj){
 if(!obj||typeof obj!=='object'||!Array.isArray(obj.residuals)||obj.residuals.length!==4||typeof obj.den!=='string'||!/^[1-9][0-9]*$/.test(obj.den))throw Error('invalid residual document');
 const dims=[0,1,3,6],h=obj.residuals.map((terms,i)=>{
  if(!Array.isArray(terms))throw Error('invalid term list');let p=M();
  for(const t of terms){if(!t||!Array.isArray(t.powers)||t.powers.length!==dims[i]||!t.powers.every(x=>Number.isInteger(x)&&x>=0&&x<=20)||typeof t.num!=='string'||! /^-?[1-9][0-9]*$/.test(t.num))throw Error('invalid monomial');
   let k=t.powers.reduce((s,x,j)=>s+x*2**(5*j),0);if(p.has(k))throw Error('duplicate monomial');p.set(k,BigInt(t.num));}
  return p;});return {N:obj.N,D:BigInt(obj.den),d:obj.degree,h};
}
function checkDocument(doc,expectedN=43,expectedDegree=20){const x=decode(doc);if(x.N!==expectedN||x.d!==expectedDegree)return false;return verify(x.N,x.h,x.d,x.D);}
function selfTest(){
 const N=43,D=20,z=M(),x=variable(0),y=variable(1),t=variable(2);
 const e1=add(x,y,t),e2=add(mul(x,y),mul(x,t),mul(y,t)),e3=mul(mul(x,y),t);
 const T=seq(x,1n,D),U=seq(e1,9n,D),B=Array.from({length:11},(_,b)=>pow(e2,b)),E=Array.from({length:7},(_,c)=>pow(e3,c));
 let count={g1:0,g2:0,g3:0,eliminated:0,recovered:0,basisEval:0,mutations:0,abstractSubsets:0,physicalSubsets:0};let byDegree=Array(21).fill(0);
 function assert(h,msg){if(!h)throw Error(msg);}
 function trial(g,kind,n=N){
  const H=forward(n,g);assert(verify(n,H,D,7n),'valid source-form residual rejected');count[kind]++;count.eliminated++;
  const q=recover(n,H,7n,D),s=BigInt((n-1)*(n-2)*(n-3));assert(q.den===7n*s&&q.g.every((v,i)=>eq(v,sc(g[i],s))),'recovery mismatch');count.recovered++;
 }
 trial([C(1n),z,z],'g1');
 for(let j=0;j<=D;j++){trial([z,T[j],z],'g2');for(let u=-3;u<=3;u++){assert(evalP(T[j],[u])===rec(BigInt(u),1n,j),'pair Cheb evaluation');count.basisEval++;}}
 for(let a=0;a<=D;a++)for(let b=0;a+2*b<=D;b++)for(let c=0;a+2*b+3*c<=D;c++){
  const p=mul(mul(U[a],B[b]),E[c]);trial([z,z,p],'g3');byDegree[a+2*b+3*c]++;
  for(const q of [[-2,1,0],[1,2,-1],[-1,-1,-1],[2,0,2]]){let [u,v,w]=q.map(BigInt),s=u+v+w,f=u*v+u*w+v*w,g=u*v*w;assert(evalP(p,q)===rec(s,9n,a)*f**BigInt(b)*g**BigInt(c),'triple basis evaluation');count.basisEval++;}
 }
 const g=[C(7n),add(C(5n),sc(T[5],-3n)),add(sc(U[3],7n),sc(e2,-9n),E[2])],H=forward(N,g);
 for(const n of [4,5,11,40,42,44]){assert(verify(n,forward(n,g),D,11n),'other N valid');assert(!verify(n,H,D,11n),'wrong N accepted');count.mutations++;}
 for(let i=0;i<4;i++){let K=H.slice();K[i]=add(K[i],C(1n));assert(!verify(N,K),'residual corruption accepted');count.mutations++;}
 let K=H.slice();K[2]=add(K[2],variable(0));assert(!verify(N,K),'asymmetric h3 accepted');count.mutations++;
 K=H.slice();K[3]=add(K[3],C(-1n));assert(!verify(N,K),'wrong h4 accepted');count.mutations++;
 assert(!verify(N,H,D,0n)&&!verify(N,H,D,-1n),'nonpositive denominator accepted');count.mutations+=2;
 assert(!verify(N,H,1,7n),'overdegree accepted');count.mutations++;
 const doc={N:43,degree:20,den:"7",residuals:H.map((p,i)=>[...p].map(([k,v])=>({powers:Array.from({length:[0,1,3,6][i]},(_,j)=>exp(k,j)),num:String(v)})))};
 assert(checkDocument(doc),'valid encoding rejected');assert(!checkDocument({...doc,N:42}),'wrong expected N accepted');count.mutations++;
 try{checkDocument({...doc,residuals:doc.residuals.map((a,i)=>i===0?[...a,...a]:a)});throw Error('duplicate accepted');}catch(e){assert(e.message==='duplicate monomial','wrong duplicate failure');count.mutations++;}
 // Independent combinatorial direct sum over arbitrary labeled finite sets.
 // No claim that the 43-point abstract labels are physically realizable.
 function direct(n,edge,key){
  const a=BigInt(n-1),b=BigInt(n-2),c=BigInt(n-3),g1=7n;
  const G2=(i,j)=>{let u=edge(i,j);return 5n-3n*u+u*u;};
  const G3=(i,j,k)=>{let u=edge(i,j),v=edge(i,k),w=edge(j,k);return (u+v+w)**3n-9n*(u*v+u*w+v*w)+(u*v*w)**2n;};
  let s=-a*g1*BigInt(n),counts=[n,0,0,0];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){s+=2n*g1-b*G2(i,j);counts[1]++;
   for(let k=j+1;k<n;k++){s+=G2(i,j)+G2(i,k)+G2(j,k)-c*G3(i,j,k);counts[2]++;
    for(let l=k+1;l<n;l++){s+=G3(i,j,k)+G3(i,j,l)+G3(i,k,l)+G3(j,k,l);counts[3]++;}}}
  assert(s===0n,'direct subset cancellation failed');count[key]=counts.reduce((u,v)=>u+v,0);return counts;
 }
 const abstract=direct(43,(i,j)=>BigInt(((i+3)*(j+7)+i*j)%7-3),'abstractSubsets');
 let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;roots.push(v);}
 const dot=(i,j)=>BigInt(roots[i].reduce((s,v,k)=>s+v*roots[j][k],0));let rootPairs=0;
 for(let i=0;i<40;i++)for(let j=i+1;j<40;j++){assert(dot(i,j)<=1n,'D5 pair invalid');rootPairs++;}
 const physical=direct(40,dot,'physicalSubsets'); // dot numerators; arbitrary functions allowed.
 return {count,byDegree,abstract,physical,rootPairs,scope:'exact correction membership only; no actual Tomar certificate or solver replay'};
}
module.exports={verify,recover,forward,checkDocument,selfTest};
if(typeof require==='function'&&typeof module!=='undefined'&&require.main===module){
 const fs=require('fs'); if(process.argv[2]==='--self-test')console.log(JSON.stringify(selfTest(),null,2));
 else {if(process.argv.length!==3)throw Error('usage: node fixedn.js --self-test OR residuals.json');let ok=checkDocument(JSON.parse(fs.readFileSync(process.argv[2],'utf8')));console.log(JSON.stringify({correctionMembership:ok,scope:'not full certificate'}));if(!ok)process.exitCode=1;}
}
