'use strict';
// Exhaustive independent small-dimensional regression of the GL block bijection.
// Not a test of the source's probability table, nor a native receipt.
const assert = require('node:assert/strict');
const crypto = require('node:crypto');
const range = n => Array.from({length:n}, (_,i)=>i);
const bit = (x,i) => (x>>i)&1;
const parity = x=>{let p=0;while(x){p^=1;x&=x-1;}return p;};
const ident=n=>range(n).map(i=>1<<i);
const transpose=(a,n)=>range(n).map(j=>a.reduce((v,r,i)=>v|(bit(r,j)<<i),0));
const mul=(a,b,n)=>{const bt=transpose(b,n);return a.map(r=>bt.reduce((v,c,j)=>v|(parity(r&c)<<j),0));};
const xor=(a,b)=>a.map((x,i)=>x^b[i]);
const revRows=a=>[...a].reverse();
const select=(a,rs,cs)=>rs.map(i=>cs.reduce((v,j,l)=>v|(bit(a[i],j)<<l),0));
const inv=a=>{const n=a.length, u=a.slice(),v=ident(n);for(let i=0;i<n;i++){let j=i;while(j<n&&!bit(u[j],i))j++;if(j===n)return null;[u[i],u[j]]=[u[j],u[i]];[v[i],v[j]]=[v[j],v[i]];for(let l=0;l<n;l++)if(l!==i&&bit(u[l],i)){u[l]^=u[i];v[l]^=v[i];}}return v;};
const pivots=a=>{const basis=[];let p=[];for(let i=0;i<a.length;i++){let v=a[i];for(const [r,mask] of basis)if(bit(v,r))v^=mask;if(v){const r=31-Math.clz32(v&-v);basis.push([r,v]);p.push(i);}}return p;};
const gl=n=>range(n).reduce((v,i)=>v*(2**n-2**i),1);
function blocks(v,X,n){let k=X.length,e=n-k;const all=range(n),Y=all.filter(i=>!X.includes(i));const P=pivots(select(v,all,X));const F=all.filter(i=>!P.includes(i));assert.equal(P.length,k);const A=select(v,P,X),L=select(v,P,Y),N=select(v,F,X),M=select(v,F,Y);const Ai=inv(A);assert.ok(Ai);const C=mul(N,Ai,k),B=xor(M,mul(C,L,e));const Bi=inv(B);assert.ok(Bi);assert.deepEqual(mul(C,A,k),N);assert.deepEqual(xor(mul(C,L,e),B),M);for(let i=0;i<e;i++)for(let j=0;j<k;j++)if(F[i]<P[j])assert.equal(bit(C[i],j),0);const D=revRows(transpose(Ai,k));return {k,e,X,Y,P,F,A,L,C,B,Bi,D};}
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
function run(maxN=4){const result={dimensions:[],totals:{flags:0,subsets:0,charts:0,basisPairs:0,wrongNoReverse:0,wrongNoDual:0,wrongLift:0}};for(let n=1;n<=maxN;n++){const groups=new Map(), profiles=new Map();let flags=0,subsets=0,wrongNoReverse=0,wrongNoDual=0,wrongLift=0;const all=range(n);for(let m=0;m<2**(n*n);m++){const V=all.map(i=>(m>>(i*n))&((1<<n)-1)),Vi=inv(V);if(!Vi)continue;flags++;const dual=revRows(transpose(Vi,n));for(let x=0;x<2**n;x++){const X=all.filter(i=>bit(x,i)), f=blocks(V,X,n), r=blocks(dual,f.Y,n);subsets++;assert.deepEqual(r.P,[...f.F].reverse().map(i=>n-1-i));assert.deepEqual(r.F,[...f.P].reverse().map(i=>n-1-i));const expectedC=revRows(transpose(f.C,f.k)).map(row=>range(f.e).reduce((v,j)=>v|(bit(row,j)<<(f.e-1-j)),0));assert.deepEqual(r.C,expectedC);assert.deepEqual(r.A,revRows(transpose(f.Bi,f.e)));assert.deepEqual(r.B,f.D);assert.deepEqual(r.D,f.B);if(!eq(r.B,transpose(inv(f.A),f.k)))wrongNoReverse++;if(!eq(r.B,revRows(f.A)))wrongNoDual++;if(f.k&&f.e&&!eq(r.B,xor(f.D,range(f.k).map(i=>i===0&&f.L.some(Boolean)?1:0))))wrongLift++;
const pkey=x+':'+f.P.join(','),ckey=pkey+':'+f.C.join(','),pair=f.D.join(',')+';'+f.B.join(',');let g=groups.get(ckey);if(!g){g={k:f.k,e:f.e,pkey,counts:new Map()};groups.set(ckey,g);}g.counts.set(pair,(g.counts.get(pair)||0)+1);let q=profiles.get(pkey);if(!q){q={k:f.k,e:f.e,delta:f.P.reduce((s,p,i)=>s+p-i,0),count:0};profiles.set(pkey,q);}q.count++;
}}
assert.equal(flags,gl(n));let basisPairs=0;for(const g of groups.values()){assert.equal(g.counts.size,gl(g.k)*gl(g.e));for(const c of g.counts.values())assert.equal(c,2**(g.k*g.e));basisPairs+=g.counts.size;}for(const q of profiles.values())assert.equal(q.count,2**(q.k*q.e-q.delta)*gl(q.k)*gl(q.e)*2**(q.k*q.e));const row={n,flags,subsets,charts:groups.size,profiles:profiles.size,basisPairs,wrongNoReverse,wrongNoDual,wrongLift};result.dimensions.push(row);for(const k of Object.keys(result.totals))result.totals[k]+=row[k];}assert.ok(result.totals.wrongNoReverse&&result.totals.wrongNoDual&&result.totals.wrongLift);return result;}
if(require.main===module){const r=run();r.runtime=process.version;r.source_sha256=crypto.createHash('sha256').update(require('node:fs').readFileSync(__filename)).digest('hex');console.log(JSON.stringify(r,null,2));}
module.exports={run};
