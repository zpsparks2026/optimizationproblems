'use strict';
/* Zach Sparks / falsIF.ai, GPT-6.2 assisted. Author-side exact scalar transfer, not independent or native evidence. */
function verify(src,m){
const S=10n**80n,F=(a,b)=>{if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b)},C=(a,b)=>-F(-a,b),q=(a,b=1n)=>[F(a*S,b),C(a*S,b)],z=q(0n),o=q(1n),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[F(x.reduce((u,v)=>u<v?u:v),S),C(x.reduce((u,v)=>u>v?u:v),S)]},inv=a=>{if(a[0]<=0n)throw Error("inv");return[F(S*S,a[1]),C(S*S,a[0])]},div=(a,b)=>mul(a,inv(b)),pow=(a,n)=>{let p=o;for(let j=0;j<n;j++)p=mul(p,a);return p},fac=n=>{let p=1n;for(let j=2;j<=n;j++)p*=BigInt(j);return p},lt=(a,b)=>a[1]<b[0],out=a=>a.map(String),as=a=>a.map(BigInt),rat=s=>{const [a,b]=s.split("/").map(BigInt);return q(a,b)},equal=(a,b)=>a[0]===b[0]&&a[1]===b[1];
function atan(k){let a=z;for(let j=0;j<100;j++){let t=q(1n,BigInt(2*j+1)*k**BigInt(2*j+1));a=add(a,j%2?neg(t):t)}return[a[0],a[1]+q(1n,201n*k**201n)[1]]}
const pi=sub(mul(q(16n),atan(5n)),mul(q(4n),atan(239n))),tp=mul(q(2n),pi),r=q(2752003n,5000000n),d=q(199n,200n),Rmax=add(r,q(24000n,10n**12n)),dim=15,K=q(928795n,1000000n);
if(!lt(mul(tp,pow(Rmax,2)),q(2n))||!lt(Rmax,q(3n,5n))||BigInt(src.scale)!==S||BigInt(m.scale)!==10n**50n)throw Error("domain");
const coeff=Array.from({length:dim},(_,i)=>{let t=div(pow(tp,2*i),q(fac(2*i)));return i%2?neg(t):t});
const A=[];for(let i=0;i<dim;i++){let row=[];for(let j=0;j<dim;j++){let k=2*(i+j)+1;row.push(mul(coeff[i],div(mul(q(2n),pow(Rmax,k)),q(BigInt(k)))))}A.push(row)}
function mm(A,B){return A.map((row,i)=>row.map((_,j)=>row.reduce((t,v,k)=>add(t,mul(v,B[k][j])),z)))}
const A2=mm(A,A),A4=mm(A2,A2),A8=mm(A4,A4),tr=A8.reduce((t,row,i)=>add(t,row[i],),z),err=mul(mul(q(2n),Rmax),q(2n**30n,fac(30))),threshold=pow(sub(K,err),8);
if(!lt(tr,threshold))throw Error("trace bound");
const h0=as(src.h0),h1=as(src.h1),H2=as(src.globalH2),tail=as(src.absoluteTail),old=as(src.oldResidual);
let prev=r, cells=0;let bands=m.groups.map(g=>{let a=rat(g.lo),b=rat(g.hi),v=q(BigInt(g.minLowerScaled),BigInt(m.scale));if(!equal(a,prev)||!lt(a,b)||!lt(q(1n,100000n),v))throw Error("band scope");prev=b;cells+=g.cells;return {name:g.name,y:b,v}});if(!equal(prev,q(106n))||cells!==1353)throw Error("coverage");
bands.push({name:"106-125",y:q(125n),v:q(1n,50000n)},{name:"125-1000",y:q(1000n),v:q(1n,2000n)});
function test(n){let delta=q(BigInt(n),10n**12n),R=add(r,delta);if(R[1]>Rmax[0])throw Error("outside norm domain");let B=add(add(add(h0,mul(h1,delta)),mul(div(H2,q(2n)),pow(delta,2))),mul(q(5n),delta));let L=mul(delta,add(mul(mul(tp,d),pow(r,2)),mul(q(2n),B)));let rho=add(add(div(old,sub(o,div(mul(q(120n),delta),r))),q(1n,10n**79n)),L);let margins=bands.map(({v,y})=>sub(sub(v,mul(mul(mul(tp,d),y),delta)),L));margins.push(sub(tail,L));let rhs=div(mul(mul(q(2n),R),rho),sub(o,K)),slacks=margins.map(a=>sub(a,rhs));return{n,L:out(L),rho:out(rho),rhs:out(rhs),slacks:slacks.map(out),pass:slacks.every(a=>lt(z,a))}}
let lo=12546,hi=24000;if(!test(lo).pass||test(hi).pass)throw Error("controls");while(hi-lo>1){let m=(lo+hi)>>1;if(test(m).pass)lo=m;else hi=m}let rn=550400600000n+BigInt(lo)-1n,endpoint=rn**2n;return{scale:String(S),maxShift:24000,trace8:out(tr),error:out(err),threshold:out(threshold),target:"928795/1000000",normGap:out(sub(threshold,tr)),bandNames:[...bands.map(b=>b.name),"1000-infinity"],good:test(lo),bad:test(hi),endpoint:String(endpoint),denominator:String(10n**24n),previousImprovementNumerator:String(endpoint-302940834289911211377025n),fengImprovementNumerator:String(endpoint-302940820480360000000000n)}
}
const fs=require('node:fs'), crypto=require('node:crypto');
function read(p,h){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('source pin '+p);return JSON.parse(b)}
if(process.argv.length!==4)throw Error('usage: node verify-bandwise.cjs SHIFT_RESULT.json COVERAGE_MANIFEST.json');
console.log(JSON.stringify(verify(read(process.argv[2],'71173d91f6bd3537662dfe9a612a74e29f05c083'),read(process.argv[3],'3f2a39b7ffb6b7bc89854014d9effb77b88d9198')),null,2));
