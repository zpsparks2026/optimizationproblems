"use strict";
function run(){
 const P=1000003n, mod=x=>(x%P+P)%P, pow=(x,k)=>{let y=1n;for(x=mod(x);k;k>>=1n,x=mod(x*x))if(k&1n)y=mod(y*x);return y},inv=x=>{if(!mod(x))throw Error("zero gap");return pow(x,P-2n)}, eq=(a,b)=>a.b===b.b&&a.g===b.g&&a.h===b.h;
 const assert=(v,msg)=>{if(!v)throw Error(msg)};
 let count={cases:0,geodesicSteps:0,rankEdges:0,rankOffPathEdges:0,twoStepPaths:0,finiteFieldCoefficients:0,loopCoefficients:0,wrongWNegative:0,shortcutNegative:0,factorialChecks:0,constantChecks:0};
 for(let K=4;K<=32;K++){
  const N=8*K+1,d=2*Math.floor(K/2),m=d/2, Q=BigInt(2*K), off=p=>{let j=p%K+1,k=Math.ceil(j/2);return (j%2?1:-1)*(p<K?2*k:2*k-1)}, cyc=g=>(g%N+N)%N;
  const child=(v,p)=>({b:1-v.b,g:cyc(v.g+off(p)),h:Q*v.h+BigInt(p)}), parent=v=>{let p=Number(v.h%Q);return {b:1-v.b,g:cyc(v.g-off(p)),h:v.h/Q}};
  const edges=v=>{let p=Number(v.h%Q),par=parent(v), out=[{x:child(v,0),part:v.b},{x:child(v,K),part:v.b},{x:par,part:par.b}];if(p%K<K-1)out.push({x:child(par,p+1),part:par.b});return out.map((e,i)=>({...e,w:1n+mod(v.h+3n*e.x.h+17n*BigInt(v.g+3*e.x.g+i+7*e.part))}))};
  const a=v=>BigInt(v.g+1);
  let fact=1n;for(let i=1;i<=d;i++)fact*=BigInt(i);
  assert(fact*3n**BigInt(d)>=BigInt(d)**BigInt(d),"factorial");count.factorialChecks++;
  assert(16*d*d>=9*K*K&&N<=9*K&&144*d*d>=9*N*K,"constant");count.constantChecks++;
  for(let color=0;color<2;color++)for(let L=1;L<=5;L++){
   count.cases++; const root={b:color,g:K%N,h:1n},chain=[root],path=[root];
   for(let j=0;j<L;j++){let c=chain[j];for(let k=0;k<d;k++)path.push(child(c,k));chain.push(child(c,d-1))}
   function rank(v){
    if(v.h<1n)return 0;
    const anc=[v];while(anc[anc.length-1].h>1n)anc.push(parent(anc[anc.length-1]));
    if(!eq(anc[anc.length-1],root))return 0;
    anc.reverse();let i=0;while(i<L&&i+1<anc.length&&eq(anc[i+1],chain[i+1]))i++;
    if(i===L||i+1===anc.length)return i*d;
    let p=Number(anc[i+1].h%Q);return i*d+(p<K?Math.min(d,p+1):0);
   }
   for(let t=0;t<path.length;t++){
    let v=path[t], r=rank(v);assert(r===t,"path rank");let plus=[];
    for(const e of edges(v)){let diff=rank(e.x)-r;assert(diff<=1,"rank edge");count.rankEdges++;if(diff===1)plus.push(e.x)}
    assert(plus.length===(t+1<path.length?1:0),"unique increment");if(t+1<path.length)assert(eq(plus[0],path[t+1]),"next");count.geodesicSteps++;
    for(let p=0;p<2*K;p++){const v1=child(v,p);for(const v2 of [v1,child(v1,(p+K)% (2*K))])for(const e of edges(v2)){assert(rank(e.x)-rank(v2)<=1,"off-path edge");count.rankOffPathEdges++}}
   }
   assert(rank(path[2])-rank(path[0])>1,"shortcut must reject");count.shortcutNegative++;
   let blockProduct=1n,loopProduct=1n,n=BigInt(K+1);
   for(let t=0;t+2<path.length;t+=2){
    const y=path[t],z=path[t+1],x=path[t+2], paths=[];
    for(const e1 of edges(y))for(const e2 of edges(e1.x))if(eq(e2.x,x))paths.push([e1,e2]);
    assert(paths.length===1&&eq(paths[0][0].x,z),"two-step uniqueness");count.twoStepPaths++;
    const [e1,e2]=paths[0];assert(e1.part===e2.part,"same partition pair");
    let gv2=0n,gw2=0n,ww=0n,vw=0n;
    for(const [f,g] of paths){
     const z0=f.x, pair=f.w*g.w;
     if(f.part===g.part){let q=mod(pair*inv(a(y)-a(z0))*inv(a(y)-a(x)));if(f.part===0)gv2=mod(gv2+q);else{gw2=mod(gw2+q);ww=mod(ww+pair*inv(a(y)-a(z0))*inv(a(z0)-a(x)))}}
     else if(f.part===1&&g.part===0)vw=mod(vw+pair*inv(a(y)-a(z0))*inv(a(z0)-a(x)));
    }
    const F2=mod(gv2-gw2+ww-vw), expected=mod(e1.w*e2.w*inv(a(y)-a(x))*inv(e1.part===0?a(y)-a(z):a(z)-a(x)));
    assert(F2===expected&&F2!==0n,"F2");count.finiteFieldCoefficients++;
    if(e1.part===1){assert(mod(-gw2)!==expected,"omitted inverse-square negative");count.wrongWNegative++}
    const b=mod(-F2);blockProduct=mod(blockProduct*b);loopProduct=mod(loopProduct*n*n*a(x)*b*a(y));count.loopCoefficients++;
   }
   assert(blockProduct!==0n&&loopProduct!==0n,"nonzero unique path product");
  }
 }
 return count;
}
console.log(JSON.stringify(run(),null,2));
