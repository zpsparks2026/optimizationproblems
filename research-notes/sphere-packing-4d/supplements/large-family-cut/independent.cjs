'use strict';
// Exact independent integer-breakpoint replay. Input: source-pinned metadata
// for far, inner and blend; no third-party matrices are distributed.
function audit(src) {
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b){[a,b]=[b,a%b]}return a||1n};
 const q=(a,b=1n)=>{if(Array.isArray(a))return a;let s=String(a);if(s.includes('/'))[a,b]=s.split('/');a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero denominator');if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
 const add=(a,b)=>{a=q(a);b=q(b);return q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])},mul=(a,b)=>{a=q(a);b=q(b);return q(a[0]*b[0],a[1]*b[1])},neg=a=>mul(a,-1),sub=(a,b)=>add(a,neg(b)),div=(a,b)=>{b=q(b);return mul(a,q(b[1],b[0]))},cmp=(a,b)=>{let n=sub(a,b)[0];return n<0n?-1:n>0n?1:0},str=a=>q(a).join('/'),min=(...x)=>x.reduce((a,b)=>cmp(a,b)<=0?a:b);
 const need=(x,msg)=>{if(!x)throw Error(msg)};
 const eq=(a,b,msg)=>need(cmp(a,b)===0,msg);
 const {far,inner,blend}=src;
 const dmax=q('12247449/5000000'),near=q('20161/10000'),wide=q('22403/10000'),middle=q('23/10');
 for(let v of [far,blend]){eq(v.dmax,dmax,'full radial source');need(cmp(mul(dmax,dmax),6)>0&&cmp(mul(dmax,dmax),8)<0,'root range')}
 eq(inner.dmax,middle,'inner range');eq(far.theta,1,'far theta');eq(inner.theta,1,'inner theta');
 function row(j,k,lo,hi,alpha){const b=j.bounds[k];eq(b.lo,lo,'lo');eq(b.hi,hi,'hi');need(String(b.alpha)===alpha,'alpha');return q(b.m)}
 const f=row(far,0,2,dmax,'1'),g=row(far,1,wide,dmax,'1'),h=row(far,2,middle,dmax,'1');
 const i=row(inner,0,2,middle,'1'),u=row(blend,0,2,near,'theta'),uw=row(blend,1,near,wide,'theta'),z=row(blend,2,middle,dmax,'1');
 const F0=div(far.t,2),I0=div(inner.t,2),B0=q('2202652827762/2000000000000'),theta=q(blend.theta);
 eq(theta,'31801/200000','blend theta');need(cmp(div(blend.t,2),B0)<=0,'outward intercept');
 const v=q('-43/10000'),ca=q('139/1000'),cb=q('217/10000'),fw=q('98729/1000000');
 need(cmp(f,fw)>=0&&cmp(u,uw)>=0,'near substitution');
 for(let x of [i,u,uw,v,z])need(cmp(x,0)<0,'negative coefficient');
 need(cmp(add(I0,mul(i,55)),0)<0&&cmp(add(I0,mul(i,54)),0)>=0,'inner bound');
 need(cmp(add(B0,mul(z,89)),0)<0&&cmp(add(B0,mul(z,88)),0)>=0,'outer bound');
 const L=q('3655185507559476189842074227/1125899906842624000000000000');
 const fl=a=>a[0]>=0n?a[0]/a[1]:-((-a[0]+a[1]-1n)/a[1]);
 let count=0,tests=0,best=null,where=null;
 for(let a=0;a<=54;a++)for(let b=0;b<=54-a;b++){
   const lo=Math.max(0,29-a-b),hi=88;
   const P=min(add(I0,mul(i,a+b)),add(F0,add(mul(f,a),mul(g,b))),add(mul(ca,a),mul(cb,b)));
   const common=add(B0,add(mul(u,a),mul(v,b)));
   const lines=[[add(F0,add(mul(f,a),mul(g,b))),h],
                [add(mul(sub(1,theta),P),common),z],
                [div(common,theta),div(z,theta)]];
   let points=new Set([lo,hi]);
   for(let j=0;j<lines.length;j++)for(let k=0;k<j;k++){
     const den=sub(lines[j][1],lines[k][1]);if(cmp(den,0)===0)continue;
     const cross=div(sub(lines[k][0],lines[j][0]),den),floor=fl(cross);
     for(let c of [floor,floor+1n])if(c>=BigInt(lo)&&c<=BigInt(hi))points.add(Number(c));
   }
   for(let c of points){
     const val=min(...lines.map(([intercept,slope])=>add(intercept,mul(slope,c))));
     tests++;need(cmp(val,L)<0,'large cardinality obstruction '+[a,b,c]);
     if(best===null||cmp(val,best)>0){best=val;where=[a,b,c]}
   }
   count+=hi-lo+1;
 }
 eq(best,'2788504476178914377/858993459200000000','independent max');
 return {integer_profiles_covered:count,breakpoint_evaluations:tests,maximum:str(best),argmax:where,L:str(L),slack:str(sub(L,best)),omits:['OS29','standalone deletion inequality'],scope:'exact scalar-family dependency cut, conditional on retained continuous scalar/PSD and cap signs; not native or whole theorem replay'};
}
if(typeof module!=='undefined')module.exports=audit;
if(typeof require!=='undefined'&&require.main===module){
 const fs=require('fs'),{execFileSync}=require('child_process'),crypto=require('crypto');
 const checkout=process.argv[2];if(!checkout)throw Error('usage: node independent.cjs UPSTREAM_CHECKOUT');
 const revision='c575eb63575aa1634cbf98afc3a47627136a9fce';
 const paths={far:['order_stat/OS24_far.json','9f6efd825395aaf5e75ad3e7c704a0053c7abe39'],inner:['order_stat/OS27_in.json','5386041fae1a99007c14973a494fdd3c1b5b9b7b'],blend:['radial_blend/CC27_D16_r5_blend30.json','b642a6bc661f119ddc4309dc0afac14fcedc5b15']};
 const src={};for(const [k,[p,sha]] of Object.entries(paths)){
  let raw=execFileSync('git',['-C',checkout,'show',revision+':preprints/D4/data/'+p],{maxBuffer:64*1024*1024});
  if(crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex')!==sha)throw Error('source hash '+k);
  src[k]=JSON.parse(raw);
 }
 console.log(JSON.stringify(audit(src),null,2));
}
