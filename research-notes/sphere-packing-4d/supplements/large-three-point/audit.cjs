'use strict';
function audit(src){
let checks=0; const ok=(v,m)=>{if(!v)throw Error(m);checks++};
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n};
class Q{constructor(x,y=1n){if(x instanceof Q)return x;if(String(x).includes('/'))[x,y]=String(x).split('/');x=BigInt(x);y=BigInt(y);if(y<0n){x=-x;y=-y}if(!y)throw Error('den');let g=gcd(x,y);this.n=x/g;this.d=y/g} add(b){b=new Q(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)} sub(b){return this.add(new Q(b).mul(-1))} mul(b){b=new Q(b);return new Q(this.n*b.n,this.d*b.d)} div(b){b=new Q(b);return this.mul(new Q(b.d,b.n))} cmp(b){let n=this.sub(b).n;return n>0n?1:n<0n?-1:0} toString(){return this.n+'/'+this.d}}
const q=x=>new Q(x), eq=(a,b,m)=>ok(q(a).cmp(b)===0,m), lt=(a,b,m)=>ok(q(a).cmp(b)<0,m);
const {far,inner,blend}=src;
function row(j,k,l,r,al){let b=j.bounds[k];eq(b.lo,l,'lo');eq(b.hi,r,'hi');ok(b.alpha===al,'alpha');return q(b.m)}
let d='12247449/5000000',n='20161/10000',w0='22403/10000',m='23/10';eq(far.dmax,d,'far range');eq(blend.dmax,d,'blend range');eq(inner.dmax,m,'inner range');eq(far.theta,1,'far theta');eq(inner.theta,1,'inner theta');let t=q(blend.theta);eq(t,'31801/200000','theta');lt(0,t,'theta positive');lt(t,1,'theta less one');
let f=row(far,0,2,d,'1'),g=row(far,1,w0,d,'1'),h=row(far,2,m,d,'1'),i=row(inner,0,2,m,'1'),u=row(blend,0,2,n,'theta'),uw=row(blend,1,n,w0,'theta'),z=row(blend,2,m,d,'1'),v=q('-43/10000'),fw=q('98729/1000000');
let F0=q(far.t).div(2),I0=q(inner.t).div(2),B0=q('2202652827762/2000000000000');ok(q(blend.t).div(2).cmp(B0)<=0,'outward B0');ok(f.cmp(fw)>=0&&u.cmp(uw)>=0,'wide collapse');let s=f.sub(g),w=v.sub(u);
lt(0,s,'F increasing a');lt(0,w,'B decreasing a');lt(h,0,'F decreasing c');lt(z,0,'B decreasing c');lt(0,g.sub(h),'F increasing k below 29');lt(0,v.sub(z),'B increasing k below 29');
let F=(k,a,c)=>F0.add(g.mul(k)).add(s.mul(a)).add(h.mul(c)), B=(k,a,c)=>B0.add(v.mul(k)).sub(w.mul(a)).add(z.mul(c)), C=(k,a,c)=>B(k,a,c).div(t), J=(k,c)=>F(k,0,c).mul(w).add(B(k,0,c).add(q(1).sub(t).mul(I0.add(i.mul(k)))).mul(s)).div(w.add(s));
let jl=J(28,1).sub(J(27,2)),jr=J(30,0).sub(J(29,0));lt(jl,0,'J decreases on [27,29]');lt(jr,0,'J decreases on [29,infinity)');
let bounds=[F(26,24,3),C(26,25,3),J(27,2)],L=q('278863530999534667/85899345920000000');for(let x of bounds)lt(x,L,'strict crop ceiling');eq(bounds[0],'2788504476178914377/858993459200000000','legacy max');lt(bounds[1],bounds[0],'case2 below case1');lt(bounds[2],bounds[0],'case3 below case1');
// F and C monotonicity and J affine sign are enough; finite sweep below is an adversarial check, not a premise.
let sweep=0;for(let k=0;k<=100;k++)for(let a=0;a<=k;a++){let c=Math.max(0,29-k);let p=[F(k,a,c),C(k,a,c),B(k,a,c).add(q(1).sub(t).mul(I0.add(i.mul(k))))].reduce((x,y)=>x.cmp(y)<0?x:y);ok(p.cmp(bounds[0])<=0,'control sweep');sweep++}
let controls=0;for(let x of [F(27,24,2),J(26,3)]){ok(x.cmp(L)>0,'invalid extension must fail');controls++}
return {checks,sweep,controls,bounds:bounds.map(String),slack:String(L.sub(bounds[0])),Jslopes:[String(jl),String(jr)],scope:'conditional large-cardinality analytic reduction only; no native or full density receipt'};
}
if(typeof module!=='undefined')module.exports=audit;
if(typeof require!=='undefined'&&require.main===module){
const {execFileSync}=require('child_process'),crypto=require('crypto');
const dir=process.argv[2],rev='c575eb63575aa1634cbf98afc3a47627136a9fce';if(!dir)throw Error('usage: node audit.cjs UPSTREAM_CHECKOUT');
const specs={far:['order_stat/OS24_far.json','9f6efd825395aaf5e75ad3e7c704a0053c7abe39'],inner:['order_stat/OS27_in.json','5386041fae1a99007c14973a494fdd3c1b5b9b7b'],blend:['radial_blend/CC27_D16_r5_blend30.json','b642a6bc661f119ddc4309dc0afac14fcedc5b15']};let src={};
for(const [k,[path,h]] of Object.entries(specs)){let b=execFileSync('git',['-C',dir,'show',rev+':preprints/D4/data/'+path],{maxBuffer:64*1024*1024});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('pin '+k);src[k]=JSON.parse(b)}
console.log(JSON.stringify(audit(src),null,2));
}
