'use strict';
module.exports=(function engine(){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
 class Q{
  constructor(n,d=1n){if(n instanceof Q){this.n=n.n;this.d=n.d;return}if(typeof n==="string"&&n.includes("/")){[n,d]=n.split("/")}n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
  add(b){b=q(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)} neg(){return new Q(-this.n,this.d)} sub(b){return this.add(q(b).neg())} mul(b){b=q(b);return new Q(this.n*b.n,this.d*b.d)} div(b){b=q(b);return new Q(this.n*b.d,this.d*b.n)} cmp(b){b=q(b);let v=this.n*b.d-b.n*this.d;return v<0n?-1:v>0n?1:0} abs(){return this.n<0n?this.neg():this} pow(k){if(k<0)throw Error("negative exponent");return new Q(this.n**BigInt(k),this.d**BigInt(k))} toString(){return `${this.n}/${this.d}`}
 }
 const q=x=>x instanceof Q?x:new Q(x),Z=q(0),O=q(1),zeroKey="0,0,0,0,0,0",edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],edge=(i,j)=>edges.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
 const ck=(x,m)=>{if(!x)throw Error(m)}, choose=(n,k)=>{let a=1n;for(let i=0;i<k;i++)a=a*BigInt(n-i)/BigInt(i+1);return a};
 function put(p,k,c){c=q(c).add(p.get(k)||Z);if(c.n)p.set(k,c);else p.delete(k)}
 function constant(c){let p=new Map();put(p,zeroKey,c);return p}
 function variable(i){let e=Array(6).fill(0);e[i]=1;return new Map([[e.join(","),O]])}
 function add(a,b){let p=new Map(a);for(let [k,c]of b)put(p,k,c);return p}
 function scale(a,c){let p=new Map();for(let [k,v]of a)put(p,k,v.mul(c));return p}
 function sub(a,b){return add(a,scale(b,-1))}
 function mul(a,b){let p=new Map();for(let [k,c]of a)for(let [l,d]of b){let u=k.split(",").map(Number),v=l.split(",").map(Number);put(p,u.map((x,i)=>x+v[i]).join(","),c.mul(d))}return p}
 function pow(a,n){let p=constant(1);for(let i=0;i<n;i++)p=mul(p,a);return p}
 function value(a,x){let s=Z;for(let [k,c]of a){let e=k.split(",").map(Number);s=s.add(e.reduce((v,n,i)=>v.mul(q(x[i]).pow(n)),c))}return s}
 const dot=(i,j)=>i===j?constant(1):variable(edge(i,j));
 function feature(u,v){return v.reduce((p,c,i)=>add(p,scale(pow(scale(u,2),i),c)),constant(0))}
 function zonal(k,u,v,t){let w=sub(t,mul(u,v)),z=mul(sub(constant(1),mul(u,u)),sub(constant(1),mul(v,v))),a=constant(1);if(!k)return a;let b=scale(w,2);for(let i=1;i<k;i++){let c=sub(scale(mul(w,b),2),mul(z,a));a=b;b=c}return scale(b,new Q(1,k+1))}
 // h(t) is a fixed integer per edge on this categorical state; c is the constant term in g_x.
 // Factor representation of PSD dual: one feature vector; sum separate calls for further factors.
 function typedBV(N,k,vec,c,h){
  ck(Number.isSafeInteger(N)&&N>=4&&k>=0&&Number.isSafeInteger(k)&&h.length===6,"bad input");
  let out=constant(0);
  const lift=(labels)=>{let m=new Set(labels).size;return new Q(choose(N,m),choose(4,m))};
  for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++){
   let u=dot(x,y),v=dot(x,z),t=dot(y,z),p=mul(mul(feature(u,vec),feature(v,vec)),zonal(k,u,v,t)),w=lift([x,y,z]).mul(c);
   for(let a=0;a<4;a++)if(a!==x&&h[edge(x,a)])w=w.add(lift([x,y,z,a]).mul(h[edge(x,a)]));
   out=add(out,scale(p,w))
  }return out
 }
 function productInterval([a,b],[c,d]){let v=[a.mul(c),a.mul(d),b.mul(c),b.mul(d)];return [v.reduce((x,y)=>x.cmp(y)<=0?x:y),v.reduce((x,y)=>x.cmp(y)>=0?x:y)]}
 function powerInterval([a,b],k){if(!k)return [O,O];let x=a.pow(k),y=b.pow(k);if(k%2)return [x,y];return [a.cmp(0)<=0&&b.cmp(0)>=0?Z:x.cmp(y)<=0?x:y,x.cmp(y)>=0?x:y]}
 function interval(p,box){let l=Z,u=Z;for(let [key,c]of p){let e=key.split(",").map(Number);let [a,b]=e.reduce((v,n,i)=>productInterval(v,powerInterval(box[i],n)),[c,c]);l=l.add(a);u=u.add(b)}return [l,u]}
 function translated(p,center){let out=constant(0);for(let [key,c]of p){let e=key.split(",").map(Number),t=constant(c);for(let i=0;i<6;i++)if(e[i])t=mul(t,pow(add(constant(center[i]),variable(i)),e[i]));out=add(out,t)}return out}
 function bounds(p,box){box=box.map(([a,b])=>[q(a),q(b)]);ck(box.length===6&&box.every(([a,b])=>a.cmp(b)<=0),"invalid box");let naive=interval(p,box),m=box.map(([a,b])=>a.add(b).div(2)),rad=box.map(([a,b],i)=>[a.sub(m[i]),b.sub(m[i])]),centered=interval(translated(p,m),rad);return {lower:naive[0].cmp(centered[0])>=0?naive[0]:centered[0],upper:naive[1].cmp(centered[1])<=0?naive[1]:centered[1],naive,centered}}
 // Determinant of each principal submatrix. Exact bounds can reject a whole rectangle.
 function determinant(ids){let p=constant(0);function rec(a,used,sign,t){if(a===ids.length){p=add(p,scale(t,sign));return}for(let b=0;b<ids.length;b++)if(!used.includes(b)){let inv=used.filter(j=>j>b).length;rec(a+1,[...used,b],inv%2?-sign:sign,mul(t,dot(ids[a],ids[b])))}}rec(0,[],1,constant(1));return p}
 const minors=[[0,1,2],[0,1,3],[0,2,3],[1,2,3],[0,1,2,3]].map(ids=>({ids,p:determinant(ids)}));
 function prunePSD(box){for(let {ids,p}of minors){let b=bounds(p,box);if(b.upper.cmp(0)<0)return {ids,upper:b.upper}}return null}
 // Partition by <= thresholds (singleton and open interval states with closed hulls); use exact flags.
 function partition(lo,hi,thresholds){lo=q(lo);hi=q(hi);ck(lo.cmp(hi)<=0,"invalid range");let a=[lo,hi,...thresholds.map(q).filter(t=>lo.cmp(t)<=0&&hi.cmp(t)>=0)].sort((x,y)=>x.cmp(y)).filter((t,i,L)=>!i||t.cmp(L[i-1]));let out=[];for(let i=0;i<a.length;i++){out.push({box:[a[i],a[i]],sample:a[i],kind:"point"});if(i+1<a.length)out.push({box:[a[i],a[i+1]],sample:a[i].add(a[i+1]).div(2),kind:"open"})}return out}
 function typeH(sample,type){sample=q(sample);let cuts=["-87/100","-9/10","-19/20","-97/100","-99/100","-199/200","-1"].map(q);ck(Number.isInteger(type)&&type>=0&&type<=7,"type");let f=cuts.map(t=>+(sample.cmp(t)<=0));return type===0?-f[0]:type===7?f[6]:f[type-1]-f[type]}
 function profileMin(profiles,beta){ck(profiles.length>0&&profiles.every(p=>p.length===beta.length),"profile shape");return profiles.map(p=>p.reduce((s,x,i)=>s.add(q(x).mul(beta[i])),Z)).reduce((a,b)=>a.cmp(b)<=0?a:b)}
 function profiles43(){let seen=new Map();for(let n5=0;n5<=8;n5++)for(let n4=0;4*n4+5*n5<=43;n4++)for(let n3=0;3*n3+4*n4+5*n5<=43;n3++)for(let n2=0;2*n2+3*n3+4*n4+5*n5<=43;n2++){let K=n2+2*n3+3*n4+4*n5,W=n3+2*n4+3*n5,T=n4+2*n5;for(let B=0;B<=n2;B++){let p=[K,B,W,T,K*K,K*B,B*B];seen.set(p.join(","),p)}}return [...seen.values()]}
 function mixedUpper(poly,box,cutUpper,minimum){let bad=prunePSD(box);if(bad)return {pruned:true,ids:bad.ids,minorUpper:bad.upper};let v=bounds(poly,box).upper.add(cutUpper);return {pruned:false,upper:v,strict:v.cmp(minimum)<0}}
 return {Q,q,Z,O,edges,edge,choose,constant,variable,add,sub,mul,scale,pow,value,typedBV,bounds,prunePSD,partition,typeH,profileMin,profiles43,mixedUpper,determinant,ck}
})();
