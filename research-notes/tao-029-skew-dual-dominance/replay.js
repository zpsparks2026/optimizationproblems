'use strict';
function replay(){
const abs=n=>n<0n?-n:n,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n};
class Q{constructor(n,d=1n){if(n instanceof Q){this.n=n.n;this.d=n.d;return}if(typeof n==="string"&&n.includes("/"))[n,d]=n.split("/");n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(x){x=q(x);return q(this.n*x.d+x.n*this.d,this.d*x.d)}sub(x){return this.add(q(x).mul(-1))}mul(x){x=q(x);return q(this.n*x.n,this.d*x.d)}div(x){x=q(x);return q(this.n*x.d,this.d*x.n)}pow2(){return this.mul(this)}cmp(x){x=q(x);const z=this.n*x.d-x.n*this.d;return z<0n?-1:z>0n?1:0}toString(){return `${this.n}/${this.d}`}}
const q=(n,d)=>new Q(n,d),ck=(v,m)=>{if(!v)throw Error(m)},same=(a,b)=>a.every((x,i)=>x.cmp(b[i])===0),add=(a,b)=>a.map((x,i)=>x.add(b[i])),scale=(a,s)=>a.map(x=>x.mul(s));
const centered=(a,b)=>[a.pow2(),a.mul(b).mul(2),b.pow2(),b.pow2().mul("-1/5")];
const rank=(a,b)=>[a.pow2().mul(3),a.mul(b).mul(-2),b.pow2().mul(-1),b.pow2().mul("4/5")];
const skew=(a,b)=>[a.pow2(),a.mul(b).mul(2),q(0),b.pow2().mul("9/20")];
let identityChecks=0,linearChecks=0,localizerChecks=0,strict=0,invalid=0;
for(let i=-8;i<=8;i++)for(let j=-8;j<=8;j++){let a=q(i,7),b=q(j,11);ck(same(skew(a,b),add(scale(centered(a,b),"3/4"),scale(rank(a,b.mul(-3)),"1/12"))),"coefficient identity");identityChecks+=4}
function trans(kind,c,sig){let a,b,old;if(kind==="linear"){a=c.cmp(0)===0?q(1):c.div(2);b=q("9/80").div(a);old=[c,q(sig),q(0),q(0)]}else{a=c.mul("3/8");b=q("3/10").div(c);old=[c,q(sig),q(0),q("-1/5").div(c)]}let w=a,v=q(sig).div(a.mul(2)),S=scale(skew(q(1),v),w),D=old.map((x,i)=>x.sub(S[i]));ck(same(S,[a,q(sig),q(0),b]),"rank-one conversion");ck(D[1].cmp(0)===0&&D[2].cmp(0)===0,"profile support");let reduced=add(scale(centered(q(1),v),w.mul("3/4")),scale(rank(q(1),v.mul(-3)),w.div(12)));ck(same(add(reduced,D),old),"full substitution");return D}
const value=(D,x)=>D[0].mul(x).add(D[3].mul(x.pow2()));
for(let i=1;i<=48;i++){let c=q(i,12);for(let kind of ["linear","localizer"]){let u=c.pow2().mul(kind==="linear"?"20/9":"5/4");for(let sig of [-1,1]){let D=trans(kind,c,sig);for(let k=0;k<=40;k++){let x=u.mul(q(k,40)),v=value(D,x);ck(v.cmp(0)>=0,"dominance");if(v.cmp(0)>0)strict++;if(kind==="linear")linearChecks++;else localizerChecks++}if(value(D,u.mul("101/100")).cmp(0)<0)invalid++}}}
let z=trans("linear",q(0),1);ck(value(z,q(0)).cmp(0)===0,"degenerate zero");
let Dl=trans("linear",q("21/10"),1),Ds=trans("localizer",q(3),-1),min=(a,b)=>a.cmp(b)<0?a:b,lo=q(4),hi=q(9),m1=min(value(Dl,lo),value(Dl,hi)),m2=min(value(Ds,lo),value(Ds,hi));ck(m1.cmp("27/35")===0&&m2.cmp("27/8")===0,"example margin");
return {coefficientChecks:identityChecks,linearChecks,localizerChecks,strictChecks:strict,outsideCapRejected:invalid,degenerateZero:true,illustrativeBranch:{interval:["4","9"],linearMinimum:String(m1),localizerMinimum:String(m2),combinedMinimum:String(m1.add(m2))}}}
console.log(JSON.stringify(replay(),null,2));
