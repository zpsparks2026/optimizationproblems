'use strict';
// Exact rational proof of the single-share cubic exterior component.
// No upstream data redistributed. All quantities specified in the proof.
function audit(){
 let checks=0,terms=0;
 const req=(x,m)=>{if(!x)throw Error(m);checks++};
 const gcd=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a||1n};
 class Q{constructor(a,b=1n){if(a instanceof Q){this.n=a.n;this.d=a.d;return}if(typeof a==='string'&&a.includes('/'))[a,b]=a.split('/');a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero denominator');if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.n=a/g;this.d=b/g}add(b){b=q(b);return q(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(q(b).mul(-1))}mul(b){b=q(b);return q(this.n*b.n,this.d*b.d)}div(b){b=q(b);return q(this.n*b.d,this.d*b.n)}pow(k){return q(this.n**BigInt(k),this.d**BigInt(k))}cmp(b){b=q(b);const x=this.n*b.d-b.n*this.d;return x<0n?-1:x>0n?1:0}str(){return this.n+'/'+this.d}}
 const q=(a,b=1n)=>new Q(a,b),zero=q(0),one=q(1);
 const P=['2803896/45753125','38934432/503284375','-57946752/5536128125','9765287424/60897409375'].map(x=>q(x));
 const quot=[69322375,220293480,342153864,315190656,175888584,55256256,7534944].map(x=>q(x,60897409375n));
 const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||zero).add(b[i]||zero));
 const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(zero);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]=c[i+j].add(v.mul(w))));return c};
 const pow=(a,k)=>{let c=[one];while(k--)c=mul(c,a);return c};
 const comp=(a,b)=>a.reduce((c,v,i)=>add(c,pow(b,i).map(x=>x.mul(v))),[zero]);
 const evalp=(a,x)=>a.reduceRight((c,v)=>c.mul(x).add(v),zero);
 const lhs=add([one],mul(pow([one,one],4),comp(P,[one,zero,q(-1)])).map(x=>x.mul(-1)));
 const rhs=mul(pow([q(-5),q(6)],4),quot);
 req(lhs.length===11&&rhs.length===11,'degree');lhs.forEach((v,i)=>req(v.cmp(rhs[i])===0,'identity '+i));
 quot.forEach(v=>req(v.cmp(0)>0,'positive quotient'));
 const contact=q('11/36');req(evalp(P,contact).cmp(q('1296/14641'))===0,'contact equality');
 req(evalp(P,contact).add(q('1/1000000000000000')).cmp(q('1296/14641'))>0,'raised polynomial rejected at contact');
 const fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z};
 const floor=(T,coeff)=>{T=q(T);const D=Array.from({length:4},(_,i)=>T.sub(q(2*i,i+1))),delta=D[3],b=D.map(d=>delta.div(d)),w=[b[0],...b.slice(1).map((v,i)=>v.sub(b[i]))];req(D.every(x=>x.cmp(0)>0)&&w.every(x=>x.cmp(0)>=0)&&w.reduce((s,v)=>s.add(v),zero).cmp(1)===0,'domain');
 let moments=[];for(let n=0;n<coeff.length;n++){let m=zero;for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++)for(let k=0;k<=n-i-j;k++){let h=n-i-j-k;const c=q(fact(n),fact(h)*fact(i)*fact(j)*fact(k));m=m.add(c.mul(w[0].pow(h)).mul(w[1].pow(i)).mul(w[2].pow(j)).mul(w[3].pow(k)).mul(q(6,(2*k+1)*(2*j+2*k+2)*(2*i+2*j+2*k+3))));terms++}moments.push(m)}
 req(moments[0].cmp(1)===0,'unit moment');let f=coeff.reduce((s,v,i)=>s.add(v.mul(moments[i])),zero).mul(delta.pow(4)).div(D.reduce((s,v)=>s.mul(v),one));req(f.cmp(0)>0,'positive floor');return {T:T.str(),moments:moments.map(x=>x.str()),F:f}};
 const rows=['8/5','1027/625'].map(T=>floor(T,P));const primaryTerms=terms;
 req(rows[0].moments[1]==='1/4'&&rows[0].moments[2]==='9/112'&&rows[0].moments[3]==='65/2016','base independent reference moments');
 req(rows[1].moments[1]==='94052857/319824232'&&rows[1].moments[2]==='18719179856216317/179003193905182192','long independent reference moments');
 req(rows[1].F.cmp(rows[0].F)>0,'floor increases');
 const L=q('278863530999534667/85899345920000000'),eta=q('433/2366'),pi=q('314159265358979323846/100000000000000000000'),pi2=pi.pow(2),den=pi2.mul('9/8').sub(L),compare=q('6278220686657682/10000000000000000');req(den.cmp(0)>0,'density denominator');
 const bound=v=>pi2.div(2).mul(one.sub(v)).div(den);
 const ext=rows[0].F.add(eta.mul(rows[1].F.sub(rows[0].F))),B=bound(ext),rounded=q('627821604210/1000000000000');
 req(B.cmp(rounded)<0&&rounded.cmp(compare)<0,'competitive upward rounding');req(B.cmp(q('627821604209/1000000000000'))>0,'tight decimal enclosure');
 req(bound(rows[0].F).cmp(compare)>0,'omit share fails');
 // Independently valid tangent at same contact; it is insufficient.
 const deriv=P[1].add(P[2].mul(2).mul(contact)).add(P[3].mul(3).mul(contact.pow(2)));
 const linear=[evalp(P,contact).sub(deriv.mul(contact)),deriv],lin=['8/5','1027/625'].map(T=>floor(T,linear));
 const tangent=bound(lin[0].F.add(eta.mul(lin[1].F.sub(lin[0].F))));req(tangent.cmp(compare)>0,'linear control noncompetitive');
 // Exact competitiveness classification is arithmetic, not proof eligibility.
 return {checks,primaryTerms,controlTerms:terms-primaryTerms,P:P.map(x=>x.str()),quotientNumerators:quot.map(x=>x.mul(60897409375n).n.toString()),quotientDenominator:'60897409375',rows:rows.map(x=>({...x,F:x.F.str()})),eta:eta.str(),L:L.str(),exterior:ext.str(),exactConditionalUpper:B.str(),rounded:rounded.str(),reportedComparator:compare.str(),strictMargin:compare.sub(B).str(),tangentControl:tangent.str(),controls:3,scope:'Unconditional integrand inequality; conditional exterior and density on existing geometry and common crop. No fresh common crop signs, native receipt, or complete theorem.'};
}
if(typeof module!=='undefined'){module.exports=audit;if(require.main===module)console.log(JSON.stringify(audit(),null,2));}
