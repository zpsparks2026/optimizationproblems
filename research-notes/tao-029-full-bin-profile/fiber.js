'use strict';
module.exports=(function engine(){
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n};
 class Q {constructor(a,b=1n){if(a instanceof Q){this.n=a.n;this.d=a.d;return}if(typeof a==="string"&&a.includes("/"))[a,b]=a.split("/");a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.n=a/g;this.d=b/g}add(y){y=q(y);return new Q(this.n*y.d+y.n*this.d,this.d*y.d)}neg(){return q(-this.n,this.d)}sub(y){return this.add(q(y).neg())}mul(y){y=q(y);return q(this.n*y.n,this.d*y.d)}div(y){y=q(y);return q(this.n*y.d,this.d*y.n)}cmp(y){y=q(y);let z=this.n*y.d-y.n*this.d;return z<0n?-1:z>0n?1:0}pow(n){return q(this.n**BigInt(n),this.d**BigInt(n))}toString(){return `${this.n}/${this.d}`}}
 const q=(x,d)=>x instanceof Q?x:new Q(x,d),Z=q(0),O=q(1),min=(x,y)=>x.cmp(y)<=0?x:y,sum=a=>a.reduce((s,t)=>s.add(t),Z),ck=(c,m)=>{if(!c)throw Error(m)};
 function choose(n,k){if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}
 const P=[[O],[Z,O]];
 for(let k=1;k<12;k++){let a=Array(k+2).fill(Z);P[k].forEach((v,i)=>a[i+1]=a[i+1].add(v.mul(q(2*k+3,k+3))));P[k-1].forEach((v,i)=>a[i]=a[i].sub(v.mul(q(k,k+3))));P.push(a)}
 function bern(p,l,r){let n=p.length-1,w=r.sub(l),v=p.map((_,i)=>sum(p.slice(i).map((c,j)=>c.mul(choose(i+j,i)).mul(l.pow(j)).mul(w.pow(i)))));return v.map((_,k)=>sum(v.slice(0,k+1).map((c,i)=>c.mul(q(choose(k,i),choose(n,i))))))}
 function split(v){let L=[v[0]],R=[v.at(-1)];while(v.length>1){v=v.slice(0,-1).map((x,i)=>x.add(v[i+1]).div(2));L.push(v[0]);R.push(v.at(-1))}return [L,R.reverse()]}
 function verifyPoly(p,l,r){ck(l.cmp(r)<=0,"interval order");let stack=[[bern(p,l,r),0]],leaves=0,coeff=0;while(stack.length){let [v,d]=stack.pop();if(v.every(x=>x.cmp(0)>=0)){leaves++;coeff+=v.length;continue}ck(v[0].cmp(0)>=0&&v.at(-1).cmp(0)>=0&&d<20,"unverified positivity");for(let t of split(v))stack.push([t,d+1]);}return {leaves,coeff}}
 const thresholds=[8624,870,900,950,970,990,995,1000],cutPoint=t=>t===8624?q(-4312,5000):q(-t,1000),globalU=q("75404499/6250000");
 function certify(c0,cs,weights){let poly=Array(13).fill(Z);poly[0]=c0;for(let [k,c]of [[2,O],...cs]){ck(c.cmp(0)>=0,"negative harmonic coefficient");P[k].forEach((v,i)=>poly[i]=poly[i].sub(c.mul(v)))}
 let ww=Array(8).fill(Z);for(let [t,w]of weights){let i=thresholds.indexOf(t);ck(i>=0&&w.cmp(0)>=0,"invalid threshold/weight");ww[i]=ww[i].add(w)}
 let cuts=[q(-1),...thresholds.slice(0,-1).map(cutPoint).sort((a,b)=>a.cmp(b)),q(1,2)],leaves=0,coeff=0;
 for(let i=0;i+1<cuts.length;i++){let l=cuts[i],r=cuts[i+1],sample=l.add(r).div(2),pen=sum(ww.filter((_,j)=>sample.cmp(cutPoint(thresholds[j]))<=0)),p=poly.slice();p[0]=p[0].sub(pen.mul(q(5,8)));let v=verifyPoly(p,l,r);leaves+=v.leaves;coeff+=v.coeff}
 for(let l of cuts){let pen=sum(ww.filter((_,j)=>l.cmp(cutPoint(thresholds[j]))<=0));let val=poly.reduceRight((s,c)=>s.mul(l).add(c),Z);ck(val.cmp(pen.mul(q(5,8)))>=0,"threshold singleton positivity")}
 let U=q(172,5).mul(O.add(c0.mul(42)).add(sum(cs.map(x=>x[1]))));return {U,ww,leaves,coeff}}
 function buildCuts(bundle){let {inherited:input,weak}=bundle;let out=[];const c0=q("-209161/2000000"),cs=[[1,q("597217/1250000")],[3,q("13814619/10000000")],[4,q("11267013/10000000")],[5,q("6105683/10000000")],[9,q("293189/2000000")]];
 let old=[q("7/200"),q("41/500"),q("1/4"),q("73/200"),q("13/25"),q("13/25"),q("77/125")];out.push(certify(c0,cs,old.map((v,i)=>[thresholds[i+1],v.sub(i?old[i-1]:Z)])));ck(out[0].U.cmp(globalU)===0,"base cap"); 
 ck(input.single.length===12&&input.joint.length===38,"missing inherited cuts");
 for(let row of input.single){let [t,m,c,w,...a]=row;out.push(certify(q(c,100000000),[1,3,4,5,9,10].map((k,i)=>[k,q(a[i],100000000)]),[[t,q(w,100000000)]]))}
 for(let row of input.joint){let [t,u,m,n,c,w,v,...a]=row;out.push(certify(q(c,100000000),[1,3,4,5,6,7,8,9,10,11,12].map((k,i)=>[k,q(a[i],100000000)]),[[t,q(w,100000000)],[u,q(v,100000000)]]))}
 ck(out.some(x=>x.ww[5].cmp(0)>0&&x.U.cmp(x.ww[5].mul(20))<0),"C<=19 not proved");ck(weak.den===100000000&&JSON.stringify(weak.degrees)===JSON.stringify([1,3,4,5,6,7,8,9,10,11,12])&&weak.rows.length===36,"invalid weak rows");
 for(let row of weak.rows){ck(row.length===15&&row.every(Number.isSafeInteger),"invalid weak row");out.push(certify(q(row[0],100000000),weak.degrees.map((k,i)=>[k,q(row[i+1],100000000)]),[[8624,q(row[12],100000000)],[870,q(row[13],100000000)],[990,q(row[14],100000000)]]))}return out}
 return {buildCuts};
})();
