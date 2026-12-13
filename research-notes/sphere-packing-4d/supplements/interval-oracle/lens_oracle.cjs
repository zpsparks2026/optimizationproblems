"use strict";
function auditLens(bundle){
 const S=new Function(bundle.split("// Independently authored adapter")[0]+"\nreturn SOURCE;")().pairSrc;
 function chunk(a,b){const i=S.indexOf(a),j=S.indexOf(b,i+1);if(i<0||j<0)throw Error("anchor "+a);return S.slice(i,j)}
 const v=new Function(chunk("const assert=","const lo=cert.lo")+chunk("const P=1n<<96n","const highCaps=")+chunk("const geometry=","const n=17")+ "\nreturn {P,piLower,grad};")();
 const P=v.P,abs=x=>x<0n?-x:x;
 function gcd(x,y){x=abs(x);y=abs(y);while(y){const t=x%y;x=y;y=t}return x||1n}
 const lcm=(x,y)=>x/gcd(x,y)*y;
 function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(!d)throw Error("zero");const g=gcd(n,d);return [n/g,d/g]}
 const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),str=a=>a.join("/"),approx=a=>{const D=10n**55n,n=a[0]*D,d=a[1],f=n/d-(n%d<0n?1n:0n),c=-((-n)/d-((-n)%d<0n?1n:0n));return [f.toString(),c.toString()]};
 const mn=a=>a.reduce((x,y)=>cmp(x,y)<=0?x:y),mx=a=>a.reduce((x,y)=>cmp(x,y)>=0?x:y);
 const I=x=>[x,x],plus=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],minus=(a,b)=>[sub(a[0],b[1]),sub(a[1],b[0])],times=(a,b)=>{const z=a.flatMap(x=>b.map(y=>mul(x,y)));return [mn(z),mx(z)]},over=(a,b)=>{if(cmp(b[0],Q(0))<=0&&cmp(b[1],Q(0))>=0)throw Error("zero interval");const z=a.flatMap(x=>b.map(y=>div(x,y)));return [mn(z),mx(z)]};
 function atan(x,N){let s=Q(0),power=x,x2=mul(x,x);for(let i=0;i<N;i++){const t=div(power,Q(2*i+1));s=add(s,i%2?neg(t):t);power=mul(power,x2)}const t=div(power,Q(2*N+1)),e=add(s,N%2?neg(t):t);return [mn([s,e]),mx([s,e])]}
 const a=atan(Q(1,5),80),b=atan(Q(1,239),80),pi=[sub(mul(Q(16),a[0]),mul(Q(4),b[1])),sub(mul(Q(16),a[1]),mul(Q(4),b[0]))];
 function root(x){const D=10n**45n,N=x[0]*D*D;let l=0n,u=D+1n;while(u*u*x[1]<=N)u*=2n;while(l+1n<u){let m=(l+u)/2n;if(m*m*x[1]<=N)l=m;else u=m}return [Q(l,D),Q(u,D)]}
 function choose(n,k){let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v}
 let checks=0;function req(x,s){if(!x)throw Error(s);checks++}
 const pairs=[[20000,20000,5000],[20000,20000,4000],[20000,20000,3334],[20000,20161,5000],[20161,20161,5000],[20000,21000,5200],[20000,22403,5500],[20000,23004,5700],[20161,22000,5500],[20000,20000,5100],[20000,20161,5150],[20000,22403,5650]];
 let rows=[],controls=0;
 for(const row of pairs){
 const [d,e,u]=row.map(x=>Q(x,10000)),h=div(d,Q(2)),k=div(e,Q(2)),D=sub(Q(1),pow(u,2)),R=Q(3,2),L=sub(R,div(sub(add(pow(h,2),pow(k,2)),mul(Q(2),mul(u,mul(h,k)))),D));
 const p=div(mul(Q(2),sub(h,mul(u,k))),D),q=div(mul(Q(2),sub(k,mul(u,h))),D);
 const src=v.piLower(d,e,u);
 if(cmp(L,Q(0))<=0){req(src===0n,"disjoint");rows.push({row,disjoint:true});continue}
 req(cmp(p,Q(0))>0&&cmp(q,Q(0))>0,"positive slope");
 const A=div(L,mul(D,pow(p,2))),B=div(L,mul(D,pow(q,2))),C=div(mul(mul(Q(2),u),L),mul(D,mul(p,q)));
 const max=mx([A,B]);req(cmp(max,Q(1,4))<0,"series convergence");
 const coeff=[B,neg(add(mul(Q(2),B),C)),add(add(A,B),C)],den=coeff.reduce((z,x)=>lcm(z,x[1]),1n),ints=coeff.map(x=>x[0]*(den/x[1]));
 // F(r)=1/6+sum_{n>=1} (-1)^n binom(2n+2,n-1)/(n(2n+2)) r^n
 const N=cmp(max,Q(1,7))<=0?159:319;let poly=[1n],denPower=1n,sum=Q(1,6),lo=null,hi=null,integralLCM=1n;
 for(let n=1;n<=N+1;n++){
  const next=Array(poly.length+2).fill(0n);for(let j=0;j<poly.length;j++)for(let k=0;k<3;k++)next[j+k]+=poly[j]*ints[k];poly=next;denPower*=den;
  integralLCM=lcm(lcm(integralLCM,BigInt(2*n)),BigInt(2*n+1));
  let momentNum=0n;for(let j=0;j<poly.length;j++)momentNum+=poly[j]*(integralLCM/BigInt(j+1));
  const moment=Q(momentNum,denPower*integralLCM);req(cmp(moment,Q(0))>=0&&cmp(moment,pow(max,n))<=0,"moment envelope");
  const term=mul(Q(choose(2*n+2,n-1),BigInt(n)*BigInt(2*n+2)),moment);sum=add(sum,n%2?neg(term):term);
  if(n===N)lo=sum;if(n===N+1)hi=sum;
 }
 req(cmp(lo,Q(0))>0&&cmp(lo,hi)<0,"series interval");
 const coeffVol=over(I(pow(L,3)),times(I(mul(p,q)),root(D))),bound=times(times(pi,coeffVol),[lo,hi]);
 req(cmp(Q(src,P),bound[0])<=0,"source lower vs independent lower");
 req(src>0n,"positive lens");
 const sourceGrad=v.grad(d,d,e,e,u,u);req(sourceGrad!==null,"point gradient");
 function deriv(h,k){const x=sub(R,pow(h,2)),y=sub(k,mul(u,h)),t=root(mul(D,x));const cubic=times(times(t,t),t);const integ=minus(times(I(x),minus(t,I(y))),over(minus(cubic,I(pow(y,3))),I(mul(Q(3),D))));return times(over(pi,times(I(Q(2)),root(D))),integ)}
 const ds=[deriv(h,k),deriv(k,h),times(over(pi,times(I(Q(4)),root(D))),I(pow(L,2)))];
 for(let j=0;j<3;j++)req(cmp(Q(sourceGrad[j],P),ds[j][0])<=0,"source derivative lower");
 // A deliberate upward perturbation must lie outside the independent upper bound.
 req(cmp(add(Q(src,P),Q(1,10n**12n)),bound[1])>0,"inflated lens control");controls++;
 const physical=cmp(u,div(sub(add(pow(d,2),pow(e,2)),Q(4)),mul(Q(2),mul(d,e))))<=0;
 const floor=Q(src,P);
 rows.push({row,physical,N,rmax:str(max),source_lower:str(floor),oracle_lower_scaled_1e55:approx(bound[0]),oracle_upper_scaled_1e55:approx(bound[1]),source_gap_scaled_1e55:approx(sub(bound[0],floor)),oracle_width_scaled_1e55:approx(sub(bound[1],bound[0])),gradient_lower:sourceGrad.map(z=>str(Q(z,P)))});
 }
 return {checks,controls,rows,scope:"actual source point lower and derivative enclosures against independent exact excess-coordinate lens integrals; not full subdivision, native execution, or standalone checkout"};
}
if(typeof module!=="undefined") module.exports=auditLens;
if(typeof require!=="undefined"&&require.main===module){const fs=require('fs'),crypto=require('crypto'),x=fs.readFileSync(process.argv[2]);const h=crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex');if(h!=='c022c6829a35a586792737948198ed59fa2ff5f3')throw Error('source pin');console.log(JSON.stringify(auditLens(x.toString('utf8')),null,2));}
