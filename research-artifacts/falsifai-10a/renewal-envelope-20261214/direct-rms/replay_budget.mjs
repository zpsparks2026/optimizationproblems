function compute(data) {
 const S=10n**30n, zero=[0n,0n], one=[S,S];
 const floor=(n,d)=>{if(d<=0n)throw Error("denominator");return n>=0n?n/d:-((-n+d-1n)/d)};
 const ceil=(n,d)=>-floor(-n,d), min=(...v)=>v.reduce((a,b)=>a<b?a:b),max=(...v)=>v.reduce((a,b)=>a>b?a:b),abs=x=>x<0n?-x:x;
 const rat=(n,d=1n)=>[floor(n*S,d),ceil(n*S,d)], add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(min(...x),S),ceil(max(...x),S)]},div=(a,b)=>{if(b[0]<=0n)throw Error("division");return mul(a,[floor(S*S,b[1]),ceil(S*S,b[0])])};
 const pow=(a,k)=>{let z=one;while(k>0){if(k%2)z=mul(z,a);k=Math.floor(k/2);if(k)a=mul(a,a)}return z;};
 const sq=a=>a[0]>=0n?mul(a,a):a[1]<=0n?mul([-a[1],-a[0]],[-a[1],-a[0]]):[0n,ceil(max(a[0]**2n,a[1]**2n),S)];
 const fact=n=>{let z=1n;for(let k=2;k<=n;k++)z*=BigInt(k);return z;};
 function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
 function dy(s){let [m,e]=s.toLowerCase().split("p"),sg=m[0]==="-"?-1n:1n;let [l,h=""]=m.replace(/^[-+]?0x/,"").split(".");let k=Number(e)-4*h.length,v=sg*BigInt("0x"+l+h);return k>=0?rat(v<<BigInt(k)):rat(v,1n<<BigInt(-k));}
 function check(ok,label){if(!ok)throw Error(label);}
 const P=data.physical.P;check(data.physical.Q["1"]==="-1"&&Object.keys(data.physical.Q).length===1,"Q");let N=0n,D=1n;function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}for(let [k,v] of Object.entries(P)){check(+k>=1&&+k<=181&&+k%2===1,"P degree");let [ns,ds="1"]=v.split("/"),n=BigInt(ns),d=BigInt(ds);check(d>0n,"P denominator");N=N*d+abs(n)*D;D*=d;let g=gcd(N,D);N/=g;D/=g;}check(N===D,"exact P norm");
 const a=data.eng1_p181.coefficients_hex,b=data.eng2_p181.coefficients_hex;check(a.length===1604&&b.length===1604,"head count");const error=rat(2n,10n**15n)[1];let head=0n,d1,neg=[];
 for(let k=0;k<a.length;k++){let [l,u]=a[k].map(dy),[v,w]=b[k].map(dy);check(l[1]<=u[0]||l[0]===u[0]&&l[1]===u[1],"endpoint 1");check(v[1]<=w[0]||v[0]===w[0]&&v[1]===w[1],"endpoint 2");check(max(l[1],v[1])<=min(u[0],w[0])||l[0]===u[0]&&v[0]===w[0]&&l[0]===v[0],"overlap "+k);let lo=min(l[0],v[0]),hi=max(u[1],w[1]);if(k%2===0){check(lo===0n&&hi===0n,"parity");continue;}if(k===1){head=lo;d1=[lo-error,hi+error];continue;}head-=max(abs(lo),abs(hi));if(-hi>error)neg.push([k,-hi-error]);}head-=error;
 let panels=data.tail.intervals;check(panels.length===2048,"panel count");let sum=0n;for(let i=0;i<panels.length;i++){let v=panels[i];check(v.interval===i,"panel index");let {m,r,e}=v.fourth_derivative_upper;check(BigInt(r)>=0n,"radius");let n=BigInt(m)+BigInt(r),ex=e+30;check(n>=0n,"panel positive");let u=ex>=0?n*10n**BigInt(ex):ceil(n,10n**BigInt(-ex));sum+=u*u;}
 let c4=isqrt(ceil(sum,2048n))+1n;check(c4*1024n<847012311n*S,"parent RMS cap");const tail=c=>isqrt(ceil(c*c,14n*1604n**7n))+1n;
 let gParent=head-tail(c4),gBisect=head-tail(824519n*S);
 function atanInv(n,d=1n){const x=rat(d,n),x2=sq(x);check(x[1]<S,"atan domain");let t=x,a=zero;for(let j=0;j<64;j++){let z=div(t,rat(BigInt(2*j+1)));a=j%2?sub(a,z):add(a,z);t=mul(t,x2);}return [a[0],a[1]+div(t,rat(129n))[1]];}
 const pi=sub(mul(rat(16n),atanInv(5n)),mul(rat(4n),atanInv(239n)));
 function renewal(sN,sD,pN,pD,g){let s=rat(sN,sD),p=rat(pN,pD),s2=sq(s),r=div(s2,add(one,s2)),lambda=div(add(one,s2),rat(2n)),r2=sq(r);
 let term=r,asin=zero,terms=[r];for(let j=0;j<512;j++){asin=add(asin,term);term=mul(term,mul(r2,rat(BigInt((2*j+1)**2),BigInt(2*(j+1)*(2*j+3)))));terms.push(term);}asin=[asin[0],asin[1]+div(term,sub(one,r2))[1]];
 let b=div(mul(rat(2n),atanInv(sN,sD)),pi),c0=sq(b),c=sub(add(div(mul(rat(2n),asin),pi),mul(rat(2n),b)),one);
 check(c[0]>0n&&c[1]<S,"c range");let x=div(add(mul(sub(one,p),d1),mul(p,r)),sub(one,mul(p,c0)));
 let M=0n,used=0,full=0;for(let [k,A] of neg){let j=(k-1)/2;if(j>=512)continue;let h=terms[j];if(j<=31){let n=2*j-1,B=zero;for(let l=0;l<j;l++){let t=div(rat(fact(n)*fact(j-1-l),2n**BigInt(l)*fact(l)*fact(n-2*l)),pow(lambda,j-1-l));B=l%2?sub(B,t):add(B,t);}let C=div(mul(s2,sq(B)),mul(mul(sq(pi),sq(lambda)),rat(fact(2*j))));h=add(h,mul(x,C));}
 let l=mul(sub(one,p),[A,A])[0],v=mul(p,h)[0];check(l>=0n&&v>=0n,"nonnegative cancellation");M+=min(l,v);if(l<=v)full++;used++;}
 let J=add(mul(p,sub(sub(mul(rat(2n),r),asin),mul(mul(rat(2n),x),sub(c,c0)))),[2n*M,2n*M]);let W=div(add(mul(sub(one,p),[g,g]),J),sub(one,mul(p,c)));
 let K=div(pi,mul(rat(2n),[W[0],W[0]]));return {Wlower:W[0],Kupper:K[1],M,used,full,x,c0,c};}

 let energy=0n,energyTerms=0;
 for(let k=1;k<1604;k+=2){
   let [l,u]=a[k].map(dy),[v,w]=b[k].map(dy);
   let lo=min(l[0],v[0])-error,hi=max(u[1],w[1])+error;
   let m=lo>0n?lo:hi<0n?-hi:0n;
   if(m>0n){energy+=BigInt(k)**8n*m*m;energyTerms++;}
 }
 const tailEnergy=c=>{check(c*c>=energy,"inconsistent energy");return isqrt(ceil(c*c-energy,14n*1604n**7n))+1n;};
 const targetList=[["parent",17796685552n],["tight",17796685465n],["competitive_1.7796685599",17796685599n]];
 let budgets=[];
 for(let [name,target] of targetList){
   const passes=(c,subtract)=>renewal(159n,50n,8183n,10n**10n,head-(subtract?tailEnergy(c*S):tail(c*S))).Kupper*10000000000n<target*S;
   function find(subtract){let l=800000n,h=900000n;check(passes(l,subtract)&&!passes(h,subtract),"binary bracket");while(h-l>1n){let m=(l+h)/2n;if(passes(m,subtract))l=m;else h=m;}return {pass:l,fail:h};}
   let basic=find(false),improved=find(true);budgets.push({name,target,basic,improved,verifiedPassK:renewal(159n,50n,8183n,10n**10n,head-tailEnergy(improved.pass*S)).Kupper,failedK:renewal(159n,50n,8183n,10n**10n,head-tailEnergy(improved.fail*S)).Kupper});
 }
 return JSON.parse(JSON.stringify({S,energy,energyTerms,budgets,head,c4,baseTail:tail(c4),energyTail:tailEnergy(c4),parentK:renewal(159n,50n,8183n,10n**10n,head-tailEnergy(c4)).Kupper},(_,v)=>typeof v==="bigint"?v.toString():v));
}
// Node >=18; reads pinned public source bytes; refuses changed blob identity.
import {createHash} from "node:crypto";
const names=["eng1_p181","eng2_p181","tail","physical"];
const expected={"eng1_p181":"cc3c48376b87887d3dc40b27882af8cf54092ef0","eng2_p181":"451c5042befaf4e5eff96d778aa75af1d9beaa5b","tail":"958268fddb917f442a15c5e589ab45ce04d1d169","physical":"047483ec8440c8ce7e9f420874a43bdddf065df3"};
const base="https://raw.githubusercontent.com/math-optimization-problems/c10a-real-grothendieck-constant/ed68015ea7e61bdfcbac35adeb7af9b971d92245/upper-bound-exact/certificate/c10a_v2_";
const inputs=Object.fromEntries(await Promise.all(names.map(async n=>{const r=await fetch(base+n+".json");if(!r.ok)throw Error("source "+n);const bytes=Buffer.from(await r.arrayBuffer());const hash=createHash("sha1").update("blob "+bytes.length+"\0").update(bytes).digest("hex");if(hash!==expected[n])throw Error("source blob mismatch "+n);return [n,JSON.parse(bytes.toString("utf8"))];})));

console.log(JSON.stringify(compute(inputs),null,2));
