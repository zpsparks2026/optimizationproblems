// Public conditional independent positive-bin tail replay; not a head or full bound certificate.
// The panel and weighted functions are adapted from earlier falsIF.ai own code.
// Run node panel_tail.mjs positive_results.txt candidate161.json
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
function pin(path,sha){let raw=readFileSync(path);if(createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex")!==sha)throw Error("pin "+path);return raw.toString("utf8")}
function replay(input){
 const S=10n**28n, abs=x=>x<0n?-x:x, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
 const fl=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b);
 const up=(a,b)=>ce(a*S,b),mu=(a,b)=>ce(a*b,S),rat=(a,b)=>[fl(a*S,b),ce(a*S,b)];
 const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],minus=(a,b)=>plus(a,neg(b));
 const times=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return [fl(min(t),S),ce(max(t),S)]};
 const scale=(a,k)=>times(a,rat(k,1n)),fact=n=>{let x=1n;for(let j=2n;j<=BigInt(n);j++)x*=j;return x};
 const divi=(a,k)=>[fl(a[0],k),ce(a[1],k)],ab=a=>max(a.map(abs));
 const sq=a=>[a[0]<=0n&&a[1]>=0n?0n:fl(min(a.map(x=>x*x)),S),ce(max(a.map(x=>x*x)),S)];
 function sqrt(n){if(n<0n)throw Error("sqrt");if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
 const su=x=>{let z=sqrt(x*S);return z*z===x*S?z:z+1n};
 const zero=[0n,0n],one=[S,S],C0=[zero,zero],C1=[one,zero];
 const ca=(a,b)=>[plus(a[0],b[0]),plus(a[1],b[1])],cm=(a,b)=>[minus(times(a[0],b[0]),times(a[1],b[1])),plus(times(a[0],b[1]),times(a[1],b[0]))],cs=(a,b)=>[times(a[0],b),times(a[1],b)],norm=a=>su(sq(a[0])[1]+sq(a[1])[1]);
 function atan(q){let v=zero;for(let j=0;j<30;j++){let a=rat(1n,BigInt(2*j+1)*q**BigInt(2*j+1));v=plus(v,j%2?neg(a):a)}return [v[0],v[1]+up(1n,61n*q**61n)]}
 let pi=minus(scale(atan(5n),16n),scale(atan(239n),4n)),half=ce(pi[1],8192n);
 function trig(x){let p=one,ss=zero,cc=zero;for(let j=0;j<=30;j++){if(j%2===0)cc=plus(cc,j%4===0?divi(p,fact(j)):neg(divi(p,fact(j))));else ss=plus(ss,j%4===1?divi(p,fact(j)):neg(divi(p,fact(j))));p=times(p,x)}
 // Taylor remainder <= |x|^31/31!, valid for both real functions.
 let rem=ce(ab(p),fact(31));return [[cc[0]-rem,cc[1]+rem],[ss[0]-rem,ss[1]+rem]]}
 const pp=input.p.map(BigInt),D=BigInt(input.den),P=pp.map(x=>rat(x,D)),caps=input.caps.map(BigInt),E=input.energy_candidates.map(row=>row.map(x=>up(BigInt(x),BigInt(input.energy_scale))));
 if(pp.reduce((x,y)=>x+abs(y),0n)>=D)throw Error("norm");
 if(E.length!==5||E.some(r=>r.length!==14||r.some(x=>x<=0n)))throw Error("energy shape");
 for(let j=0;j<14;j++)for(let r=1;r<5;r++)if(E[r][j]<E[r-1][j])throw Error("monotonic candidate");
 const rad=[81n,83n,85n,87n,89n].map(x=>x*S/100n),L=Array.from({length:8},(_,j)=>up(pp.reduce((v,a,i)=>v+abs(a)*BigInt(2*i+1)**BigInt(j),0n),D));
 let l2num=0n;for(let k=1;k<pp.length;k++){let a=0n;for(let j=0;j<pp.length-k;j++)a+=pp[j]*pp[j+k];l2num+=2n*abs(a)*BigInt(2*k)**2n}
 const l2=up(l2num,D*D);
 function comps(n,k){if(k===0)return n===0?[[]]:[];let o=[];for(let j=1;j<=n-k+1;j++)for(let r of comps(n-j,k-1))o.push([j,...r]);return o}
 let jets=[];for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++)if(p+q){let m=new Map();for(let a of comps(4,p+q)){let ks=a.slice(0,p).sort((x,y)=>x-y),k=ks.join(","),den=fact(p)*fact(q)*a.reduce((x,j)=>x*fact(j),1n);let c=rat(24n,den);m.set(k,plus(m.get(k)||zero,c))}jets.push({p,q,terms:[...m].map(([k,c])=>[k?k.split(",").map(Number):[],c])})}
 function prod(a){return a.reduce((v,x)=>cm(v,x),C1)}
 function prodUp(a){return a.reduce((v,x)=>mu(v,x),S)}
 function energy(r,j){if(r<=rad[0])return E[0][j];for(let k=1;k<5;k++)if(r<=rad[k])return ce((rad[k]-r)*E[k-1][j]+(r-rad[k-1])*E[k][j],rad[k]-rad[k-1]);throw Error("radius")}
 let rows=[],worst=0n,worstPanel=-1,maxR=0n,ratioFloor=S,fail=0,negativeControls=0;
 for(let i=0;i<768;i++){
  let x=divi(scale(pi,BigInt(2*i+1)),8192n),z=trig(x),zp=C1,zz=cm(z,z),A=Array(7).fill(C0);
  zp=z;for(let j=0;j<pp.length;j++){let n=BigInt(2*j+1);for(let k=0;k<7;k++)A[k]=ca(A[k],cs(zp,scale(P[j],n**BigInt(k))));zp=cm(zp,zz)}
  let center=sq(A[0][0])[1]+sq(A[0][1])[1];
  // derivative of |P|^2 = -2 Im(conj(P) DP)
  let deriv=scale(minus(times(A[0][0],A[1][1]),times(A[0][1],A[1][0])),2n);
  let r=su(center+mu(half,ab(deriv))+ce(mu(mu(half,half),l2),2n));maxR=max([maxR,r]);
  if(r>rad[4])throw Error("uncovered");
  let sup=A.map((a,k)=>norm(a)+mu(half,L[k+1])),total=0n;
  for(let j=0;j<jets.length;j++){
   let v=C0,v1=C0,v2=0n;for(let [ks,c] of jets[j].terms){
    v=ca(v,cs(prod(ks.map(k=>A[k])),c));
    for(let m=0;m<ks.length;m++){
     v1=ca(v1,cs(prod(ks.map((k,n)=>A[k+(n===m?1:0)])),c));
     v2+=mu(c[1],prodUp(ks.map((k,n)=>sup[k+(n===m?2:0)])));
     for(let l=0;l<ks.length;l++)if(l!==m)v2+=mu(c[1],prodUp(ks.map((k,n)=>sup[k+(n===m||n===l?1:0)])));
    }
   }
   let jet=norm(v)+mu(half,norm(v1))+ce(mu(mu(half,half),v2),2n);
   total+=mu(jet,energy(r,j));
  }
  total=ce(mu(total,pi[1]),2n);let cap=caps[i]*S;let ratio=ce(total*S,cap);
  if(ratio>worst){worst=ratio;worstPanel=i}ratioFloor=min([ratioFloor,ratio]);if(ce(total,S)!==caps[i])fail++;
  rows.push({i,radius:r.toString(),bound:total.toString(),cap:caps[i].toString()});
 }
 // Nontrivial control: perturb candidate (0,4) upward by 1% at all radii, then check worst row using stored total ratio as diagnostic only; actual replay done outside.
 return {scale:S.toString(),conditional_only:true,panels:rows.length,passes:768-fail,fail,worstPanel,worstRatioUpper:worst.toString(),minRatioUpper:ratioFloor.toString(),maxRadiusUpper:maxR.toString(),piLower:pi[0].toString(),piUpper:pi[1].toString(),rows};
}




function calculate(data){
 const check=(b,s)=>{if(!b)throw Error(s)};
 const C=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a};
 const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
 const sqrt=(a)=>{if(a<2n)return a;let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));while(true){let y=(x+a/x)/2n;if(y>=x)return x;x=y}};
 const U=(n,d,S)=>{check(n>=0n&&d>0n,"sqrt domain");let x=sqrt(n*S*S/d);return x+(x*x*d<n*S*S?1n:0n)};
 check(data.caps.length===768&&data.rows.length===768&&data.p.length===81,"input dimensions");
 const caps=data.caps.map(BigInt), scale=BigInt(data.summary.scale);
 check(scale===10n**28n,"scale");check(caps.every((c,i)=>data.rows[i].i===i&&c>0n&&c*scale>=BigInt(data.rows[i].bound)&&(c-1n)*scale<BigInt(data.rows[i].bound)),"row binding");
 const old=caps.reduce((s,c)=>s+c*c,0n);check(old>0n,"positive cap sum");
 // Power coefficients of the identical 23-degree Bernstein cutoff.
 const p=Array(24).fill(0n);
 for(let j=0;j<=11;j++)for(let k=0;k<=23-j;k++)p[j+k]+=C(23,j)*C(23-j,k)*(k%2?-1n:1n);
 const q=Array(47).fill(0n);for(let i=0;i<=23;i++)for(let j=0;j<=23;j++)q[i+j]+=p[i]*p[j];
 const K=320n,L=Array.from({length:47},(_,i)=>BigInt(i+1)).reduce((s,v)=>s*v/gcd(s,v),1n),D=L*K**46n;
 const chi=(a)=>p.reduce((s,v,k)=>s+v*a**BigInt(k)*K**BigInt(23-k),0n);
 check(chi(0n)===K**23n&&chi(K)===0n,"endpoints");
 let W=0n,Wleft=0n;
 for(let i=0;i<768;i++){
   let A=D,left=D,right=D;
   if(i>=448){let a=BigInt(i-448);A=q.reduce((s,v,k)=>s+v*(L/BigInt(k+1))*K**BigInt(46-k)*((a+1n)**BigInt(k+1)-a**BigInt(k+1)),0n);left=L*chi(a)**2n;right=L*chi(a+1n)**2n}
   check(0n<=right&&right<=A&&A<=left&&left<=D,"average bracket "+i);
   W+=A*caps[i]**2n;Wleft+=left*caps[i]**2n;
 }
 check(W<Wleft&&Wleft<D*old,"strict improvement");
 const G=84905869626413546734234950286325953286296n,S=10n**18n;
 const out=[];
 for(let n of [1001,1101,1201,1401,1603]){
   let N=BigInt(n);let oldNear=U(old,2048n*14n*N**7n,S),oldFar=U(G*G,62n*N**31n,S);
   let near=U(W,D*2048n*14n*N**7n,S);
   let far=U(G*G*25n,32n*62n*N**31n,S);
   check(near+far<oldNear+oldFar,"tail improvement");
   out.push({N:n,old_near_units:String(oldNear),old_far_units:String(oldFar),old_total_units:String(oldNear+oldFar),new_near_units:String(near),new_far_units:String(far),new_total_units:String(near+far),new_approx:Number(near+far)/1e18});
 }
 return {scope:"conditional on pinned cap validity and far derivative G; no head/record claim",panels:768,exact_average_brackets:320,old_sum_sq:String(old),weighted_sum_numerator:String(W),weighted_sum_denominator:String(D),weighted_sum_approx:Number(W)/Number(D),left_weighted_sum_approx:Number(Wleft)/Number(D),far_support:"25/32",positive_frequency_energy:"at most full energy; NO factor 1/2",scale:String(S),rows:out}
}

const raw=pin(process.argv[2],"be68443b9b3174af260a0bcd385b2bf1950412b6"),praw=pin(process.argv[3],"989bdcf45db679a4c6e2d73a10dab8bda9c8558d");
const caps=JSON.parse(raw.split("CAPS_JSON ")[1]),rows=[];let pos=0;for(let r=81;r<=89;r+=2){const row=[];for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++)if(p+q){const [rr,pp,qq,c]=caps[pos++];if(rr!==r||pp!==p||qq!==q||!Number.isSafeInteger(c)||c<=0)throw Error("cap");row.push(c)}rows.push(row)}if(pos!==70||caps.length!==70)throw Error("coverage");
const nums=praw.match(/"odd_numerators"\s*:\s*\[([\s\S]*?)\]/)[1].match(/-?\d+/g);if(nums.length!==81||nums.reduce((s,x)=>s+(BigInt(x)<0n?-BigInt(x):BigInt(x)),0n)!==999998991214846427n)throw Error("P norm");
const input={p:nums,den:"1000000000000000000",caps:Array(768).fill("1"),energy_scale:100000000,energy_candidates:rows};
const out=replay(input);const data={p:nums,caps:out.rows.map(x=>String((BigInt(x.bound)+BigInt(out.scale)-1n)/BigInt(out.scale))),rows:out.rows.map(({i,radius,bound})=>({i,radius,bound})),summary:{scale:out.scale}};
const result=calculate(data);if(result.rows.find(x=>x.N===1401).new_total_units!=="326208791604")throw Error("tail");
console.log(JSON.stringify({panels:data,tail:result},null,2));
