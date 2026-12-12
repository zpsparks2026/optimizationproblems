// GPT-6.2 / Zach Sparks, falsIF.ai. Conditional changed-P panel replay.
// Adapted from our panel_bridge.mjs blob 1baaee0f8c0f3409fc25cddc67e439b672824e44.
// Old cap matches are diagnostic only. Same-f energies are separate hypotheses.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
function buildInput(gate, energyText, allowance){
 if(!Array.isArray(gate.p)||gate.p.length!==81||!Array.isArray(gate.caps)||gate.caps.length!==768)throw Error("gate dimensions");
 const pairs=gate.p.map(s=>{if(typeof s!=="string"||! /^-?\d+\/\d+$/.test(s))throw Error("rational input");return s.split("/")});
 const den=pairs[0][1],p=pairs.map(x=>{if(x[1]!==den)throw Error("common denominator");return x[0]});
 if(BigInt(den)<=0n||gate.caps.some(x=>typeof x!=="string"||! /^\d+$/.test(x)||BigInt(x)<=0n))throw Error("positive inputs");
 const caps=gate.caps;
 const ar=new Map(),em=new Map(),S=2n**80n;
 if(allowance.bits!==384||BigInt(allowance.scale)!==2n**384n||allowance.rows.length!==70)throw Error("analytic allowance profile");
 for(const x of allowance.rows){
 const k=[x.r,x.p,x.q].join(","), v=BigInt(x.upper), parts=[x.spatial,x.frequency,x.translate].map(BigInt);
 if(x.pass!==true||ar.has(k)||v<0n||parts.some(z=>z<0n))throw Error("allowance");
 const sum=parts.reduce((m,n)=>m+n,0n), conservative=v>sum?v:sum;
 if(conservative*10n**16n>=BigInt(allowance.scale))throw Error("allowance ceiling");
 ar.set(k,conservative.toString());
 }
 for(const line of energyText.trim().split("\n")){if(line.startsWith("r\t"))continue;const fields=line.trim().split(/\s+/);if(fields.length!==8)throw Error("energy fields");const [r,p,q,c,l,h,pa,adv]=fields.map(BigInt),k=[r,p,q].join(",");
 if(em.has(k)||!ar.has(k)||c<=0n||l<=0n||l>h||h*10n**8n>=c*S||l*10n**12n<=c*9998n*S||pa!==1n||adv!==1n)throw Error("energy bound "+k);
 const B=2n**384n,D=10n**8n,u=BigInt(ar.get(k));
 if(c*S*B-h*D*B-u*D*S<=0n)throw Error('combined energy+allowance '+k);
 em.set(k,c.toString());}
 const E=[];for(let r=81;r<=89;r+=2){let row=[];for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++)if(p+q){const k=[r,p,q].join(",");if(!em.has(k))throw Error("missing "+k);row.push(em.get(k))}E.push(row)}
 if(em.size!==70||ar.size!==70)throw Error("coverage");
 return {p,den,caps,energy_scale:100000000,energy_candidates:E};
}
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



const [g,e,a,p]=process.argv.slice(2);
if(!g||!e||!a||!p)throw Error('usage: node near_replay.mjs gate_input.json fresh_all70.tsv FRESH_ANALYTIC_ALLOWANCE.json candidate161.json');
function pin(path,sha){const raw=readFileSync(path);if(createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex')!==sha)throw Error('pinned blob mismatch '+path);return raw.toString('utf8');}
const gate=JSON.parse(pin(g,'9420e0247d760b1b8afef48d1e40f041417590c6'));
const raw=pin(p,'989bdcf45db679a4c6e2d73a10dab8bda9c8558d');
const nums=raw.match(/"odd_numerators"\s*:\s*\[([\s\S]*?)\]/)[1].match(/-?\d+/g);
if(nums.length!==81||nums.reduce((s,x)=>s+(BigInt(x)<0n?-BigInt(x):BigInt(x)),0n)!==999998991214846427n)throw Error('exact candidate mismatch');
gate.p=nums.map(x=>x+'/1000000000000000000');
const out=replay(buildInput(gate,pin(e,'81846e984b1c2f2a72be554a9899988bc96b775d'),JSON.parse(pin(a,'8ed6c8ee21080cc6670bd18af07d62c13dc45c91'))));
const caps=out.rows.map(x=>((BigInt(x.bound)+BigInt(out.scale)-1n)/BigInt(out.scale)).toString());
const sq=caps.reduce((s,v)=>s+BigInt(v)**2n,0n);
if(caps.length!==768||sq!==28200371270042n)throw Error('changed-P exact panel sum mismatch');
console.log(JSON.stringify({p:gate.p,caps,rows:out.rows.map(({i,radius,bound})=>({i,radius,bound})),scope:'conditional only: supplied energy bounds'},null,2));
