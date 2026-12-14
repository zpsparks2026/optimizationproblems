// Exact fixed-point guard verifier. Run node guards.mjs /path/to/Du/upper-bound-exact
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
function verify(phys,tail){
 const S=10n**30n;
 const chk=(x,m)=>{if(!x)throw Error(m)};
 const fd=(a,b)=>{chk(b>0n,"denominator");return a>=0n?a/b:-((-a+b-1n)/b)};
 const cd=(a,b)=>-fd(-a,b);
 const min=(...a)=>a.reduce((x,y)=>x<y?x:y),max=(...a)=>a.reduce((x,y)=>x>y?x:y);
 const abs=x=>x<0n?-x:x;
 const I=x=>[x*S,x*S];
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fd(min(...z),S),cd(max(...z),S)]};
 const div=(a,b)=>[fd(a[0],b),cd(a[1],b)];
 const scale=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k];
 const absU=a=>max(abs(a[0]),abs(a[1]));
 function rat(s){const [a,b="1"]=s.split("/");return [BigInt(a),BigInt(b)]}
 function exact(s){let [a,b]=rat(s);chk(S%b===0n,"non-grid coefficient");return a*(S/b)}
 function atan(q){let a=[0n,0n];let z=q;for(let j=0;j<64;j++){let t=div(I(1n),BigInt(2*j+1)*z);a=add(a,j%2?neg(t):t);z*=q*q}return [a[0],a[1]+cd(S,129n*z)]}
 const pi=sub(scale(atan(5n),16n),scale(atan(239n),4n));
 chk(pi[0]>314159n*S/100000n && pi[1]<314160n*S/100000n,"pi");
 const coeff=Object.entries(phys.P).map(([n,v])=>[+n,exact(v)]).filter(x=>x[1]!==0n).sort((a,b)=>a[0]-b[0]);
 chk(coeff.length===80 && coeff.every(([n])=>n%2===1&&n<=181),"odd profile");
 chk(phys.dimension===4&&Object.keys(phys.Q).length===1&&phys.Q["1"]==="-1","Q");
 const norm=coeff.reduce((a,[n,v])=>a+abs(v),0n);
 chk(norm<=S,"norm");
 const a=coeff.find(x=>x[0]===1)[1],b=-coeff.find(x=>x[0]===3)[1];
 chk(a>0n&&b>0n,"sign anchors");
 let budget=b, gain=0n, used=[];
 for(let [n,v] of coeff){let m=BigInt((n-1)/2);if(m===0n||m===1n)continue;let s=m%2n?-1n:1n;if((v>0n?1n:-1n)===s)continue;let w=min(abs(v),budget/(m*m));if(w>0n){gain+=w;budget-=w*m*m;used.push([n,w.toString()])}}
 const globalLoss=4n*a*gain;
 const globSq=norm*norm-globalLoss;
 function isqrt(n){chk(n>=0n,"sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
 let globalR=isqrt(globSq)+1n;chk(globalR<S&&globalR*globalR>globSq,"global radius");
 function trig(t){let t2=mul(t,t),c=I(1n),cs=c,s=t,ss=s;for(let j=1;j<=20;j++){c=div(mul(c,t2),BigInt((2*j-1)*(2*j)));s=div(mul(s,t2),BigInt((2*j)*(2*j+1)));cs=add(cs,j%2?neg(c):c);ss=add(ss,j%2?neg(s):s)}let ct=div(mul(c,t2),41n*42n),st=div(mul(s,t2),42n*43n);return [[cs[0]-ct[1],cs[1]],[ss[0]-st[1],ss[1]]]}
 const cmul=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))];
 const L=coeff.reduce((a,[n,v])=>a+BigInt(n-1)*abs(v),0n), LP=L+norm;
 const m=tail.panels;
 chk(m===2048&&tail.intervals.length===m&&tail.radial_denominator===500,"panel schema");
 const h=div(pi,BigInt(4*m));
 const drift=mul([L,L],h)[1],driftP=mul([LP,LP],h)[1];
 let radial=0,density=0,failed=[],worstRad=null,worstDensity=null,worstQ=null;
 for(let k=0;k<m;k++){
  let row=tail.intervals[k];chk(row.interval===k&&row.primary_radius_denominator===500,"partition");
  let z=trig(scale(h,BigInt(2*k+1))),w=cmul(z,z),v=[I(1n),I(0n)],F=[I(0n),I(0n)],last=0;
  for(let [n,p] of coeff){let j=(n-1)/2;while(last<j){v=cmul(v,w);last++}F=[add(F[0],mul([p,p],v[0])),add(F[1],mul([p,p],v[1]))]}
  if(row.primary_radius_numerator!==null){let r=BigInt(row.primary_radius_numerator)*S/500n;chk(r>0n&&r<S,"radius");let x=absU(F[0]),y=absU(F[1]),avail=r-drift;let margin=avail>0n?avail*avail-x*x-y*y:-1n;
   if(margin<=0n)failed.push([k,"radial",margin.toString()]);else radial++;
   if(worstRad===null||margin<BigInt(worstRad[1]))worstRad=[k,margin.toString()];
  } else {let P=cmul(z,F),margin=S-absU(P[0])-driftP,qmargin=S-absU(z[0])-h[1];if(margin<=0n||qmargin<=0n)failed.push([k,"density",margin.toString(),qmargin.toString()]);else density++;if(worstDensity===null||margin<BigInt(worstDensity[1]))worstDensity=[k,margin.toString()];if(worstQ===null||qmargin<BigInt(worstQ[1]))worstQ=[k,qmargin.toString()]}
 }
 return {scale:S.toString(),pi:pi.map(String),norm:norm.toString(),coefficients:coeff.length,globalRadiusCeiling:globalR.toString(),globalSquaredLoss:globalLoss.toString(),gain:gain.toString(),remainingBudget:budget.toString(),frustratedWeights:used,lipF:L.toString(),lipP:LP.toString(),radial,density,failed,worstRad,worstDensity,worstQ};
}
const base=process.argv[2];if(!base)throw Error('checkout required');
function load(f,sha){const b=readFileSync(join(base,'certificate',f));const actual=createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(actual!==sha)throw Error('source identity '+f);return JSON.parse(b)}
const result=verify(load('c10a_v2_physical.json','047483ec8440c8ce7e9f420874a43bdddf065df3'),load('c10a_v2_tail.json','958268fddb917f442a15c5e589ab45ce04d1d169'));console.log(JSON.stringify(result,null,2));if(result.failed.length)process.exitCode=2;
