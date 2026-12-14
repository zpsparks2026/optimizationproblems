// Recheck the only coarse radial guard not closed by guards.mjs. Run node repair.mjs /path/to/Du/upper-bound-exact GUARDS.json
import {readFileSync} from 'node:fs';import {createHash} from 'node:crypto';import {join} from 'node:path';
function repair(phys,tail,prior) {
 const S=10n**30n, chk=(x,m)=>{if(!x)throw Error(m)}, abs=x=>x<0n?-x:x, min=(...a)=>a.reduce((x,y)=>x<y?x:y),max=(...a)=>a.reduce((x,y)=>x>y?x:y);
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), ceil=(a,b)=>-floor(-a,b),I=x=>[x*S,x*S],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],div=(a,b)=>[floor(a[0],b),ceil(a[1],b)],mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[floor(min(...v),S),ceil(max(...v),S)]},absU=a=>max(abs(a[0]),abs(a[1]));
 function exact(v){let [a,b=1n]=v.split("/").map(BigInt);chk(S%b===0n,"grid");return a*(S/b)}
 function atan(q){let out=I(0n);for(let j=0;j<48;j++){let term=div(I(1n),BigInt(2*j+1)*q**BigInt(2*j+1));out=j%2?sub(out,term):add(out,term)}return[out[0],out[1]+ceil(S,97n*q**97n)]}
 const pi=sub(mul(I(16n),atan(5n)),mul(I(4n),atan(239n)));
 const coeff=Object.entries(phys.P).map(([n,v])=>[+n,exact(v)]).filter(x=>x[1]!==0n).sort((a,b)=>a[0]-b[0]);
 const L=coeff.reduce((a,[n,v])=>a+BigInt(n-1)*abs(v),0n);
 function trig(t){let t2=mul(t,t),c=I(1n),cs=c,s=t,ss=s;for(let j=1;j<=16;j++){c=div(mul(c,t2),BigInt((2*j-1)*(2*j)));s=div(mul(s,t2),BigInt((2*j)*(2*j+1)));cs=j%2?sub(cs,c):add(cs,c);ss=j%2?sub(ss,s):add(ss,s)}let ct=div(mul(c,t2),33n*34n),st=div(mul(s,t2),34n*35n);return [[cs[0]-ct[1],cs[1]],[ss[0]-st[1],ss[1]]]}
 const cm=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))];
 function margin(k,j,parts,rnum){let h=div(pi,BigInt(4*2048*parts)),t=mul(I(BigInt(2*(k*parts+j)+1)),h),z=trig(t),w=cm(z,z),F=[I(0n),I(0n)],v=[I(1n),I(0n)],last=0;
  for(let[n,p]of coeff){while(last<(n-1)/2){v=cm(v,w);last++}F=[add(F[0],mul([p,p],v[0])),add(F[1],mul([p,p],v[1]))]}
  let r=BigInt(rnum)*S/500n,d=mul([L,L],h)[1],avail=r-d;return avail>0n?avail*avail-absU(F[0])**2n-absU(F[1])**2n:-1n}
 chk(tail.panels===2048&&tail.intervals[70].interval===70,"partition");let row=tail.intervals[70],r=row.primary_radius_numerator;
 chk(prior.failed.length===1&&prior.failed[0][0]===70&&prior.radial+prior.density===2047,"prior exact coverage");
 let split=2,margins=[];for(;split<=16;split*=2){margins=Array.from({length:split},(_,j)=>margin(70,j,split,r));if(margins.every(x=>x>0n))break}chk(split<=16,"radial guard failed");
 const wrong=Array.from({length:split},(_,j)=>margin(70,j,split,r-1));chk(wrong.some(x=>x<=0n),"adverse radius not rejected");
 let a=coeff.find(x=>x[0]===1)[1],b=-coeff.find(x=>x[0]===3)[1],sum=0n,cost=0n;
 const checkWeights=(entries)=>{let total=0n,cost=0n,seen=new Set();for(let[n,w0]of entries){let w=BigInt(w0),v=coeff.find(x=>x[0]===n)?.[1]??0n,m=BigInt((n-1)/2);if(seen.has(n)||m<=1n||w<=0n||w>abs(v)||(v>0n?1n:-1n)===(m%2n?-1n:1n))return false;seen.add(n);total+=w;cost+=m*m*w}return cost<=b&&total>0n};
 chk(checkWeights(prior.frustratedWeights),"global weight certificate");for(let[n,w0]of prior.frustratedWeights){let w=BigInt(w0),m=BigInt((n-1)/2);sum+=w;cost+=m*m*w}
 const norm=coeff.reduce((a,[,v])=>a+abs(v),0n),R=BigInt(prior.globalRadiusCeiling);chk(norm===S&&R<S&&R*R>norm*norm-4n*a*sum,"global radius comparison");
 const mutated=[...prior.frustratedWeights.map(x=>[...x])];mutated[0][1]=(BigInt(mutated[0][1])+1n).toString();chk(!checkWeights(mutated),"overweight mutation");
 chk(!checkWeights([...prior.frustratedWeights,prior.frustratedWeights[0]]),"duplicate mutation");
 chk(!checkWeights([[9,"1"]]),"aligned-sign mutation");
 return {panel:70,original_radius_numerator:r,subpanels:split,margins_scaled_1e60:margins.map(String),wrong_radius_margins:wrong.map(String),pi:pi.map(String),radial_pass:prior.radial+1,density_pass:prior.density,total_parent_panels:2048,global_radius:prior.globalRadiusCeiling,weight_count:prior.frustratedWeights.length,weight_sum:sum.toString(),weighted_cost:cost.toString(),global_controls_rejected:3,radial_control_rejected:1};
}
function load(f,sha){let b=readFileSync(join(process.argv[2],'certificate',f));if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('source identity '+f);return JSON.parse(b)}
console.log(JSON.stringify(repair(load('c10a_v2_physical.json','047483ec8440c8ce7e9f420874a43bdddf065df3'),load('c10a_v2_tail.json','958268fddb917f442a15c5e589ab45ce04d1d169'),JSON.parse(readFileSync(process.argv[3],'utf8'))),null,2));
