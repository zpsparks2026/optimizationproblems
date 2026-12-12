// Independent exact rational conditional far/scalar audit, 2026-12-12. No full bound or native receipt.
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
function audit(candidate,panel,lowhead){
 const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
 const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);assert(d!==0n,"den");if(d<0n){d=-d;n=-n}let g=gcd(n,d);return [n/g,d/g]};
 const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a);
 const ceil=a=>a[0]>=0n?(a[0]+a[1]-1n)/a[1]:a[0]/a[1],floor=a=>-ceil(neg(a)),up=(a,s)=>R(ceil(mul(a,R(s))),s),str=a=>`${a[0]}/${a[1]}`,approx=a=>Number(a[0])/Number(a[1]);
 const sum=xs=>xs.reduce(add,R(0)),fact=n=>{let x=1n;for(let j=2;j<=n;j++)x*=BigInt(j);return x},C=(n,k)=>k<0||k>n?0n:fact(n)/(fact(k)*fact(n-k));
 const sqrt=n=>{assert(n>=0n,"sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
 const sqrtU=(a,s)=>{assert(a[0]>=0n,"sqrtR");let n=a[0]*s*s,d=a[1],v=sqrt(n/d);return R(v+(v*v*d<n?1n:0n),s)};
 const fromDecimal=x=>{assert(/^\d+(\.\d+)?$/.test(x),"decimal");let [i,j=""]=x.split(".");return R(BigInt(i+j),10n**BigInt(j.length))};
 const p=candidate.match(/"odd_numerators"\s*:\s*\[([\s\S]*?)\]/)[1].match(/-?\d+/g).map(BigInt),den=10n**18n;
 assert(p.length===81&&panel.p.length===81&&p.every((x,i)=>x===BigInt(panel.p[i])),"candidate bind");
 const mass=R(p.reduce((a,b)=>a+abs(b),0n),den);assert(str(mass)==="999998991214846427/1000000000000000000","P norm");
 assert(p[0]>0n&&p[1]<0n&&p[0]+9n*p[1]>0n,"cubic monotonicity");
 const real0=R(p[0]+p[1]+p.slice(2).reduce((s,x)=>s+abs(x),0n),den);
 function atan(q,N){let a=sum(Array.from({length:N},(_,k)=>R(k%2?-1:1,BigInt(2*k+1)*BigInt(q)**BigInt(2*k+1))));return [a,add(a,R(1,BigInt(2*N+1)*BigInt(q)**BigInt(2*N+1)))]}
 const [a,b]=atan(5,40),[c,d]=atan(239,40),piL=sub(mul(R(16),a),mul(R(4),d)),piU=sub(mul(R(16),b),mul(R(4),c)),piLo=R(314159,100000),piHi=R(314160,100000);
 assert(lt(piLo,piL)&&lt(piU,piHi),"Machin");
 const r=R(6,125),E=R(1049171,1000000),expMajor=add(add(R(1),r),div(pow(r,2),mul(R(2),sub(R(1),div(r,R(3))))));
 assert(lt(expMajor,E),"exp envelope");
 // Exact rational mass on complex displacement disk; upper-rounded only once.
 const mm=sum(p.map((x,i)=>mul(R(abs(x),den),pow(E,2*i+1)))),m=up(mm,1000000n);
 const Ra=up(add(real0,sub(m,mass)),1000000n),L=mul(R(7,64),piLo),width=mul(R(5,64),piLo);
 const cosU=add(sub(R(1),div(pow(L,2),R(2))),div(pow(L,4),R(24))),Rb=up(add(cosU,sub(E,R(1))),1000000n);
 assert(le(R(1),m)&&le(R(1),E)&&lt(R(0),Ra)&&lt(Ra,R(1))&&lt(R(0),Rb)&&lt(Rb,R(1)),"strip");
 // For |z|<=v, |Re z|<=x and v>=1, d0(z)^4 <= ((1+v^2)^2-4x^2)/(1-x^2)^2.
 const d4=(v,x)=>div(sub(pow(add(R(1),pow(v,2)),2),mul(R(4),pow(x,2))),pow(sub(R(1),pow(x,2)),2));
 const DA=d4(m,Ra),DB=d4(E,Rb),primary=sqrtU(sqrtU(DA,1000000000n),1000000000n),aux=up(DB,1000000n),M=up(mul(mul(div(piHi,R(2)),primary),aux),1n);
 assert(le(DA,pow(primary,4))&&le(DB,aux),"density caps");
 const G=up(sum(Array.from({length:13},(_,k)=>{const derivative=k?div(R(fact(23)/fact(23-k)*C(k-1,Math.floor((k-1)/2))),pow(width,k)):R(1);
   return div(mul(mul(R(C(12,k)*fact(16-k)),derivative),M),pow(r,16-k));})),1n);
 assert(lt(G,R("84905869626413546734234950286325953286296")),"new far envelope");
 const scale=10n**28n,caps=panel.caps.map(BigInt);
 assert(panel.rows.length===768&&caps.length===768&&BigInt(panel.summary.scale)===scale,"panel shape");
 for(let i=0;i<768;i++){const x=panel.rows[i];assert(x.i===i&&caps[i]>0n&&BigInt(x.bound)>(caps[i]-1n)*scale&&BigInt(x.bound)<=caps[i]*scale&&BigInt(x.radius)>0n&&BigInt(x.radius)<=89n*scale/100n,"panel "+i)}
 // Exact weighted integral of chi^2. Independently use rational antiderivative at dyadic/rational edges.
 const cp=Array(24).fill(0n);for(let j=0;j<=11;j++)for(let k=0;k<=23-j;k++)cp[j+k]+=C(23,j)*C(23-j,k)*(k%2?-1n:1n);
 const sq=Array(47).fill(0n);for(let i=0;i<24;i++)for(let j=0;j<24;j++)sq[i+j]+=cp[i]*cp[j];
 const K=320n;let common=1n;for(let j=1n;j<=47n;j++)common=common*j/gcd(common,j);const D=common*K**46n;
 const evalP=x=>cp.reduce((s,v,k)=>s+v*x**BigInt(k)*K**BigInt(23-k),0n);
 assert(evalP(0n)===K**23n&&evalP(K)===0n,"cutoff endpoints");
 let w=0n;
 for(let i=0;i<768;i++){let A=D;if(i>=448){const x=BigInt(i-448);A=sq.reduce((s,v,k)=>s+v*(common/BigInt(k+1))*K**BigInt(46-k)*((x+1n)**BigInt(k+1)-x**BigInt(k+1)),0n);assert(0n<=A&&A<=D&&common*evalP(x+1n)**2n<=A&&A<=common*evalP(x)**2n,"cutoff average "+i)}w+=A*caps[i]**2n}
 const N=1401n,S=10n**18n,near=sqrtU(R(w,D*2048n*14n*N**7n),S),far=sqrtU(div(mul(pow(G,2),R(25,32)),R(62n*N**31n)),S),tail=add(near,far);
 assert(lt(tail,fromDecimal("0.000000326208791604")),"tail improvement");
 // Finite closure: exact global production budgets with *raw* Q62 coefficients, including composition error once.
 const Q=2n**62n,RR=2n**80n,F=2100n,J=(N+1n)*(N+3n)/4n;
 const efft=R(6918612n*17000n,Q),eagg=sum([R((F+1n)**2n*(N+1n)*101n,200n*Q),R((F+1n)**2n*J,2n*RR),R(J+701n,2n*Q)]),ecomp=R(331162n,Q),eprim=R(1,10n**10n);
 const eprod=sum([efft,eagg,ecomp,eprim]),k=fromDecimal("1.77966890");
 const fullNeed= floor(mul(R(Q),sum([div(R(1),k),eprod,div(mul(R(2),tail),piL)])))+1n;
 // A separate direct low-degree bound can replace the production low coefficients, if its source/assumptions are qualified.
 const low=fromDecimal(lowhead.partial_head_lower);
 assert(lowhead.N===41&&lowhead.status==="TERMINAL_RECOVERABLE"&&lowhead.category==="C","lowhead scope");
 const budget=sub(sub(low,div(piU,mul(R(2),k))),tail),hiNormBudget=sub(div(mul(R(2),budget),piU),eprod);
 const highMax=ceil(mul(R(Q),hiNormBudget))-1n;
 assert(highMax>0n&&lt(R(highMax,Q),hiNormBudget)&&!lt(R(highMax+1n,Q),hiNormBudget),"strict high gate");
 assert(lt(R(fullNeed-1n,Q),sum([div(R(1),k),eprod,div(mul(R(2),tail),piL)]))&&lt(sum([div(R(1),k),eprod,div(mul(R(2),tail),piL)]),R(fullNeed,Q)),"full gate");
 return {scope:"Conditional source-bound far and scalar bridge; panel enclosures and lowhead validity not independently certified by this arithmetic; no record",candidate_mass:str(mass),r:str(r),exp_upper:str(E),m_upper:str(m),Ra:str(Ra),Rb:str(Rb),d0_primary_upper:str(primary),d0_aux_four_upper:str(aux),kernel_M_upper:str(M),G_upper:str(G),previous_G:"84905869626413546734234950286325953286296",panels:768,cutoff_brackets:320,weighted_numerator:String(w),weighted_denominator:String(D),near:str(near),far:str(far),tail:str(tail),tail_approx:approx(tail),target:"1.77966890",normalized_error_upper:str(eprod),normalized_error_approx:approx(eprod),raw_full_head_min_Q62:String(fullNeed),conditional_direct_lowhead:lowhead.partial_head_lower,raw_high_abs_sum_max_Q62:String(highMax),raw_high_scaled_max_approx:approx(mul(R(highMax,Q),div(piU,R(2)))),gate_conditions:"Raw coefficients; no composition correction applied beforehand. Full or hybrid routes alternative. Actual production, direct lowhead and panel source assumptions, independent review required."}
}
function pin(path,sha){const b=readFileSync(path);if(createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==sha)throw Error("source pin "+path);return b.toString("utf8")}
const p=pin(process.argv[2],"989bdcf45db679a4c6e2d73a10dab8bda9c8558d"),x=pin(process.argv[3],"175ef99fb30669783919f62b74cc591feae282f3");const h={status:"TERMINAL_RECOVERABLE",N:41,category:"C",partial_head_lower:"0.88263549958282"};console.log(JSON.stringify(audit(p,JSON.parse(x),h),null,2));
