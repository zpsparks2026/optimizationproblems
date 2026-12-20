function verifyDirect(head,capNumerator,capDenominator){
 const S=10n**60n;
 const fail=m=>{throw Error(m)};
 const abs=x=>x<0n?-x:x;
 const min=(...x)=>x.reduce((a,b)=>a<b?a:b),max=(...x)=>x.reduce((a,b)=>a>b?a:b);
 const fl=(a,b)=>{if(b<=0n)fail("bad denominator");return a>=0n?a/b:-((-a+b-1n)/b)};
 const ce=(a,b)=>-fl(-a,b);
 const iv=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)];
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [fl(min(...p),S),ce(max(...p),S)]};
 const div=(a,b)=>{if(b[0]<=0n)fail("division guard");return mul(a,[fl(S*S,b[1]),ce(S*S,b[0])])};
 const sq=a=>[a[0]<=0n&&a[1]>=0n?0n:fl(min(a[0]*a[0],a[1]*a[1]),S),ce(max(a[0]*a[0],a[1]*a[1]),S)];
 const isqrt=n=>{if(n<0n)fail("sqrt negative");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
 const sqrt=a=>{if(a[0]<0n)fail("sqrt negative interval");return[isqrt(a[0]*S),isqrt(a[1]*S)+1n]};
 const show=(x,d=20)=>{const a=abs(x),t=10n**BigInt(d),z=a*t/S;return(x<0n?"-":"")+(z/t)+"."+(z%t).toString().padStart(d,"0")};
 const atan=(n,K)=>{let a=[0n,0n];for(let j=0;j<K;j++){let v=iv(1n,n**BigInt(2*j+1)*BigInt(2*j+1));a=add(a,j%2?neg(v):v)}let r=iv(1n,n**BigInt(2*K+1)*BigInt(2*K+1));return add(a,K%2?[-r[1],0n]:[0n,r[1]])};
 const pi=sub(mul(iv(16n),atan(5n,50)),mul(iv(4n),atan(239n,20)));
 const phi0=div(iv(1n),sqrt(mul(iv(2n),pi)));
 function gauss(a,b){
  if(a<0n||a>=4n*b)fail("Gaussian series range");
  let u=iv(a*a,2n*b*b),v=iv(1n),e=[0n,0n],i=[0n,0n];
  for(let j=0;j<160;j++){let term=div(v,iv(BigInt(2*j+1)));e=add(e,j%2?neg(v):v);i=add(i,j%2?neg(term):term);v=div(mul(v,u),iv(BigInt(j+1)))}
  e=add(e,[0n,v[1]]);i=add(i,[0n,div(v,iv(321n))[1]]);
  return [mul(phi0,e),mul(mul(phi0,iv(a,b)),i)];
 }
 function dyRaw(s){if(typeof s!=='string'||s.length>4096)fail('dyadic length');let m=/^([+-]?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(s);if(!m)fail("bad dyadic");let h=m[3]||"",e=Number(m[4])-4*h.length;if(!Number.isSafeInteger(e)||Math.abs(e)>4096)fail("dyadic exponent");let n=BigInt("0x"+m[2]+h)*(m[1]==="-"?-1n:1n);return [n,e]} const dyScaled=([n,e])=>e>=0?iv(n*(2n**BigInt(e))):iv(n,2n**BigInt(-e)); const cmpDy=(a,b)=>{let e=Math.min(a[1],b[1]);let x=a[0]*(2n**BigInt(a[1]-e)),y=b[0]*(2n**BigInt(b[1]-e));return x<y?-1:x>y?1:0};
 if(head.N!==2403||![1792,1408].includes(head.F)||!Array.isArray(head.coefficients_hex)||head.coefficients_hex.length!==2404)fail('head profile'); if(typeof capNumerator!=='bigint'||typeof capDenominator!=='bigint'||capNumerator<=0n||capDenominator<=0n)fail('cap domain');
 const hh=head.coefficients_hex.map((r,k)=>{if(!Array.isArray(r)||r.length!==2)fail("head row");let a=dyRaw(r[0]),b=dyRaw(r[1]);if(cmpDy(a,b)>0)fail('reversed head');if(k%2===0&&(a[0]!==0n||b[0]!==0n))fail('parity');return[dyScaled(a)[0],dyScaled(b)[1]]});
 const E=head.F===1792?iv(1n,10n**15n)[1]:iv(3602n,10n**14n)[1]; const C4=iv(capNumerator,capDenominator);
 let tailSum=[0n,0n],termsTail=2048;for(let j=0;j<termsTail;j++)tailSum=add(tailSum,iv(1n,BigInt(2405+2*j)**8n));
 tailSum=add(tailSum,[0n,iv(1n,14n*BigInt(2404+2*termsTail)**7n)[1]]);
 const tailSlope=sqrt(tailSum)[1],tau=mul(C4,[tailSlope,tailSlope])[1];
 const p=iv(774264019n,10n**15n),v=iv(1n,4n),one=iv(1n),a=iv(423n,1000n);
 const [fa,ia]=gauss(423n,1000n),[fb,ib]=gauss(163n,50n),[fc,ic]=gauss(38223n,10000n);
 const d=sub(v,one),dip=mul(iv(2n),sub(ic,ib));
 const moment1=add(div(ia,a),mul(d,sub(fb,fc)));
 const L1=mul(mul(iv(2n),pi),sq(moment1));
 const Ltot=mul(div(pi,iv(2n)),add(add(div(mul(iv(2n),sub(ia,mul(a,fa))),sq(a)),sub(one,mul(iv(2n),ia))),mul(sub(sq(v),one),dip)));
 function H(A,B,N){let h=[1n,A],pow=[1n,B];for(let n=1;n<N;n++){h.push(A*h[n]-BigInt(n)*B*B*h[n-1]);pow.push(pow[n]*B)}return{h,pow}}
 const ha=H(423n,1000n,2402),hb=H(163n,50n,2402),hc=H(38223n,10000n,2402);
 function norm(H,n,sf){let num=H.h[n]*S*S,den=H.pow[n],lo=fl(num,den*(num<0n?sf:sf+1n)),hi=ce(num,den*(num<0n?sf+1n:sf));return[lo,hi]}
 let fact=1n,Lhead=L1[0],mixtureHead=add(mul(sub(one,p),hh[1]),mul(p,L1))[0],directLoss=0n;
 for(let k=1;k<=2403;k++){fact*=BigInt(k);if(k<3||k%2===0)continue;let sf=isqrt(fact*S*S);
  let x=neg(div(mul(fa,norm(ha,k-2,sf)),a)),y=mul(d,sub(mul(fb,norm(hb,k-1,sf)),mul(fc,norm(hc,k-1,sf))));
  let L=mul(mul(iv(2n),pi),sq(add(x,y)));
  Lhead+=L[0]; let mixed=add(mul(sub(one,p),hh[k]),mul(p,L)); directLoss+=max(abs(mixed[0]),abs(mixed[1]));
 }
 const stopTail=Ltot[1]-Lhead;if(stopTail<0n)fail('negative stopping-tail upper'); const directB=mixtureHead-directLoss-mul(p,[stopTail,stopTail])[1]; const directWR=directB-mul(sub(one,p),[E+tau,E+tau])[1]; const targetValues=[[177966647401n,100000000000n,'1.77966647401'],[17796664744n,10000000000n,'1.7796664744']]; const targets=targetValues.map(([n,d,target])=>{let need=ce(pi[1]*d,2n*n),budget=fl((directB-need-1n)*S,sub(one,p)[1])-tau; return {target,strict:directWR>need,maximumTotalHeadErrorE18:String(fl(budget,10n**42n)),maximumAdditionalErrorE18:String(fl(budget-E,10n**42n)),integerCapAtCurrentError:String(fl((fl((directB-need-1n)*S,sub(one,p)[1])-E),tailSlope))};}); return {schema:'direct-mixture-ingress-v1',F:head.F,cap:[String(capNumerator),String(capDenominator)],scale:String(S),exact:{directB:String(directB),directWR:String(directWR),E:String(E),tau:String(tau),tailSlope:String(tailSlope),stopTail:String(stopTail)},targets};
}

import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
const [path,hash,n,d]=process.argv.slice(2);
if(!path||!hash||!n||!d)throw Error("usage: node direct.mjs FRESH_HEAD.json EXPECTED_SHA256 CAP_NUM CAP_DEN");
const raw=readFileSync(path);if(createHash("sha256").update(raw).digest("hex")!==hash)throw Error("head hash mismatch");
console.log(JSON.stringify(verifyDirect(JSON.parse(raw),BigInt(n),BigInt(d)),null,2));
