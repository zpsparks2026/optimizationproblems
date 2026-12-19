function verify(head,tail){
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
 function dy(s){let m=/^([+-]?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(s);if(!m)fail("bad dyadic");let h=m[3]||"",e=Number(m[4])-4*h.length;if(!Number.isSafeInteger(e)||Math.abs(e)>4096)fail("dyadic exponent");let n=BigInt("0x"+m[2]+h)*(m[1]==="-"?-1n:1n);return e>=0?iv(n*(2n**BigInt(e))):iv(n,2n**BigInt(-e))}
 if(head.N!==2403||head.F!==1792||head.coefficients_hex.length!==2404)fail("head profile");
 const hh=head.coefficients_hex.map((r,k)=>{if(!Array.isArray(r)||r.length!==2)fail("head row");let a=dy(r[0]),b=dy(r[1]);if(a[0]>b[1])fail("reversed head");if(k%2===0&&(a[0]!==0n||b[1]!==0n))fail("parity");return[a[0],b[1]]});
 let sum=0n;for(let k=3;k<=2403;k+=2)sum+=max(abs(hh[k][0]),abs(hh[k][1]));
 const E=iv(1n,10n**15n)[1];let headlo=hh[1][0]-sum-E;
 if(tail.intervals.length!==2048)fail("tail count");let ss=[0n,0n];for(let j=0;j<2048;j++){let q=tail.intervals[j];if(q.interval!==j)fail("tail index");let {m,r,e}=q.fourth_derivative_upper;let n=BigInt(m)+BigInt(r);if(n<0n||BigInt(r)<0n||!Number.isSafeInteger(e)||Math.abs(e)>500)fail("tail bound");let z=e>=0?iv(n*10n**BigInt(e)):iv(n,10n**BigInt(-e));ss=add(ss,sq(z))}
 let C4=sqrt(div(ss,iv(2048n)));if(C4[1]>iv(847012311n,1024n)[0])fail("parent C4 cap");
 let tailSum=[0n,0n],termsTail=2048;for(let j=0;j<termsTail;j++)tailSum=add(tailSum,iv(1n,BigInt(2405+2*j)**8n));
 tailSum=add(tailSum,[0n,iv(1n,14n*BigInt(2404+2*termsTail)**7n)[1]]);
 const tau=mul(C4,sqrt(tailSum))[1],WD=headlo-tau;
 const p=iv(774264019n,10n**15n),v=iv(1n,4n),one=iv(1n),a=iv(423n,1000n);
 const [fa,ia]=gauss(423n,1000n),[fb,ib]=gauss(163n,50n),[fc,ic]=gauss(38223n,10000n);
 const d=sub(v,one),dip=mul(iv(2n),sub(ic,ib));
 const moment1=add(div(ia,a),mul(d,sub(fb,fc)));
 const L1=mul(mul(iv(2n),pi),sq(moment1));
 const Ltot=mul(div(pi,iv(2n)),add(add(div(mul(iv(2n),sub(ia,mul(a,fa))),sq(a)),sub(one,mul(iv(2n),ia))),mul(sub(sq(v),one),dip)));
 function H(A,B,N){let h=[1n,A],pow=[1n,B];for(let n=1;n<N;n++){h.push(A*h[n]-BigInt(n)*B*B*h[n-1]);pow.push(pow[n]*B)}return{h,pow}}
 const ha=H(423n,1000n,2402),hb=H(163n,50n,2402),hc=H(38223n,10000n,2402);
 function norm(H,n,sf){let num=H.h[n]*S*S,den=H.pow[n],lo=fl(num,den*(num<0n?sf:sf+1n)),hi=ce(num,den*(num<0n?sf+1n:sf));return[lo,hi]}
 let fact=1n,M=0n,M110=0n,count=0,extra=0n,firstNeg=0,lastNeg=0;
 for(let k=1;k<=2403;k++){fact*=BigInt(k);if(k<3||k%2===0)continue;let A=-hh[k][1]-E;if(A<=0n)continue;let sf=isqrt(fact*S*S);
  let x=neg(div(mul(fa,norm(ha,k-2,sf)),a)),y=mul(d,sub(mul(fb,norm(hb,k-1,sf)),mul(fc,norm(hc,k-1,sf))));
  let L=mul(mul(iv(2n),pi),sq(add(x,y)));
  let q=min(mul(sub(one,p),[A,A])[0],mul(p,L)[0]);if(q<0n)fail("negative cancellation");M+=q;if(k<=221)M110+=q;else extra+=q;count++;if(!firstNeg)firstNeg=k;lastNeg=k;
 }
 const WR=add(add(mul(sub(one,p),[WD,WD]),mul(p,sub(mul(iv(2n),L1),Ltot))),[2n*M,2n*M])[0];
 if(WR<=0n)fail("nonpositive W");
 const K=ce(pi[1]*S,2n*WR),target=iv(177966647401n,100000000000n)[0];
 const strict=K<target;
 const result={head_lower:show(headlo,30),C4_upper:show(C4[1]+10n**30n,30),tail_upper:show(tau+10n**30n,30),WD_lower:show(WD,30),WR_lower:show(WR,30),K_upper:show(K+10n**30n,30),M_lower:show(M,30),M_through_221:show(M110,30),M_extra:show(extra,30),count,firstNeg,lastNeg,tail_terms:termsTail,target:"1.77966647401",strict,scale:S.toString(),pi_interval:pi.map(String),exact:{headlo:String(headlo),C4hi:String(C4[1]),tau:String(tau),WD:String(WD),WR:String(WR),K:String(K),M:String(M),M110:String(M110)}};
 if(!strict)fail("target not proved");
 return result;
}

import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
const [headPath,tailPath]=process.argv.slice(2);
if(!headPath||!tailPath) throw Error("usage: node verify.mjs head_2403.json c10a_v2_tail.json");
function load(path,hash){const raw=readFileSync(path);if(createHash("sha256").update(raw).digest("hex")!==hash)throw Error("source hash mismatch");return JSON.parse(raw);}
console.log(JSON.stringify(verify(load(headPath,"0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203"),load(tailPath,"97e5cbb5763ee63fc257b5a99d2eef6cd8c28afb6e4d06649d97eec4cc876eb9")),null,2));
