// Category C: source-linked exact integer transfer; not a new native or derivative certificate.
import fs from "node:fs";
import path from "node:path";
import {createHash} from "node:crypto";
function replay(cpu,gpu,mode){
 const S=1n<<120n,D=10000000000n,p=8183n;
 const abs=x=>x<0n?-x:x, floor=(x,y)=>{if(y<=0n)throw Error("den");return x>=0n?x/y:-((-x+y-1n)/y)},ceil=(x,y)=>-floor(-x,y), mullo=(a,b)=>floor(a*b,S),mulhi=(a,b)=>ceil(a*b,S), qlo=(a,b)=>floor(a*S,b),qhi=(a,b)=>ceil(a*S,b),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b, sum=a=>a.reduce((x,y)=>x+y,0n);
 const need=(c,m)=>{if(!c)throw Error(m)};
 function hex(x){let m=/^(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(x);need(!!m,"bad hex");let f=m[3]||"",n=BigInt("0x"+m[2]+f)*(m[1]?-1n:1n),k=120+Number(m[4])-4*f.length;return k>=0?[n<<BigInt(k),n<<BigInt(k)]:[floor(n,1n<<BigInt(-k)),ceil(n,1n<<BigInt(-k))]}
 function input(x){need(x.N===1603&&x.F===1408&&x.coefficients_hex.length===1604,"profile");return x.coefficients_hex.map((v,k)=>{need(v.length===2,"pair");let l=hex(v[0])[0],u=hex(v[1])[1];need(l<=u,"reversed");if(k%2===0)need(l===0n&&u===0n,"even parity");return[l,u]})}
 const b=input(cpu),g=input(gpu);let I=[],overlaps=0;
 for(let k=1;k<1604;k+=2){let [l,u]=b[k],[v,w]=g[k];if(max(l,v)<=min(u,w))overlaps++; if(mode==="hull"){l=min(l,v);u=max(u,w)}else need(mode==="cpu","mode");I.push([l,u])}
 need(overlaps===802,"stored source overlap");
 let A=I.map(([l,u])=>floor(l+u,2n)),an=sum(A.map(abs)),E=sum(I.map(([l,u],i)=>max(A[i]-l,u-A[i])))+qhi(2n,10n**15n);
 function atan(n,d){let lo=0n,hi=0n;for(let j=0n;j<64n;j++){let k=2n*j+1n,l=qlo(n**k,d**k*k),u=qhi(n**k,d**k*k);if(j%2n===0n){lo+=l;hi+=u}else{lo-=u;hi-=l}} return[lo,hi+qhi(n**129n,d**129n*129n)]}
 let [a0,a1]=atan(1n,5n),[b0,b1]=atan(1n,239n),pl=16n*a0-4n*b1,pu=16n*a1-4n*b0;
 let [t0,t1]=atan(50n,159n),bl=floor(2n*t0*S,pu),bu=ceil(2n*t1*S,pl);
 let rl=qlo(25281n,27781n),ru=qhi(25281n,27781n),r2l=mullo(rl,rl),r2u=mulhi(ru,ru);
 let C=[mullo(bl,bl)],L=[],LU=[],v=0n,ql=S,qu=S,ratio=S/2n,pwl=rl,pwu=ru;
 for(let j=0n;j<=801n;j++){
   if(j){v=mullo(rl,v)+ql;ql=floor(ql*(2n*j-1n),2n*j);qu=ceil(qu*(2n*j-1n),2n*j);pwl=mullo(pwl,r2l);pwu=mulhi(pwu,r2u);
     C.push(floor(ratio*v*v*252810000n,pu*pu*27781n**2n));ratio=floor(ratio*(2n*j)**2n,(2n*j+1n)*(2n*j+2n));}
   L.push(floor(ql*pwl,S*(2n*j+1n)));LU.push(ceil(qu*pwu,S*(2n*j+1n)));
 }
 let qnext=ceil(qu*1603n,1604n),pwnext=mulhi(pwu,r2u),firstOmit=ceil(qnext*pwnext,S*1605n);
 let Lu=sum(LU)+ceil(firstOmit*S,S-r2u),cu=ceil(2n*Lu*S,pl)+2n*bu-S;
 need(cu>sum(C)&&cu<S&&Lu>=sum(L),"mass");
 let CH=Array(1603).fill(0n);
 for(let j=0;j<802;j++)for(let k=0;k<802;k++)CH[j+k]+=C[j]*A[k];
 let R=CH.map((x,k)=>p*x+(k<802?(D-p)*A[k]*S+p*L[k]*S:0n));
 let W=floor(R[0]-sum(R.slice(1).map(abs)),D*S);
 let rem=ceil(p*((cu-sum(C))*an+(Lu-sum(L))*S),D*S),op=ceil((D-p)*S+p*cu,D);
 let base=W-rem-mulhi(op,E);
 let weight=0n;for(let k=1605n;k<9797n;k+=2n)weight+=qhi(1n,k**8n);weight+=qhi(1n,14n*9796n**7n);
 function sqrt(n){need(n>=0n,"sqrt");if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
 let root=sqrt(weight*S)+1n;
 const gamma=(n,d)=>base-mulhi(op,ceil(root*n,d));
 const pass=(n,d,t)=>{let x=gamma(n,d);return x>0n&&2n*x*t>pu*10n**10n};
 const bound=(n,d)=>{let x=gamma(n,d);need(x>0n,"gamma");let z=ceil(pu*10n**24n,2n*x);return (z/10n**24n)+"."+String(z%10n**24n).padStart(24,"0")};
 const targets=[17796685580n,17796685552n,17796685465n],out={};
 for(const t of targets){let l=0n,u=2000000n;need(pass(l,1n,t)&&!pass(u,1n,t),"bracket");while(u-l>1n){let m=(l+u)>>1n;if(pass(m,1n,t))l=m;else u=m}
 need(pass(l,1n,t)&&!pass(l+1n,1n,t),"max cap");out[String(t)]={cap:String(l),at_cap:bound(l,1n),next:bound(l+1n,1n)}}
 const fmt=(x)=>{let z=ceil(abs(x)*10n**24n,S);return (x<0n?"-":"")+(z/10n**24n)+"."+String(z%10n**24n).padStart(24,"0")};
 return {mode,intervals:I.length,overlaps,convolution_products:802*802,even_zero:1604,midpoint_l1_error_upper:fmt(E),mass_C_upper:fmt(cu),W_polynomial_lower_scaled:String(W),base_scaled:String(base),weight_upper_scaled:String(weight),pi_upper_scaled:String(pu),scale_bits:120,caps:out,original_C4:{rational:"847012311/1024",conditional_K_upper:bound(847012311n,1024n),passes:targets.map(t=>pass(847012311n,1024n,t))},Gu_reported_C4:{rational:"824519",conditional_K_upper:bound(824519n,1n),passes:targets.map(t=>pass(824519n,1n,t))}};
}
const root=process.argv[2]; if(!root) throw Error("usage: node public_head.mjs /path/to/Du/upper-bound-exact/certificate");
function read(n,sha){const raw=fs.readFileSync(path.join(root,n));if(createHash("sha256").update(raw).digest("hex")!==sha)throw Error("SHA256 mismatch "+n);return JSON.parse(raw);}
const cpu=read("c10a_v2_eng1_p181.json","ee9cca7c93460020d03d04ac35974d4b6fd594800507cbe8d52365233eea21df"),gpu=read("c10a_v2_eng2_p181.json","460999bb417804c055096a4e7caaa1efcc54bb2ac190924d6c18c18ee90e63fe");
console.log(JSON.stringify([replay(cpu,gpu,"cpu"),replay(cpu,gpu,"hull")],null,2));
