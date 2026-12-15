// Independent conditional comparator precision audit; no original source bytes redistributed.
// Input: locally obtained Du pinned certificate directory. Exact integer arithmetic.
import fs from "node:fs";
import path from "node:path";
import {createHash} from "node:crypto";
function compare(cpu,gpu,tests=true){
 const S=1n<<160n,abs=x=>x<0n?-x:x,fl=(a,b)=>{if(b<=0n)throw Error("positive denominator");return a>=0n?a/b:-((-a+b-1n)/b)},ce=(a,b)=>-fl(-a,b),lo=(a,b)=>fl(a*S,b),hi=(a,b)=>ce(a*S,b),ml=(a,b)=>fl(a*b,S),mu=(a,b)=>ce(a*b,S),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
 const req=(x,label)=>{if(!x)throw Error(label)};
 function hex(s){const m=/^(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)$/i.exec(s);req(m,"hex");const f=m[3]||"",n=BigInt("0x"+m[2]+f)*(m[1]?-1n:1n),k=160+Number(m[4])-4*f.length;req(Number.isSafeInteger(k)&&Math.abs(k)<20000,"exponent");return k>=0?[n<<BigInt(k),n<<BigInt(k)]:[fl(n,1n<<BigInt(-k)),ce(n,1n<<BigInt(-k))]}
 function input(j){req(j.N===1603&&j.F===1408&&j.coefficients_hex.length===1604,"profile");return j.coefficients_hex.map((row,k)=>{req(row.length===2,"pair");const [a,b]=row,l=hex(a)[0],u=hex(b)[1];req(l<=u,"reversed");req(k%2||l===0n&&u===0n,"parity");return[l,u]})}
 function extract(a,b){const x=input(a),y=input(b),h=[];for(let k=1;k<1604;k+=2){const [l,u]=x[k],[v,w]=y[k];req(max(l,v)<=min(u,w),"disjoint");h.push([min(l,v),max(u,w)])}return h}
 const H=extract(cpu,gpu),E=hi(2n,10n**15n),head=H[0][0]-E-H.slice(1).reduce((s,[l,u])=>s+max(abs(l),abs(u)),0n),d1l=H[0][0]-E,d1u=H[0][1]+E,A=H.slice(1,7).map(([,u])=>-u-E);
 req(A.every(a=>a>0n)&&d1l>0n,"head signs");
 function at(n,d){let l=0n,u=0n;for(let j=0n;j<64n;j++){let k=2n*j+1n,x=lo(n**k,k*d**k),y=hi(n**k,k*d**k);if(j%2n){l-=y;u-=x}else{l+=x;u+=y}}return[l,u+hi(n**129n,129n*d**129n)]}
 function fac(n){let a=1n;for(let j=2n;j<=n;j++)a*=j;return a}
 function comb(n,k){return fac(n)/(fac(k)*fac(n-k))}
 let ll=0n,lu=0n;const term=(j,upper)=>{let k=2n*j+1n;return (upper?hi:lo)(comb(2n*j,j)*9n**k,4n**j*k*10n**k)};
 for(let j=0n;j<160n;j++){ll+=term(j,false);lu+=term(j,true)}lu+=ce(100n*term(160n,true),19n);
 const [al,au]=at(1n,5n),[bl,bu]=at(1n,239n),[tl,tu]=at(1n,3n),pl=16n*al-4n*bu,pu=16n*au-4n*bl,dl=lo(2n*tl,pu),du=hi(2n*tu,pl),c0l=ml(dl,dl),c0u=mu(du,du),cl=lo(2n*ll,pu)+2n*dl-S,cu=hi(2n*lu,pl)+2n*du-S;
 req(0n<c0l&&c0l<=c0u&&c0u<cl&&cl<=cu&&cu<S,"C mass");
 const D=1000000000n,P=834n,rl=lo(9n,10n),ru=hi(9n,10n);
 const mixl=(a,b)=>fl((D-P)*a+P*b,D),mixu=(a,b)=>ce((D-P)*a+P*b,D);
 function evaluate(G,l,u,A){
  let xl=lo(mixl(l,rl),S-fl(P*c0l,D)),xu=hi(mixu(u,ru),S-ce(P*c0u,D));req(xl>0n&&xl<=xu,"x");
  let M=0n;
  for(let j=1n;j<=6n;j++){
   let B=0n,n=2n*j-1n,d=5n**(j-1n);
   for(let k=0n;k<j;k++){let num=fac(n)*fac(j-1n-k)*5n**k,den=2n**k*fac(k)*fac(n-2n*k);req(num%den===0n,"Hermite integer");let v=num/den;B+=(k%2n?-v:v)}
   let v=0n,den=1n;for(let h=0n;h<j;h++){let qden=4n**h,common=den*10n*qden;v=9n*v*qden+comb(2n*h,h)*den*10n;den=common}
   req(B*den===((j%2n)?1n:-1n)*2n**(j-1n)*fac(j-1n)*v*d,"moment identity");
   const C=fl(9n*B*B*S**3n,25n*d*d*pu*pu*fac(2n*j));
   const h=term(j,false)+ml(xl,C);let m=min(fl((D-P)*A[Number(j)-1],D),fl(P*h,D));req(m>=0n,"cancel sign");M+=m;
  }
  let bracket=2n*rl-lu-2n*mu(xu,cu-c0l);
  let J=fl(P*bracket,D)+2n*M;
  let numerator=fl((D-P)*G,D)+J;
  req(numerator>0n,"positive W");
  let W=lo(numerator,S-fl(P*cl,D));
  req(W>0n,"positive W");
  let K=hi(pu,2n*W);
  return {W,K,M};
 }
 function isqrt(n){req(n>0n,"sqrt positive");let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)>>1n;if(b>=a)return a;a=b}}
 function cap(n,d){const a=n*n*S*S,b=d*d*14n*1604n**7n,t=isqrt(a/b)+1n;req((t-1n)**2n*b<=a&&t*t*b>a,"root boundary");return t}
 const target=["1.7796685580","1.7796685552","1.7796685465"],digits=[17796685580n,17796685552n,17796685465n];
 function fmt(x,up=false){let a=(up?ce:fl)(abs(x)*10n**30n,S);return (x<0n?"-":"")+(a/10n**30n)+"."+String(a%10n**30n).padStart(30,"0")}
 function record(name,G,l,u,A,tail){let a=evaluate(G,l,u,A);return {name,W_lower:fmt(a.W),K_upper:fmt(a.K,true),M_lower:fmt(a.M),tail_upper:tail===null?null:fmt(tail,true),candidate_comparison:target.map((t,i)=>({target:t,beats_audited_conditional_upper:digits[i]*S<a.K*10n**10n,approx_margin_upper_minus_target:fmt(a.K-lo(digits[i],10n**10n))})),exact_scaled:{W:a.W.toString(),K:a.K.toString(),M:a.M.toString()}}}
 const coarse=record("Gu published decimal premises, sharpened constants",lo(882634026899790n,10n**15n),lo(882668n,10n**6n),hi(882669n,10n**6n),[114760n,38780n,14170n,5030n,31602000n,720n].map(a=>lo(a,10n**12n)),null);
 const t1=cap(847012311n,1024n),t2=cap(824519n,1n);
 const results=[coarse,record("same source hull and original derivative cap",head-t1,d1l,d1u,A,t1),record("same source hull and Gu reported repaired derivative ceiling",head-t2,d1l,d1u,A,t2)];
 let controls=[];
 if(tests){for(const label of ["reversed","parity","disjoint","profile"]){const b=JSON.parse(JSON.stringify(gpu));if(label==="reversed")b.coefficients_hex[1]=["0x1p+0","0x0p+0"];if(label==="parity")b.coefficients_hex[0]=["0x1p+0","0x1p+0"];if(label==="disjoint")b.coefficients_hex[1]=["0x2p+0","0x2p+0"];if(label==="profile")b.F=1407;let caught=false;try{extract(cpu,b)}catch(e){caught=true;controls.push({label,reason:String(e)})}req(caught,"mutation escaped "+label)}}
 return {scope:"Conditional precision audit of Gu's six-term proof; no physical certificate or new record; fixed Gu parameters, no candidate optimization",scale_bits:160,source_intervals:H.length,head_lower:fmt(head),results,controls};
}
const files=["c10a_v2_eng1_p181.json","c10a_v2_eng2_p181.json"],blobs=["cc3c48376b87887d3dc40b27882af8cf54092ef0","451c5042befaf4e5eff96d778aa75af1d9beaa5b"];const root=process.argv[2];if(!root)throw Error("usage: node comparator.mjs /path/to/certificate");
const inputs=files.map((n,i)=>{const x=fs.readFileSync(path.join(root,n));const h=createHash("sha1").update("blob "+x.length+"\0").update(x).digest("hex");if(h!==blobs[i])throw Error("Git blob mismatch "+n);return JSON.parse(x);});
const result=compare(...inputs);result.source_blobs=blobs;result.source_revision="ed68015ea7e61bdfcbac35adeb7af9b971d92245";console.log(JSON.stringify(result,null,2));
