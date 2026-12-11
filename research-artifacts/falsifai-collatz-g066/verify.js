"use strict";
function audit(){
 const S=1n<<8192n;
 const assert=(x,msg)=>{if(!x)throw Error(msg)};
 const abs=x=>x<0n?-x:x;
 const bitlen=x=>x.toString(2).length;
 const logs=(a,b)=>{let A=a-b,B=a+b,pa=A,pb=B,L=0n,U=0n,j=1n,terms=0;
   for(;;){let N=2n*S*pa,D=j*pb,lo=N/D;if(lo===0n){U+=2n;break}
   L+=lo;U+=(N+D-1n)/D;pa*=A*A;pb*=B*B;j+=2n;terms++}
   return{L,U,terms};
 };
 const l2=logs(2n,1n),l3=logs(3n,1n),lb=logs(167n,150n);
 const P=15601n,Q=24727n,c=2417n;
 const guard=(Q*(lb.U+S/10n**12n+1n+abs(Q*l2.U-P*l3.L)+0n)<c*l3.L);
 // Prove drift positive first, so the upper endpoint is Q*U2-P*L3.
 assert(Q*l2.L>P*l3.U,"drift sign");assert(guard,"width guard");assert(10n**12n*68n<3n*(1n<<68n),"correction induction base");
 assert(2n*l2.L>S,"log2>1/2");assert(4n*lb.L>0n,"positive width");
 const bdata=[[665,1054,104],[306,485,48],[53,84,9],[12,19,3],[5,8,2],[2,3,1],[1,2,1],[1,1,1]];
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 const blockChecks=[[15601,24727,2417],...bdata].map(([p,q,h])=>{
   const d=abs(P*BigInt(q)-BigInt(p)*Q);
   assert(gcd(BigInt(p),BigInt(q))===1n,"gcd");
   assert(2416n*BigInt(q)+BigInt(q-1)*d<Q*BigInt(h),"arc strict");
   // Independent direct grid scan: any c consecutive residues on the Q-grid.
   const a=Array.from({length:q},(_,i)=>(15601*i)%24727).sort((x,y)=>x-y);
   const v=a.concat(a.map(x=>x+24727));let end=0,max=0;
   for(let i=0;i<q;i++){while(end<i+q&&v[end]-v[i]<=2416)end++;max=Math.max(max,end-i)}
   assert(max<=h,"grid scan");return{p,q,h,exactGridMax:max};
 });
 function greedy(s){let h=Math.floor(s/24727)*2417;s%=24727;for(const [,q,k] of bdata){h+=Math.floor(s/q)*k;s%=q}assert(s===0,"remainder");return h}
 let maxExcess=-Infinity,arg=-1;for(let r=0;r<24727;r++){let d=24727*greedy(r)-2417*r;if(d>maxExcess){maxExcess=d;arg=r}}
 assert(maxExcess<=38*24727,"tail cap"); 
 let a=l3.L,b=l2.U,c1=l3.U,d=l2.L,pa=0n,pb=1n,qa=1n,qb=0n,cf=[];
 for(let i=0;i<10000;i++){let k=a/b;if(k!==c1/d)break;let p=k*pb+pa,q=k*qb+qa;let sign=p*l2.U<q*l3.L?-1:p*l2.L>q*l3.U?1:0;assert(sign!==0,"ambiguous convergent");cf.push({p,q,sign});[pa,pb]=[pb,p];[qa,qb]=[qb,q];let r=a-k*b,t=c1-k*d;if(!r||!t)break;[a,b,c1,d]=[d,t,b,r];if(q>(1n<<3500n))break}
 assert(cf.length>59,"cf length");
 const small=[];let last=2n;for(let i=1;i+1<cf.length&&last<(1n<<102n);i++){let {p,q,sign}=cf[i],{p:p2,q:q2,sign:s2}=cf[i+1];if(q<2n)continue;assert(q===last,"CF coverage");assert(q2>q&&sign===-s2&&abs(p*q2-p2*q)===1n,"CF determinant");
 const q9=q**9n;assert(q9>2n*q2,"CF next bound");
 const D=sign<0?q*l3.L-p*l2.U:p*l2.L-q*l3.U;
 // |p-q theta| >= D/U2. 
 assert(D*q9>2n*l2.U,"CF endpoint gap");
 small.push({p:String(p),q:String(q),nextQ:String(q2)});last=q2;}
 assert(last>=(1n<<102n),"finite coverage");
 const bands=[[68,127,17],[128,255,29],[256,511,53],[512,1023,106],[1024,2047,205],[2048,4095,411],[4096,8191,816],[8192,16383,1619],[16384,32767,3214]];
 const finite=bands.map(([lo,hi,M])=>{assert(greedy(hi+1)<=M,"band cap");const C=20n*BigInt(hi+1)*(1n<<BigInt(M));let pair=null;
 for(let i=0;i+1<cf.length;i++){let x=cf[i],y=cf[i+1];let low=x.sign<0?x:y,up=x.sign>0?x:y;if(up.q>C&&up.q*C<=(1n<<BigInt(lo))&&up.p*low.q-low.p*up.q===1n){pair={A:low.p,D:low.q,E:up.p,F:up.q};break}}
 assert(pair,"missing band");return{lo,hi,M,computedCap:greedy(hi+1),Cbits:bitlen(C),Fbits:bitlen(pair.F),A:String(pair.A),D:String(pair.D),E:String(pair.E),F:String(pair.F)};
 });
 const den=32768n*24727n, slope=den-10n*(24727n+2417n*32768n),intercept=580n*den+10n*2417n*32768n;
 assert(slope>0n&&slope*32768n>intercept,"tail linear margin");
 // Appendix C exact constants, independent rational inequalities.
 const cchecks=[
  625n*49n*4608n<25n*4n*1200n**2n,
  49n*144n*4608n<25n*1176n**2n,
  9n*(25n*64n-625n)*(49n*64n-625n)*289n>64n**2n*1216n**2n,
  3600n*3575n*3551n<10000n*25n**2n*95n**2n,
  490n*2n<1176n, 8n*1176n<9800n, 32n*10000n<600n**2n,
  289n*10000n===1700n**2n, 45n*220n>9800n, 220n*1700n**2n>4n*600n**2n,
  1700n**2n*5n**17n<12n**17n,220n*1700n**4n<2n**51n
 ];assert(cchecks.every(Boolean),"Appendix C constant");
 // intentionally corrupted bounds: these are known-false exact inequalities
 const negative=[(2416n*Q<Q*2416n),((BigInt(maxExcess)<BigInt(maxExcess))), (slope*32768n<=intercept), (1700n**2n*5n**17n>=12n**17n)];
 assert(negative.every(x=>!x),"negative controls");
 return{scope:"supplementary exact independent BigInt arithmetic; no native execution",scaleBits:8192,logTerms:[l2.terms,l3.terms,lb.terms],cfConvergents:cf.length,smallBands:small.length,smallEnd:String(last),blockChecks,maxExcess,arg,finite,small,tail:{slope:String(slope),intercept:String(intercept),baseMargin:String(slope*32768n-intercept)},analyticConstantChecks:cchecks.length,negativeControls:negative.length};
}
console.log(JSON.stringify(audit(),null,2));
