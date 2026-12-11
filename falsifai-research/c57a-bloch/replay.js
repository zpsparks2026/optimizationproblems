function replay(){
const S=10n**60n;
const floor=(a,b)=>{if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b)};
const ceil=(a,b)=>-floor(-a,b);
const R=(a,b=1n)=>[floor(a*S,b),ceil(a*S,b)];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(v.reduce((a,b)=>a<b?a:b),S),ceil(v.reduce((a,b)=>a>b?a:b),S)]};
const div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive divisor");let v=[floor(a[0]*S,b[0]),floor(a[0]*S,b[1]),floor(a[1]*S,b[0]),floor(a[1]*S,b[1])],w=[ceil(a[0]*S,b[0]),ceil(a[0]*S,b[1]),ceil(a[1]*S,b[0]),ceil(a[1]*S,b[1])];return [v.reduce((a,b)=>a<b?a:b),w.reduce((a,b)=>a>b?a:b)]};
const isqrt=n=>{let x=n,y=(x+1n)/2n;while(y<x){x=y;y=(x+n/x)/2n}return x};
const one=R(1n),zero=R(0n);
function log(x){if(x[0]<S)throw Error("log domain");let u=div(sub(x,one),add(x,one)),u2=mul(u,u),p=u,sum=zero;for(let j=0;j<110;j++){sum=add(sum,mul(p,R(2n,BigInt(2*j+1))));p=mul(p,u2)}let tail=div(mul(p,R(2n,221n)),sub(one,u2));return [sum[0],sum[1]+tail[1]]}
function expneg(x){if(x[0]<-S||x[1]>0n)throw Error("exp domain");let p=one,sum=one,lower;for(let k=1;k<=80;k++){p=mul(mul(p,x),R(1n,BigInt(k)));sum=add(sum,p);if(k===79)lower=sum[0]}return [lower,sum[1]]}
function zeta(n){let K=100, a=Array.from({length:K},(_,j)=>R(1n,BigInt(j+1)**BigInt(n))),sum=zero;for(let k=0;k<K;k++){sum=add(sum,mul(a[0],R(1n,2n**BigInt(k+1))));a=a.slice(0,-1).map((x,j)=>sub(x,a[j+1]))}sum[1]+=R(1n,2n**BigInt(K))[1];return div(sum,sub(one,R(1n,2n**BigInt(n-1))))}
let sq=isqrt(3n*S*S),g=neg(log(R(4n,3n)));g=sub(g,mul(R(1n,2n),log(add(one,[sq,sq+1n]))));
for(let n=2;n<=65;n++){let nn=BigInt(n),c=sub(add(R(1n,3n**nn),R(n%2?-1n:1n,12n**nn)),R(1n,4n**nn));if(n%2)c=neg(c);g=add(g,mul(mul(c,R(1n,nn)),zeta(n)))}
let tail=R(9n,3n**66n)[1];g=[g[0]-tail,g[1]+tail];let A=expneg(g);
let l2=log(R(2n)),l50=add(mul(R(5n),l2),log(R(25n,16n)));
function envelope(t){let t2=mul(t,t),t3=mul(t2,t),t4=mul(t2,t2);let q=add(add(R(18n,5n),R(1n,16n)),add(l50,mul(R(1n,2n),l2)));let norm=mul(R(1n,2n),log(add(one,add(mul(R(3n,4n),t2),mul(R(9n,16n),t4)))));let f=add(add(mul(R(-337n,1000000n),t),mul(q,t2)),add(mul(mul(R(8010n),l2),t3),norm));return mul(A,expneg(f))}
const old=envelope(R(199n,10000000n)),nw=envelope(R(4978177n,250000000000n)),ctrl=envelope(R(1n,50000n)),target=R(235930825929552891n,500000000000000000n);
function fmt(x){let s=(x<0n?-x:x).toString().padStart(61,"0");return (x<0n?"-":"")+s.slice(0,-60)+"."+s.slice(-60)}
const pair=x=>x.map(fmt);
if(!(nw[1]<target[0]&&target[1]<old[0]&&target[1]<ctrl[0]))throw Error("strict comparisons failed");
return {scale:S.toString(),eta_terms:100,gamma_terms:65,log_terms:110,exp_terms:80,logA:pair(g),A_AG:pair(A),old:pair(old),candidate:pair(nw),control:pair(ctrl),target:pair(target),strict_gain_lower:fmt(old[0]-nw[1]),ceiling_margin:fmt(target[0]-nw[1]),old_and_control_rejected:true,scope:"Independent exact BigInt outward fixed-point scalar replay; conditional on analytic compact-cylinder and q_C premises; not native or Lean."}
}
console.log(JSON.stringify(replay(),null,2));
