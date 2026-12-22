'use strict';
function verify(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const S=1000000000000000000n,cs=1000n,ONE=S;
 const l=6062n*S/100000n,mu=1325n*S/1000000n,theta=87n*S/200n,half=S/2n,iso=S-theta,alpha=62604n*S/100000n,slack=S/1000000n,p=115n,den=256n;
 const U=[843775272478878n,86648646257136n,28270417865409n,13214467566529n,7407573464252n,4638408355714n,3129944890889n,2229252923239n,1654000195589n,1267145331070n,996142259750n].map(x=>x*cs);
 const T=[720495566241476n,135591426336315n,46948152385052n,23959632099996n,14549249078194n,9770807340983n,7010824911703n,5272620271026n,4107411696986n,3288489055610n,2691171073891n].map(x=>x*cs);
 const R=[785398163397448n,98174770424681n,36815538909255n,19174759848570n,11744540407249n,7927564774893n,5709734153345n,4307790499622n,3365461327830n,2701717565952n,2216636457520n].map(x=>x*cs);
 const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,ceil=(a,b)=>{assert(a>=0n&&b>0n,"ceil domain");return (a+b-1n)/b},flmul=(a,b)=>{assert(a>=0n&&b>=0n,"floor mul domain");return a*b/S},cemul=(a,b)=>ceil(a*b,S);
 const sum=a=>a.reduce((s,x)=>s+x,0n);
 for(const a of [U,T,R])assert(a.every(v=>v>0n)&&sum(a)<=S,"Hermite bounds");
 assert(l+mu<31n*S/500n&&0n<p&&2n*p<=den,"angle/probability");
 assert(6n*theta*1000000n>2605552n*S&&3n*theta>S,"path/star threshold");
 assert(7501n*7501n===7599n*7599n-7599n*7399n+7399n*7399n,"weighted star profile");
 // All operations are scaled by S; directed Taylor interval for exp(-t/S), 0<=t<=S.
 function expBounds(t){assert(0n<=t&&t<=S,"exp domain");let a=S,b=S,L=S,H=S,lo=0n;for(let j=1n;j<=16n;j++){a=a*t/(S*j);b=ceil(b*t,S*j);if(j%2n===1n){L-=b;H-=a}else{L+=a;H+=b}if(j===15n)lo=L}return [lo,H]}
 const expL=t=>expBounds(t)[0];
 function sqrtFloor(n){assert(n>=0n,"sqrt domain");if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
 function sineL(A){const h=expBounds(2n*A)[1];return sqrtFloor(max(0n,S-h)*S)}
 function poly(a,x,odd){const y=flmul(x,x);let v=0n;for(let i=a.length-1;i>=0;i--)v=a[i]+flmul(v,y);return odd?flmul(v,x):v}
 function deficit(delta){let out=0n;for(const k of [8n,10n,12n,14n,16n,24n,48n]){const n=2n*k*delta-6n*S;if(n>0n)out=max(out,n/(k*k-3n))}return out}
 function massUpper(z){const n=7501n*S-7599n*z;return min(S-z,n<=0n?0n:ceil(n,7399n))}
 function numerator(C,si,P,TR){return S+flmul(flmul(C,C),P)+flmul(flmul(C,si),TR)}
 function highLower(a,b,mode){
  const x=(S+2n*a)/3n,P=poly(U,x,true),TR=poly(T,x,false)+poly(R,x,true);
  if(mode===0){const penalty=max(0n,mu-flmul(l,deficit(theta-b)));return numerator(expL(cemul(l,S-a)+penalty),sineL(flmul(l,a)),P,TR)}
  const M=massUpper(a),base=cemul(l,M),yes=numerator(expL(base),sineL(flmul(l,a)+mu),P,TR);
  if(mode===3)return yes;
  const no=numerator(expL(base+mu),sineL(flmul(l,a)),P,TR),pp=mode===1?p:den-p;
  assert(yes>=no,"selected domination");
  return (pp*yes+(den-pp)*no)/den
 }
 // e=(1-3x)/2. For the maximum cell e, D(theta+e)-e is lower than for any smaller e (all tangent slopes < 1).
 const coeff=l+ceil(mu*S,theta);
 function midLower(a,b){const e=ceil(max(0n,S-3n*a),2n),D=max(0n,deficit(theta+e)-e),pen=max(0n,mu-flmul(l,D)),c2=expL(2n*(l+pen));return S+flmul(c2,poly(U,a,true))-cemul(coeff,e)}
 function highMargin(a,b,mode,A=alpha){return highLower(a,b,mode)-cemul(A,2n*S+2n*b)-slack}
 function midMargin(a,b,A=alpha){return midLower(a,b)-cemul(A,S+3n*b)-slack}
 function cover(lo,hi,f){const stack=[[lo,hi,0]];let cells=0,evals=0,maxDepth=0,minMargin=10n*S;
  while(stack.length){const [a,b,d]=stack.pop();const margin=f(a,b);evals++;if(margin>0n){cells++;maxDepth=Math.max(maxDepth,d);minMargin=min(minMargin,margin);continue}
   if(d>=40||b-a<=1n)throw Error("certificate failed at "+a+"/"+b+" margin "+margin);
   const m=(a+b)/2n;assert(a<m&&m<b,"partition");stack.push([m,b,d+1],[a,m,d+1])}
  return {cells,evals,maxDepth,minMargin:String(minMargin)}
 }
 const covers=[
  ["no_bonus",0n,theta,0],["low_threshold",theta,half,1],["high_threshold",half,iso,2],["isolated",iso,S,3]
 ].map(([name,a,b,mode])=>({name,...cover(a,b,(a,b)=>highMargin(a,b,mode))}));
 covers.push({name:"middle",...cover(S/5n,ceil(S,3n),midMargin)});
 const c2=expL(2n*(l+mu)),A=(S+c2)/2n;
 const end=[A-alpha,A+flmul(flmul(c2,U[0]),S/5n)-cemul(alpha,8n*S/5n),c2-alpha,c2-ceil(S,3n)].map(x=>x-slack);
 assert(end.every(x=>x>0n),"affine endpoint");
 // Negative controls: exact conservative certificates at the selected test point reject an oversized endpoint, or removing the high probability advantage.
 const test=54675n*S/100000n,lowtest=half;
 const ctrl=[highMargin(test,test,2,62605n*S/100000n),highMargin(lowtest,lowtest,0),highMargin(test,test,1)];
 assert(ctrl.every(x=>x<0n),"negative control not rejected");
 assert(slack/2n>11n*S/100000000n,"finite residual");
 return {alpha:"62604/100000",scale:String(S),lambda:"3031/50000",mu:"53/40000",p:"115/256",covers,endpoints:end.map(String),negativeControls:ctrl.map(String),totalCells:covers.reduce((a,b)=>a+b.cells,0),totalEvaluations:covers.reduce((a,b)=>a+b.evals,0),finiteResidual:"39/100000000"};
}
console.log(JSON.stringify(verify(),null,2));
