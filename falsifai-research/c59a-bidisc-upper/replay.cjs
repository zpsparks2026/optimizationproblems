function replay(){
const S=10n**150n, a=218334607977619964460905243096961842278610297489504221997068245754127031n,b=177947722723220134888963044422193437000000000000000000000000000000000000n,d=281665392022380035539094756903038157721389702510495778002931754245872969n;
function floor(n,d){if(d<=0n)throw Error("den");return n>=0n?n/d:-((-n+d-1n)/d)}
function ceil(n,d){return -floor(-n,d)}
function sqr(n){return n*n}
function sqrt(n){if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function I(n,d=1n){return [floor(n*S,d),ceil(n*S,d)]}
function add(x,y){return [x[0]+y[0],x[1]+y[1]]}
function neg(x){return [-x[1],-x[0]]}
function mul(x,y){let p=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return [floor(p[0],S),ceil(p[3],S)]}
function abs(x){let a=x[0]<0n?-x[0]:x[0],b=x[1]<0n?-x[1]:x[1];return [x[0]<=0n&&x[1]>=0n?0n:a<b?a:b,a>b?a:b]}
function mag(x,y){let [al,ah]=abs(x),[bl,bh]=abs(y);let h=sqr(ah)+sqr(bh),v=sqrt(h);return [sqrt(sqr(al)+sqr(bl)),v*v===h?v:v+1n]}
const zero=I(0n),one=I(1n);const C0=[zero,zero];
function plus(x,y){return [add(x[0],y[0]),add(x[1],y[1])]}
function times(x,y){return [add(mul(x[0],y[0]),neg(mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))]}
function minus(x){return [neg(x[0]),neg(x[1])]}
function qdec(v){let [x,y=""]=v.split(".");return [BigInt(x+y),10n**BigInt(y.length)]}
function show(x){return x.map(n=>n.toString())}
function weighted(rtext,N,schur=false){
 let [p,q]=qdec(rtext);let R=I(p,q),R2=mul(R,R);let E=10n**70n;
 let A=I(a,d),B=I(b,d);
 // H = (1+i*s(z+w)-zw)/(1-c(z+w)+zw). For Schur (E D - N)/(E D+N), normalize by E+1.
 let lin,diag,ns,nd,n0;
 if(!schur){lin=[mul(A,R),zero];diag=[neg(R2),zero];ns=[zero,mul(B,R)];nd=[neg(R2),zero];n0=[one,zero]}
 else{
 lin=[mul(I(E*a,(E+1n)*d),R),neg(mul(I(b,(E+1n)*d),R))];
 diag=[neg(mul(I(E-1n,E+1n),R2)),zero];
 ns=[neg(mul(I(E*a,(E+1n)*d),R)),neg(mul(I(b,(E+1n)*d),R))];
 nd=[R2,zero];n0=[I(E-1n,E+1n),zero];
 }
 let prev=[],last=[],sum=schur?mag(...n0):zero,out={};
 for(let n=0;n<=N;n++){let cur=[];for(let j=0;j<=n;j++){let k=n-j,v=n===0?n0:n===1?ns:j===1&&k===1?nd:C0;if(j)v=plus(v,times(lin,prev[j-1]));if(k)v=plus(v,times(lin,prev[j]));if(j&&k)v=plus(v,times(diag,last[j-1]));cur.push(v);if(n)sum=add(sum,mag(...v))}
 last=prev;prev=cur;if([60,94,112,128].includes(n))out[n]=show(add(sum,neg(one)))}
 return out
}
const old="0.302825279490987594821834194063173855726",newR="0.302825279490987594821834194063173855725667276928270628",bad="0.302825279490987594821834194063173855725667276928270627";
let u={unitary:a*a+b*b===d*d,scale:S.toString(),oldH:weighted(old,94),newH:weighted(newR,128),newSchur:weighted(newR,128,true),belowSchur:weighted(bad,128,true)};
if(!u.unitary||BigInt(u.oldH[94][0])<=0n||BigInt(u.newH[94][1])>=0n||BigInt(u.newH[128][0])<=0n||BigInt(u.newSchur[128][0])<=0n||BigInt(u.belowSchur[128][1])>=0n)throw Error("controls");

 return u;
}
console.log(JSON.stringify(replay(),null,2));
