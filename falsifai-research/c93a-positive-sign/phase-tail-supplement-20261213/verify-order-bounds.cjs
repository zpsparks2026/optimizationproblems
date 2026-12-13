// Original author-side audit; no native or external receipt.
function orderBounds(d){
const S=10n**60n,w=785n,abs=x=>x<0n?-x:x,ce=(a,b)=>(a+b-1n)/b,up=(a,b=1n)=>ce(a*S,b),mul=(a,b)=>ce(a*b,S),pow=(a,k)=>{let b=S;for(let j=0;j<k;j++)b=mul(b,a);return b},rat=t=>{let[a,b="1"]=String(t).split("/");return[BigInt(a),BigInt(b)]},sqrtfloor=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrtup=n=>{let x=sqrtfloor(n*S);return x*x===n*S?x:x+1n},pi=up(22n,7n),r=up(...rat(d.r)),orders=[32,34,36,38,40,42,44,46,48],mmax=48,fac=[1n],mu=[S,S],B=[];
for(let k=1;k<=mmax;k++)fac[k]=fac[k-1]*BigInt(k);
for(let k=2;k<=mmax;k++)mu[k]=ce(mu[k-2]*BigInt(k-1),2n);
for(let m of orders)B.push(Array.from({length:m+1},(_,k)=>fac[m]/(fac[k]*fac[m-k])));
let bounds=orders.map(m=>({m,translated:0n,oscillating:0n,poly:0n,point:0n}));let rt=orders.map(m=>{let z=2n**BigInt(m)*fac[m],a=sqrtfloor(z);return a*a===z?a:a+1n});
function pows(a){let p=[S];for(let k=1;k<=mmax;k++)p.push(mul(p[k-1],a));return p}
if(d.gauss.length!==1130||d.r!=="2752003/5000000"||d.pm.length!==1||d.pm[0][1]!=="199/200")throw Error("shape");
for(let [a,s,c,k] of d.gauss){let [an,ad]=rat(a),[sn,sd]=rat(s),[cn,cd]=rat(c);if(an<2n*ad||an>2048n*ad||sn<0n||sn>75n*sd||k!==0)throw Error("domain");
let p=ce(pi*an,ad),p2=ce(pi*ad,an),f=ce(2n*pi*sn,sd),wgt=up(abs(cn),cd),root=sqrtfloor(an*S*S/ad),amp=ce(2n*S*S,root),P=pows(ce(p,w*w)),F=pows(ce(f,w)),L=pows(ce(2n*sqrtup(p2),w));
for(let i=0;i<orders.length;i++){let m=orders[i],x=bounds[i],ta=ce(mul(sqrtup(p),P[m/2-1])*4n*rt[i],w*w),ob=0n;for(let j=0;j<=m;j++)ob+=mul(mul(F[m-j],L[j]),mu[j])*B[i][j];x.translated+=mul(wgt,ta);x.oscillating+=mul(wgt,mul(mul(2n*r,amp),ob))}
}
let fpoint=mul(2n*pi,r),pnt=up(199n,200n);
for(let x of bounds){let m=x.m;for(let j=0;j<d.psi.length;j++)if(2*j>=m){let [qn,qd]=rat(d.psi[j]),k=2*j-m,facRatio=1n;for(let i=k+1;i<=2*j;i++)facRatio*=BigInt(i);x.poly+=ce(mul(2n*up(abs(qn),qd),pow(r,k+1))*facRatio,BigInt(k+1)*w**BigInt(m))}
x.point=mul(mul(2n*r,pnt),pow(ce(fpoint,w),m));
x.total=x.translated+x.oscillating+x.poly+x.point;
}
return {scale:String(S),omega:String(w),bounds:bounds.map(x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,String(v)]))),scope:"Author-side exact upper bounds for 2*integral_0^r |h^(m)| / 785^m. pi<22/7, translated Hermite L1, Gaussian Fourier moment bound, exact polynomial absolute-term integral; no native receipt."};
}
const fs=require('fs'),crypto=require('crypto');const b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='20619f5bca2f11c91b847f197a8cb15171502e87')throw Error('source pin');console.log(JSON.stringify(orderBounds(JSON.parse(b)),null,2));
