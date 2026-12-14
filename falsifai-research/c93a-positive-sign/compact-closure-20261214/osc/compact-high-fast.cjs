/* Author-side conditional compact W replay. Inputs must be original pinned blobs. */
function compactReplay(d,md,start,end){
const S=10n**50n,N=40,deg=40,FN=12,FK=64,abs=x=>x<0n?-x:x,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),R=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],Z=R(0n),O=R(1n),rat=t=>{let [a,b="1"]=String(t).split("/");return [BigInt(a),BigInt(b)]},parse=t=>R(...rat(t)),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(min(x),S),ce(max(x),S)]},sc=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],divi=(a,k)=>[fl(a[0],k),ce(a[1],k)],inv=a=>{if(a[0]<=0n)throw Error("inverse");return[fl(S*S,a[1]),ce(S*S,a[0])]},mag=a=>max(a.map(abs)),sq=a=>{let hi=mag(a),lo=a[0]<=0n&&a[1]>=0n?0n:min(a.map(abs));return[fl(lo*lo,S),ce(hi*hi,S)]},clip=a=>[max([a[0],-S]),min([a[1],S])];
function sqrt(a){const isqrt=z=>{if(z<0n)throw Error("sqrt");if(z===0n)return 0n;let x=1n<<BigInt(Math.ceil(z.toString(2).length/2));for(;;){let y=(x+z/x)/2n;if(y>=x)return x;x=y}};let l=isqrt(a[0]*S),h=isqrt(a[1]*S);return[l,h+(h*h===a[1]*S?0n:1n)]}
function atanInv(m){let a=Z;for(let k=0;k<90;k++){let t=R(1n,BigInt(2*k+1)*m**BigInt(2*k+1));a=add(a,k%2?neg(t):t)}let t=R(1n,181n*m**181n);return[a[0],a[1]+t[1]]}
const pi=sub(sc(atanInv(5n),16n),sc(atanInv(239n),4n)),h=R(1n,128n),h2=sq(h),sig=R(1n,32n),sig2=sq(sig);
if(pi[0]<=3n*S||pi[1]*7n>=22n*S)throw Error("pi");
function expPoint(x){if(x<0n)throw Error("exp domain");if(x>=128n*S)return[0n,ce(S,2n**128n)];let t=divi([x,x],128n),a=O,p=O;for(let k=1;k<=64;k++){p=divi(mul(p,t),BigInt(k));a=add(a,k%2?neg(p):p)}let err=mag(divi(mul(p,t),65n));a=[max([0n,a[0]-err]),min([S,a[1]])];for(let j=0;j<7;j++)a=sq(a);return a}
function exneg(a){if(a[0]<0n)throw Error("exp input");return[expPoint(a[1])[0],expPoint(a[0])[1]]}
function phase(sn,sd,yn,yd){let den=sd*yd,num=sn*yn;num-=fl(2n*num+den,2n*den)*den;let t=divi(mul(pi,R(num,den)),2n),t2=sq(t);if(mag(t)>S)throw Error("phase reduction");let ss=t,cc=O,ps=t,pc=O;for(let k=1;k<=34;k++){ps=divi(mul(ps,t2),BigInt((2*k)*(2*k+1)));pc=divi(mul(pc,t2),BigInt((2*k-1)*(2*k)));ss=add(ss,k%2?neg(ps):ps);cc=add(cc,k%2?neg(pc):pc)}let es=mag(divi(mul(ps,t2),70n*71n)),ec=mag(divi(mul(pc,t2),69n*70n));ss=[ss[0]-es,ss[1]+es];cc=[cc[0]-ec,cc[1]+ec];for(let i=0;i<2;i++){let s=sc(mul(ss,cc),2n),c=sub(sq(cc),sq(ss));ss=clip(s);cc=clip(c)}return [ss,cc]}
if(d.r!=="2752003/5000000"||d.gauss.length!==1130||d.psi.length!==21||d.pm.length!==1||d.pm[0][0]!==d.r||d.pm[0][1]!=="199/200"||md.scale!==String(S)||md.N!==960||md.n!==48||md.B!==20||md.M!==140||md.identities!==11711||md.panels.length!==20||start<0||end>6656||end<=start)throw Error("source shape");
let wsum=0n,rows=d.gauss.map(row=>{let [an,ad]=rat(row[0]),[sn,sd]=rat(row[1]),[cn,cd]=rat(row[2]);if(an<2n*ad||an>2048n*ad||sn<0n||sn>75n*sd||row.length>3&&row[3]!==0)throw Error("source range");let a=R(an,ad),c=R(cn,cd),s=R(sn,sd);wsum+=ce(abs(cn)*S,cd);return{sn,sd,s,c,p:mul(pi,a),q:mul(pi,inv(a)),amp:sc(inv(sqrt(a)),2n),freq:sc(mul(pi,s),2n)}});
if(wsum>=2200000n*S)throw Error("weight sum");
const H=2200000n*(2n*3n**7n+6n*3n**15n)+3n;if(H>=200000000000000n)throw Error("Cauchy bound");
const tail=ce(S*H*4n,3n*4n**BigInt(N+1)),ferr=BigInt(md.interpolationErrorScaled)+ce(S*14000000n,32n**13n*factorial(13))+ce(S*28000000n*10n**65n,factorial(65));
function factorial(n){let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v}
const pmom=md.panels.map(p=>{if(p.length!==141)throw Error("panel length");return p.map(v=>{let q=v.map(BigInt);if(q[0]>q[1])throw Error("reversed panel interval");return q})});
const rn=2752003n,rd=5000000n,dx=R(rn,rd*40n),xfac=sc(mul(pi,h),2n);
if(ferr>=S/10n**14n)throw Error("Fourier remainder");
const fac=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},bin=(n,k)=>k<0||k>n?0n:fac(n)/(fac(k)*fac(n-k));
const binom=Array.from({length:deg+1},(_,n)=>Array.from({length:n+1},(_,k)=>bin(n,k)));
function realSeries(p,u,skip){
const distance=u[0]<=0n&&u[1]>=0n?0n:min(u.map(abs)),dis=sub([distance,distance],sig);
if(dis[0]>=0n&&mul(p,sub(sq(dis),sig2))[0]>=128n*S){skip.count++;return null}
let a=neg(sc(mul(mul(p,u),h),2n)),b=neg(sc(mul(p,h2),2n)),c=[exneg(mul(p,sq(u)))];
c.push(mul(a,c[0]));for(let n=2;n<=N;n++)c.push(divi(add(mul(a,c[n-1]),mul(b,c[n-2])),BigInt(n)));return c}
function complexSeries(p,freq,y,sn,sd,yn,yd){let [si,co]=phase(sn,sd,yn,yd),e=exneg(mul(p,sq(y))),a=neg(sc(mul(mul(p,y),h),2n)),b=mul(freq,h),c=neg(sc(mul(p,h2),2n)),rr=[mul(e,co)],ii=[mul(e,si)];
for(let n=1;n<=N;n++){let re=sub(mul(a,rr[n-1]),mul(b,ii[n-1])),im=add(mul(a,ii[n-1]),mul(b,rr[n-1]));if(n>=2){re=add(re,mul(c,rr[n-2]));im=add(im,mul(c,ii[n-2]))}rr.push(divi(re,BigInt(n)));ii.push(divi(im,BigInt(n)))}return rr}
// 2 integral_0^r P(x) cos(2*pi*y*x) dx; Taylor in cell variable t.
function polyAt(y,yn,yd){
 let out=Array.from({length:N+1},()=>Z),beta=sc(mul(mul(pi,y),dx),2n);
 if(beta[0]<0n||beta[1]>=10n*S)throw Error("panel phase range");
 let terms=[O];for(let k=1;k<=FK;k++)terms.push(divi(mul(terms[k-1],beta),BigInt(k)));
 for(let b=0;b<20;b++){
  let x0=R(rn*BigInt(2*b+1),rd*40n),[si,co]=phase(rn*BigInt(2*b+1),rd*40n,yn,yd),cs=[],ss=[];
  for(let l=0;l<=FN;l++){let ev=Z,od=Z;for(let k=0;k<=FK;k++){let v=mul(terms[k],pmom[b][k+l]);if(k%4>=2)v=neg(v);if(k%2)od=add(od,v);else ev=add(ev,v)}cs.push(sub(mul(co,ev),mul(si,od)));ss.push(add(mul(si,ev),mul(co,od)))}
  let p=[O],a=mul(xfac,x0),z=mul(xfac,dx);
  for(let k=0;k<=FN;k++){let v=Z;for(let l=0;l<p.length;l++)v=add(v,mul(p[l],k%2?ss[l]:cs[l]));if(k%4===1||k%4===2)v=neg(v);out[k]=add(out[k],v);if(k<FN){let q=Array.from({length:p.length+1},()=>Z);for(let l=0;l<p.length;l++){q[l]=add(q[l],mul(a,p[l]));q[l+1]=add(q[l+1],mul(z,p[l]))}p=q.map(v=>divi(v,BigInt(k+1)))}}
 }
 out=out.map(v=>mul(sc(dx,2n),v));out[0]=add(out[0],O);return out;
}
function bernstein(p){let q=Array.from({length:deg+1},()=>Z);for(let i=0;i<=deg;i++)for(let j=i;j<=deg;j++)q[i]=add(q[i],sc(p[j],((j-i)%2?-1n:1n)*(2n**BigInt(i))*binom[j][i]));let b=[];for(let k=0;k<=deg;k++){let v=Z;for(let i=0;i<=k;i++)v=add(v,divi(sc(q[i],binom[k][i]),binom[deg][i]));b.push(v)}return b}
function split(b){let l=[b[0]],r=[b[b.length-1]],v=b;while(v.length>1){v=Array.from({length:v.length-1},(_,i)=>divi(add(v[i],v[i+1]),2n));l.push(v[0]);r.push(v[v.length-1])}return[l,r.reverse()]}
function cover(b,threshold){let todo=[[b,0,0n]],count=0,maxdepth=0,minlow=null;while(todo.length){let [c,dep,idx]=todo.pop(),low=min(c.map(z=>z[0]));if(low>=threshold){count++;maxdepth=Math.max(maxdepth,dep);minlow=minlow===null?low:min([minlow,low]);continue}if(dep===18)return{pass:false,depth:dep,idx:String(idx),lower:String(low),upper:String(max(c.map(z=>z[1])))};let [l,r]=split(c);todo.push([r,dep+1,idx*2n+1n],[l,dep+1,idx*2n])}return{pass:true,count,maxdepth,minlow:String(minlow)}}
let results=[];
for(let i=start;i<end;i++){let yn=257n+2n*BigInt(i),yd=128n,y=R(yn,yd),p=polyAt(y,yn,yd),skip={count:0},skipWeight=0n,fSkip=0n,fSkipCount=0;for(let row of rows){let g=realSeries(row.p,sub(y,row.s),skip),gg=realSeries(row.p,add(y,row.s),skip),f=mul(row.q,sq(sub(y,h)))[0]>=64n*S?null:complexSeries(row.q,row.freq,y,row.sn,row.sd,yn,yd);if(!f){fSkip+=mag(mul(row.c,row.amp));fSkipCount++}if(!g)skipWeight+=mag(row.c);if(!gg)skipWeight+=mag(row.c);if(!g&&!gg&&!f)continue;for(let k=0;k<=N;k++){let u=sub(add(g?g[k]:Z,gg?gg[k]:Z),f?mul(row.amp,f[k]):Z);p[k]=sub(p[k],mul(row.c,u))}}
let [rn,rd]=rat(d.r),pc=complexSeries(Z,sc(mul(pi,R(rn,rd)),2n),y,rn,rd,yn,yd),weight=R(199n,200n);for(let k=0;k<=N;k++)p[k]=sub(p[k],mul(weight,pc[k]));
let err=tail+ferr+ce(skipWeight,2n**128n)+ce(fSkip,2n**64n),threshold=S/100000n+err,b=bernstein(p),c=cover(b,threshold);
results.push({i,lo:String(128+i)+"/64",hi:String(129+i)+"/64",skipped:skip.count,fourierSkipped:fSkipCount,error:String(err),centerInterval:p[0].map(String),coverage:c,certifiedLower:c.pass?String(BigInt(c.minlow)-err):null,unsupportedMarginRejected:min(b.map(z=>z[0]))<S});
if(!c.pass)break;
}
return{scale:String(S),start,end,degreeV:N,degreeF:FN,phaseDegree:FK,H:String(H),tail:String(tail),ferr:String(ferr),results};
}

const fs=require('fs'),crypto=require('crypto');const read=(p,expected)=>{const raw=fs.readFileSync(p),sha=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');if(sha!==expected)throw Error('source Git blob');return JSON.parse(raw)};const d=read(process.argv[2],'20619f5bca2f11c91b847f197a8cb15171502e87');const m=JSON.parse(fs.readFileSync(process.argv[3]));const result=compactReplay(d,m,Number(process.argv[4]),Number(process.argv[5]));console.log(JSON.stringify(result,null,2));if(!result.results.every(x=>x.coverage.pass)||result.results.length!==result.end-result.start)process.exitCode=1;
