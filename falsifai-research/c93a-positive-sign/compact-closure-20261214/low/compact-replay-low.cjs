/* Author-side conditional compact W replay on [r,1]. Inputs must be original pinned blobs. */
function compactReplayLow(d,md,start,end){
const S=10n**50n,N=40,K=22,deg=44,abs=x=>x<0n?-x:x,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),R=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],Z=R(0n),O=R(1n),rat=t=>{let [a,b="1"]=String(t).split("/");return [BigInt(a),BigInt(b)]},parse=t=>R(...rat(t)),add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fl(min(x),S),ce(max(x),S)]},sc=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],divi=(a,k)=>[fl(a[0],k),ce(a[1],k)],inv=a=>{if(a[0]<=0n)throw Error("inverse");return[fl(S*S,a[1]),ce(S*S,a[0])]},mag=a=>max(a.map(abs)),sq=a=>{let hi=mag(a),lo=a[0]<=0n&&a[1]>=0n?0n:min(a.map(abs));return[fl(lo*lo,S),ce(hi*hi,S)]},clip=a=>[max([a[0],-S]),min([a[1],S])];
function sqrt(a){const isqrt=z=>{if(z<0n)throw Error("sqrt");if(z===0n)return 0n;let x=1n<<BigInt(Math.ceil(z.toString(2).length/2));for(;;){let y=(x+z/x)/2n;if(y>=x)return x;x=y}};let l=isqrt(a[0]*S),h=isqrt(a[1]*S);return[l,h+(h*h===a[1]*S?0n:1n)]}
function atanInv(m){let a=Z;for(let k=0;k<90;k++){let t=R(1n,BigInt(2*k+1)*m**BigInt(2*k+1));a=add(a,k%2?neg(t):t)}let t=R(1n,181n*m**181n);return[a[0],a[1]+t[1]]}
const pi=sub(sc(atanInv(5n),16n),sc(atanInv(239n),4n)),h=R(2247997n,5000000n*58n),h2=sq(h),sig=R(1n,32n),sig2=sq(sig);
if(pi[0]<=3n*S||pi[1]*7n>=22n*S||h[1]*128n>S)throw Error("pi or cell width");
function expPoint(x){if(x<0n)throw Error("exp domain");if(x>=128n*S)return[0n,ce(S,2n**128n)];let t=divi([x,x],128n),a=O,p=O;for(let k=1;k<=64;k++){p=divi(mul(p,t),BigInt(k));a=add(a,k%2?neg(p):p)}let err=mag(divi(mul(p,t),65n));a=[max([0n,a[0]-err]),min([S,a[1]])];for(let j=0;j<7;j++)a=sq(a);return a}
function exneg(a){if(a[0]<0n)throw Error("exp input");return[expPoint(a[1])[0],expPoint(a[0])[1]]}
function phase(sn,sd,yn,yd){let den=sd*yd,num=sn*yn;num-=fl(2n*num+den,2n*den)*den;let t=divi(mul(pi,R(num,den)),2n),t2=sq(t);if(mag(t)>S)throw Error("phase reduction");let ss=t,cc=O,ps=t,pc=O;for(let k=1;k<=34;k++){ps=divi(mul(ps,t2),BigInt((2*k)*(2*k+1)));pc=divi(mul(pc,t2),BigInt((2*k-1)*(2*k)));ss=add(ss,k%2?neg(ps):ps);cc=add(cc,k%2?neg(pc):pc)}let es=mag(divi(mul(ps,t2),70n*71n)),ec=mag(divi(mul(pc,t2),69n*70n));ss=[ss[0]-es,ss[1]+es];cc=[cc[0]-ec,cc[1]+ec];for(let i=0;i<2;i++){let s=sc(mul(ss,cc),2n),c=sub(sq(cc),sq(ss));ss=clip(s);cc=clip(c)}return [ss,cc]}
if(d.r!=="2752003/5000000"||d.gauss.length!==1130||d.psi.length!==21||d.pm.length!==1||d.pm[0][0]!==d.r||d.pm[0][1]!=="199/200"||md.scale!==String(S)||md.momentResidualIntervals.length!==61||start<0||end>29||end<=start)throw Error("source shape");
let wsum=0n,rows=d.gauss.map(row=>{let [an,ad]=rat(row[0]),[sn,sd]=rat(row[1]),[cn,cd]=rat(row[2]);if(an<2n*ad||an>2048n*ad||sn<0n||sn>75n*sd||row.length>3&&row[3]!==0)throw Error("source range");let a=R(an,ad),c=R(cn,cd),s=R(sn,sd);wsum+=ce(abs(cn)*S,cd);return{sn,sd,s,c,p:mul(pi,a),q:mul(pi,inv(a)),amp:sc(inv(sqrt(a)),2n),freq:sc(mul(pi,s),2n)}});
if(wsum>=2200000n*S)throw Error("weight sum");
const H=2200000n*(2n*3n**7n+6n*3n**15n)+3n;if(H>=200000000000000n)throw Error("Cauchy bound");
const tail=ce(S*H*4n,3n*4n**BigInt(N+1)),ferr=8n*10n**39n;
const r0=R(550400601n,1000000000n),ri2=sq(inv(r0)),psi=d.psi.map(parse);let coeff=[],pw=O;
for(let k=0;k<=K;k++){let [a,b]=md.momentResidualIntervals[k].map(BigInt);if(a>b)throw Error("moment interval");let mid=(a+b)/2n;coeff.push(add(k<psi.length?psi[k]:Z,mul([mid,mid],pw)));pw=mul(pw,ri2)}
const fac=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},bin=(n,k)=>k<0||k>n?0n:fac(n)/(fac(k)*fac(n-k));
const binom=Array.from({length:deg+1},(_,n)=>Array.from({length:n+1},(_,k)=>bin(n,k)));
function realSeries(p,u,skip){
const distance=u[0]<=0n&&u[1]>=0n?0n:min(u.map(abs)),dis=sub([distance,distance],sig);
if(dis[0]>=0n&&mul(p,sub(sq(dis),sig2))[0]>=128n*S){skip.count++;return null}
let a=neg(sc(mul(mul(p,u),h),2n)),b=neg(sc(mul(p,h2),2n)),c=[exneg(mul(p,sq(u)))];
c.push(mul(a,c[0]));for(let n=2;n<=N;n++)c.push(divi(add(mul(a,c[n-1]),mul(b,c[n-2])),BigInt(n)));return c}
function complexSeries(p,freq,y,sn,sd,yn,yd){let [si,co]=phase(sn,sd,yn,yd),e=exneg(mul(p,sq(y))),a=neg(sc(mul(mul(p,y),h),2n)),b=mul(freq,h),c=neg(sc(mul(p,h2),2n)),rr=[mul(e,co)],ii=[mul(e,si)];
for(let n=1;n<=N;n++){let re=sub(mul(a,rr[n-1]),mul(b,ii[n-1])),im=add(mul(a,ii[n-1]),mul(b,rr[n-1]));if(n>=2){re=add(re,mul(c,rr[n-2]));im=add(im,mul(c,ii[n-2]))}rr.push(divi(re,BigInt(n)));ii.push(divi(im,BigInt(n)))}return rr}
function polyAt(y){let y2=[sq(y),sc(mul(y,h),2n),h2],p=[coeff[K]];for(let k=K-1;k>=0;k--){let q=Array.from({length:p.length+2},()=>Z);for(let i=0;i<p.length;i++)for(let j=0;j<3;j++)q[i+j]=add(q[i+j],mul(p[i],y2[j]));q[0]=add(q[0],coeff[k]);p=q}p[0]=add(p[0],O);return p}
function bernstein(p){let q=Array.from({length:deg+1},()=>Z);for(let i=0;i<=deg;i++)for(let j=i;j<=deg;j++)q[i]=add(q[i],sc(p[j],((j-i)%2?-1n:1n)*(2n**BigInt(i))*binom[j][i]));let b=[];for(let k=0;k<=deg;k++){let v=Z;for(let i=0;i<=k;i++)v=add(v,divi(sc(q[i],binom[k][i]),binom[deg][i]));b.push(v)}return b}
function split(b){let l=[b[0]],r=[b[b.length-1]],v=b;while(v.length>1){v=Array.from({length:v.length-1},(_,i)=>divi(add(v[i],v[i+1]),2n));l.push(v[0]);r.push(v[v.length-1])}return[l,r.reverse()]}
function cover(b,threshold){let todo=[[b,0,0n]],count=0,maxdepth=0,minlow=null;while(todo.length){let [c,dep,idx]=todo.pop(),low=min(c.map(z=>z[0]));if(low>=threshold){count++;maxdepth=Math.max(maxdepth,dep);minlow=minlow===null?low:min([minlow,low]);continue}if(dep===18)return{pass:false,depth:dep,idx:String(idx),lower:String(low),upper:String(max(c.map(z=>z[1])))};let [l,r]=split(c);todo.push([r,dep+1,idx*2n+1n],[l,dep+1,idx*2n])}return{pass:true,count,maxdepth,minlow:String(minlow)}}
let results=[];
for(let i=start;i<end;i++){let yn=2752003n*58n+2247997n*(2n*BigInt(i)+1n),yd=5000000n*58n,y=R(yn,yd),p=polyAt(y),skip={count:0},skipWeight=0n;for(let row of rows){let g=realSeries(row.p,sub(y,row.s),skip),gg=realSeries(row.p,add(y,row.s),skip),f=complexSeries(row.q,row.freq,y,row.sn,row.sd,yn,yd);if(!g)skipWeight+=mag(row.c);if(!gg)skipWeight+=mag(row.c);for(let k=0;k<=N;k++){let u=sub(add(g?g[k]:Z,gg?gg[k]:Z),mul(row.amp,f[k]));p[k]=sub(p[k],mul(row.c,u))}}
let [rn,rd]=rat(d.r),pc=complexSeries(Z,sc(mul(pi,R(rn,rd)),2n),y,rn,rd,yn,yd),weight=R(199n,200n);for(let k=0;k<=N;k++)p[k]=sub(p[k],mul(weight,pc[k]));
let err=tail+ferr+ce(skipWeight,2n**128n),threshold=S/100000n+err,b=bernstein(p),c=cover(b,threshold);
results.push({i,lo:String(2752003n*29n+2247997n*BigInt(i))+"/145000000",hi:String(2752003n*29n+2247997n*BigInt(i+1))+"/145000000",skipped:skip.count,error:String(err),centerInterval:p[0].map(String),coverage:c,certifiedLower:c.pass?String(BigInt(c.minlow)-err):null});
if(!c.pass)break;
}
return{scale:String(S),start,end,degreeV:N,degreeF:deg,H:String(H),tail:String(tail),ferr:String(ferr),results};
}
const fs=require('fs'),crypto=require('crypto');const read=(p,expected)=>{const raw=fs.readFileSync(p),sha=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');if(sha!==expected)throw Error('source Git blob');return JSON.parse(raw)};const d=read(process.argv[2],'20619f5bca2f11c91b847f197a8cb15171502e87'),m=read(process.argv[3],'7fb3c4ede6ef62f379698484270d9e2631ca1ff9');const result=compactReplayLow(d,m,Number(process.argv[4]),Number(process.argv[5]));console.log(JSON.stringify(result,null,2));if(!result.results.every(x=>x.coverage.pass)||result.results.length!==result.end-result.start)process.exitCode=1;
