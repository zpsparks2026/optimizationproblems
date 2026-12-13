function verifyInputDigest(base64,expected){const must=(x,s)=>{if(!x)throw Error(s)};
 function decode(b64){let s=b64.replace(/\s/g,""), alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";must(s.length%4===0&&/^[A-Za-z0-9+/]*={0,2}$/.test(s),"bad base64");let bytes=[];for(let i=0;i<s.length;i+=4){let a=alphabet.indexOf(s[i]),b=alphabet.indexOf(s[i+1]),c=alphabet.indexOf(s[i+2]),d=alphabet.indexOf(s[i+3]);bytes.push((a<<2)|(b>>4));if(c>=0)bytes.push(((b&15)<<4)|(c>>2));if(d>=0)bytes.push(((c&3)<<6)|d)}return Uint8Array.from(bytes)}
 function hash(bytes){const primes=[];for(let p=2;primes.length<64;p++)if(!primes.some(q=>p%q===0))primes.push(p);
 const root=(a,k)=>{let l=0n,h=1n;while(h**k<=a)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m**k<=a)l=m;else h=m}return l};
 const K=primes.map(p=>Number(root(BigInt(p)<<96n,3n)&0xffffffffn)),H=primes.slice(0,8).map(p=>Number(root(BigInt(p)<<64n,2n)&0xffffffffn));
 let pad=new Uint8Array(Math.ceil((bytes.length+9)/64)*64);pad.set(bytes);pad[bytes.length]=128;let bits=BigInt(bytes.length)*8n;for(let i=0;i<8;i++)pad[pad.length-1-i]=Number((bits>>BigInt(i*8))&255n);
 const r=(x,n)=>(x>>>n)|(x<<(32-n)),w=new Uint32Array(64),v=new DataView(pad.buffer);
 for(let off=0;off<pad.length;off+=64){for(let j=0;j<16;j++)w[j]=v.getUint32(off+4*j);for(let j=16;j<64;j++){let a=w[j-15],b=w[j-2];w[j]=(w[j-16]+(r(a,7)^r(a,18)^(a>>>3))+w[j-7]+(r(b,17)^r(b,19)^(b>>>10)))>>>0}
 let [a,b,c,d,e,f,g,h]=H;for(let i=0;i<64;i++){let u=(h+(r(e,6)^r(e,11)^r(e,25))+((e&f)^(~e&g))+K[i]+w[i])>>>0,t=((r(a,2)^r(a,13)^r(a,22))+((a&b)^(a&c)^(b&c)))>>>0;[a,b,c,d,e,f,g,h]=[(u+t)>>>0,a,b,c,(d+u)>>>0,e,f,g]}[a,b,c,d,e,f,g,h].forEach((x,i)=>H[i]=(H[i]+x)>>>0)}
 return H.map(x=>x.toString(16).padStart(8,"0")).join("")}

 must(hash(Uint8Array.from([97,98,99]))==='ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad','sha self-test');must(hash(decode(base64))===expected,'source input digest');return expected;}
function parseExactSource(raw){return JSON.parse(raw.replace(/"(?:\\.|[^"\\])*"|-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?/g,x=>x[0]==='"'?x:JSON.stringify(x)));}
function verifyFeatures(base64,meta,lossless,red=null){
 const fail=(x,s)=>{if(!x)throw Error(s)},abs=x=>x<0n?-x:x,min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
 const Q=1n<<384n,S=1n<<80n,B=1n<<42n,MQ=1n<<40n;
 const floor=(a,b)=>{fail(b>0n,"positive denominator");let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ceil=(a,b)=>-floor(-a,b);
 const rat=(n,d=1n)=>[floor(n*Q,d),ceil(n*Q,d)], add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(z.reduce(min),Q),ceil(z.reduce(max),Q)]};
 const div=(a,b)=>{fail(b[0]>0n,"interval positive divisor");let z=[floor(a[0]*Q,b[0]),floor(a[0]*Q,b[1]),floor(a[1]*Q,b[0]),floor(a[1]*Q,b[1])],w=[ceil(a[0]*Q,b[0]),ceil(a[0]*Q,b[1]),ceil(a[1]*Q,b[0]),ceil(a[1]*Q,b[1])];return[z.reduce(min),w.reduce(max)]};
 const scale=(a,n,d=1n)=>{fail(d>0n,"scale denominator");let x=a[0]*n,y=a[1]*n;return[floor(min(x,y),d),ceil(max(x,y),d)]};
 const isqrt=n=>{fail(n>=0n,"sqrt sign");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
 const sqrt=a=>{fail(a[0]>=0n,"sqrt interval sign");let lo=isqrt(a[0]*Q),hi=isqrt(a[1]*Q);return[lo,hi*hi===a[1]*Q?hi:hi+1n]};
 const around=(a,b)=>[a[0]-b[1],a[1]+b[1]];
 const zero=[0n,0n],one=[Q,Q];
 function atanInv(d){let x=zero,p=d;for(let k=0;k<200;k++){let t=rat(1n,p*BigInt(2*k+1));x=k%2?sub(x,t):add(x,t);p*=d*d}return around(x,rat(1n,p*401n))}
 const pi=sub(scale(atanInv(5n),16n),scale(atanInv(239n),4n)),normal=sqrt(scale(pi,2n));
 const readFrac=s=>{let a=String(s).split("/");fail(a.length<=2&&/^-?\d+$/.test(a[0])&&(!a[1]||/^\d+$/.test(a[1])),"fraction");return [BigInt(a[0]),BigInt(a[1]||1)]};
 const exactScale=(s,z)=>{let [n,d]=readFrac(s);fail(d>0n&&n*z%d===0n,"inexact metadata scale");return n*z/d};
 function decode(s){const abc="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";s=s.replace(/\s/g,"");fail(s.length%4===0&&/^[A-Za-z0-9+/]*={0,2}$/.test(s),"base64");let out=[];for(let i=0;i<s.length;i+=4){let a=abc.indexOf(s[i]),b=abc.indexOf(s[i+1]),c=abc.indexOf(s[i+2]),d=abc.indexOf(s[i+3]);out.push((a<<2)|(b>>4));if(c>=0)out.push(((b&15)<<4)|(c>>2));if(d>=0)out.push(((c&3)<<6)|d)}return Uint8Array.from(out)}
 let bytes=decode(base64),v=new DataView(bytes.buffer),N=v.getUint32(8,true),off=24;
 fail(String.fromCharCode(...bytes.slice(0,8))==="KGHAT001"&&N===meta.n&&N%2===1&&N>=5&&Number.isSafeInteger(meta.row)&&meta.row>=0&&meta.row<35&&v.getUint32(12,true)===42&&v.getUint32(16,true)===40&&v.getUint32(20,true)===44&&bytes.length===24+8*(1936+44+22*N),"input shape");
 const get=()=>{let x=v.getBigInt64(off,true);off+=8;return x};let Mi=Array.from({length:44},()=>Array.from({length:44},get)),Li=Array.from({length:44},get),Hi=Array.from({length:22},()=>Array.from({length:N},get));
 if(red==="feature")Hi[0][N>>1]+=1n;
 if(red==="matrix")Mi[0][0]+=1n;
 const counts=meta.counts;fail(counts.length===36&&counts.every((x,j)=>Number.isSafeInteger(x)&&x>0&&x<=100000&&x===counts[35-j]),"grid counts");
 const middle=(N-1)/2;
 let panels=[],idx=middle;for(let j=18;j<36;j++){let n=BigInt(counts[j]);for(let k=0n;k<n;k++){let den=4n*n,a=BigInt(j-18)*2n*n+2n*k;panels.push({a:[a,den],m:[a+1n,den],b:[a+2n,den],idx});idx+=2}}fail(idx===N-1,"grid endpoint count");
 const gcd=(a,b)=>{a=abs(a);while(b){let t=a%b;a=b;b=t}return a};
 const endpointCache=new Map(),factorial=[1n];for(let j=1;j<=21;j++)factorial.push(factorial[j-1]*BigInt(j));const norms=factorial.map(x=>sqrt(rat(x)));
 function endpoint(nd){let [n,d]=nd,g=gcd(n,d);n/=g;d/=g;let key=n+"/"+d;if(endpointCache.has(key))return endpointCache.get(key);
 fail(n>=0n&&n<=9n*d,"endpoint domain");let x=rat(n,d),w=rat(n*n,2n*d*d),term=one,exp=one,integral=one;
 for(let k=1;k<=384;k++){term=scale(mul(term,w),1n,BigInt(k));let z=scale(term,1n,BigInt(2*k+1));exp=k%2?sub(exp,term):add(exp,term);integral=k%2?sub(integral,z):add(integral,z)}
 let rem=scale(mul(term,w),1n,385n);exp=around(exp,rem);integral=around(integral,scale(rem,1n,771n));
 let phi=div(exp,normal),cdf=div(mul(x,integral),normal);fail(phi[0]>0n,"density");
 let h=[one,x];for(let k=1;k<21;k++)h.push(sub(mul(x,h[k]),scale(h[k-1],BigInt(k))));let hermite=h.map((z,k)=>div(z,norms[k]));
 let val={x,phi,cdf,hermite};endpointCache.set(key,val);return val}
 let f=Array.from({length:22},()=>Array.from({length:N},()=>zero)),total=zero,positive=0;
 for(let p of panels){let a=endpoint(p.a),m=endpoint(p.m),b=endpoint(p.b),h=sub(b.x,a.x),h2=mul(h,h),I0=sub(b.cdf,a.cdf),I1=sub(a.phi,b.phi),I2=add(I0,sub(mul(a.x,a.phi),mul(b.x,b.phi)));
 // Independently integrate the three positive Bernstein polynomials.
 let w0=div(add(sub(mul(mul(b.x,b.x),I0),scale(mul(b.x,I1),2n)),I2),h2);
 let w1=div(scale(sub(add(neg(mul(mul(a.x,b.x),I0)),mul(add(a.x,b.x),I1)),I2),2n),h2);
 let w2=div(add(sub(mul(mul(a.x,a.x),I0),scale(mul(a.x,I1),2n)),I2),h2);
 for(let w of [w0,w1,w2]){fail(w[0]>0n,"positive Bernstein weight");positive++}
 let ws=add(add(w0,w1),w2);fail(ws[0]<=I0[1]&&I0[0]<=ws[1],"mass identity");total=add(total,scale(ws,2n));
 for(let k=0;k<22;k++){let c=sub(scale(m.hermite[k],2n),scale(add(a.hermite[k],b.hermite[k]),1n,2n));f[k][p.idx]=add(f[k][p.idx],mul(w0,a.hermite[k]));f[k][p.idx+1]=add(f[k][p.idx+1],mul(w1,c));f[k][p.idx+2]=add(f[k][p.idx+2],mul(w2,b.hermite[k]))}
 }
 let ncell=0,errs=[],maxWidth=0n,allNearest=true;
 for(let k=0;k<22;k++){f[k][middle]=scale(f[k][middle],2n);for(let j=middle+1;j<N;j++)f[k][N-1-j]=k%2?neg(f[k][j]):f[k][j];let er=0n;
  for(let j=0;j<N;j++){let h=Hi[k][j],q=h*(Q/B),x=f[k][j];fail(Hi[k][N-1-j]===(k%2?-h:h),"feature reflection");let dist=max(abs(x[0]-q),abs(x[1]-q));fail(2n*dist<Q/B,"not unique nearest feature");allNearest=allNearest&&true;er+=dist;maxWidth=max(maxWidth,x[1]-x[0]);ncell++}
  let [en,ed]=readFrac(meta.coordinate_errors[k]);fail(er*ed<=en*Q,"coordinate error budget");errs.push({k,computedUpperNumeratorQ80:String(ceil(er*S,Q)),storedNumeratorQ80:String(exactScale(meta.coordinate_errors[k],S))});
 }
 let [tn,td]=readFrac(meta.weight_mass_upper);fail(total[1]*td<=tn*Q,"weight mass upper");

 let row=lossless.rows[meta.row];
 function decimal(s){let m=String(s).match(/^(-?)(\d+)(?:\.(\d+))?(?:[eE]([+-]?\d+))?$/);fail(m,"decimal");let f=m[3]||"",n=BigInt(m[2]+f)*(m[1]?-1n:1n),d=f.length-Number(m[4]||0);fail(Number.isSafeInteger(d)&&Math.abs(d)<1000,"decimal exponent");if(d<0){n*=10n**BigInt(-d);d=0}return{n,d}}
 const sourceTokens=[...row.matrices.flat(2),...row.lh,...row.lk,row.t].map(decimal),D=Math.max(...sourceTokens.map(x=>x.d)),P0=10n**BigInt(D),P=4n*P0;
 const scaled=s=>{let x=decimal(s);return x.n*10n**BigInt(D-x.d)};
 let HH=Array.from({length:22},()=>Array(22).fill(0n)),KK=Array.from({length:22},()=>Array(22).fill(0n));
 for(let z=0;z<4;z++)for(let j=0;j<11;j++)for(let k=0;k<11;k++)(z<2?HH:KK)[2*j+z%2][2*k+z%2]=scaled(row.matrices[z][j][k]);
 let M=Array.from({length:44},(_,i)=>Array.from({length:44},(_,j)=>HH[i%22][j%22]+(Math.floor(i/22)===Math.floor(j/22)?1n:-1n)*KK[i%22][j%22]));
 let Lh=Array(22).fill(0n),Lk=Array(22).fill(0n);Lh[1]=scaled(row.t);for(let k=0;k<11;k++){Lh[2*k+1]-=2n*scaled(row.lh[k]);Lk[2*k+1]-=2n*scaled(row.lk[k])}
 let L=Array.from({length:44},(_,i)=>2n*(Lh[i%22]+(i<22?1n:-1n)*Lk[i%22]));
 const nearest=(n,d)=>{let z=(2n*abs(n)+d)/(2n*d);return n<0n?-z:z};
 for(let i=0;i<44;i++){fail(nearest(L[i]*MQ,P)===Li[i],"source linear rounding");for(let j=0;j<44;j++)fail(nearest(M[i][j]*MQ,P)===Mi[i][j],"source matrix rounding")}
 let bs=Hi.map(r=>r.reduce((s,x)=>s+abs(x),0n)*(S/B)),es=meta.coordinate_errors.map(x=>exactScale(x,S));bs=bs.concat(bs);es=es.concat(es);let err=0n,errDen=S*S*P*MQ;
 for(let i=0;i<44;i++){err+=abs(Li[i])*es[i]*S*P+abs(L[i]*MQ-Li[i]*P)*(bs[i]+es[i])*S;
 for(let j=0;j<44;j++)err+=(2n*bs[i]*es[j]+es[i]*es[j])*abs(Mi[i][j])*P+(bs[i]+es[i])*(bs[j]+es[j])*abs(M[i][j]*MQ-Mi[i][j]*P)}
 let fixedCeil=ceil(err*S,errDen),stored=exactScale(meta.fixed_point_input_error,S);fail(fixedCeil===stored,"fixed input error ceiling");
 return {N,panels:panels.length,endpoints:endpointCache.size,positiveWeights:positive,features:ncell,allUniqueNearest:allNearest,coordinateErrors:errs,maximumFeatureIntervalWidthQ384:String(maxWidth),matrixCells:1936,linearCells:44,fixedInputErrorNumeratorQ80:String(fixedCeil),weightMassUpperMatches:true,scope:"exact feature, matrix and linear input rounding and propagated fixed-point error; curvature and cached nonempty graph bounds not validated here"}
}
function makeCurvatureVerifier(parsed){
 const must=(x,s)=>{if(!x)throw Error(s)},Q=1n<<384n,abs=x=>x<0n?-x:x,min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
 const floor=(a,b)=>{must(b>0n,"positive denominator");let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ceil=(a,b)=>-floor(-a,b);
 const z=[0n,0n],one=[Q,Q],r=(a,b=1n)=>[floor(a*Q,b),ceil(a*Q,b)],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b));
 function product(a,b){let w=a[0]*b[0],x=a[0]*b[1],y=a[1]*b[0],v=a[1]*b[1];return[min(min(w,x),min(y,v)),max(max(w,x),max(y,v))]}
 const mul=(a,b)=>{let p=product(a,b);return[floor(p[0],Q),ceil(p[1],Q)]},scale=(a,n,d=1n)=>{let x=a[0]*n,y=a[1]*n;return[floor(min(x,y),d),ceil(max(x,y),d)]};
 function div(a,b){must(b[0]>0n,"positive interval divisor");let x=[floor(a[0]*Q,b[0]),floor(a[0]*Q,b[1]),floor(a[1]*Q,b[0]),floor(a[1]*Q,b[1])],y=[ceil(a[0]*Q,b[0]),ceil(a[0]*Q,b[1]),ceil(a[1]*Q,b[0]),ceil(a[1]*Q,b[1])];return[x.reduce(min),y.reduce(max)]}
 const isqrt=n=>{must(n>=0n,"sqrt sign");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}};
 const sqrt=a=>{must(a[1]>=0n,"negative upper square norm");let l=isqrt(max(0n,a[0])*Q),h=isqrt(a[1]*Q);return[l,h*h===a[1]*Q?h:h+1n]};
 function atan(d){let s=z,p=d;for(let k=0;k<200;k++){let t=r(1n,p*BigInt(2*k+1));s=k%2?sub(s,t):plus(s,t);p*=d*d}let t=r(1n,p*401n);return[s[0]-t[1],s[1]+t[1]]}
 const pi=sub(scale(atan(5n),16n),scale(atan(239n),4n)),normal=sqrt(scale(pi,2n));
 let fac=[1n];for(let i=1;i<=42;i++)fac.push(fac[i-1]*BigInt(i));
 const binom=(n,k)=>fac[n]/(fac[k]*fac[n-k]),nf=fac.slice(0,22).map(x=>sqrt(r(x)));
 let ep=[];
 for(let j=-18;j<=18;j++){let x=r(BigInt(j),2n),w=r(BigInt(j*j),8n),term=one,E=one,C=one;
 for(let k=1;k<=384;k++){term=scale(mul(term,w),1n,BigInt(k));let t=scale(term,1n,BigInt(2*k+1));E=k%2?sub(E,term):plus(E,term);C=k%2?sub(C,t):plus(C,t)}
 let t=scale(mul(term,w),1n,385n);E=[E[0]-t[1],E[1]+t[1]];let u=scale(t,1n,771n);C=[C[0]-u[1],C[1]+u[1]];
 let phi=div(E,normal),cdf=plus(r(1n,2n),div(mul(x,C),normal)),he=[one,x];for(let k=1;k<41;k++)he.push(sub(mul(x,he[k]),scale(he[k-1],BigInt(k))));
 ep.push({cdf,ph:he.map(h=>mul(phi,h))})}
 let masses=[],grams=[];
 for(let a=0;a<38;a++){let L=a===0?null:ep[a-1],R=a===37?null:ep[a],mu=[sub(R?R.cdf:one,L?L.cdf:z)];must(mu[0][0]>0n,"positive Gaussian mass");for(let k=1;k<=42;k++)mu.push(sub(L?L.ph[k-1]:z,R?R.ph[k-1]:z));masses.push(mu[0]);
 let G=Array.from({length:22},()=>Array(22));for(let j=0;j<22;j++)for(let k=0;k<=j;k++){let t=z;for(let l=0;l<=k;l++)t=plus(t,scale(mu[j+k-2*l],fac[l]*binom(j,l)*binom(k,l)));G[j][k]=G[k][j]=div(t,mul(nf[j],nf[k]))}grams.push(G)}
 let fullMass=masses.reduce(plus,z);must(fullMass[0]<=Q&&fullMass[1]>=Q,"full Gaussian mass");
 // Sum of Gram matrices must enclose exact orthonormality over the entire real line.
 for(let i=0;i<22;i++)for(let j=0;j<22;j++){let s=grams.reduce((a,g)=>plus(a,g[i][j]),z),e=i===j?Q:0n;must(s[0]<=e&&e<=s[1],"global Hermite orthogonality")}
 let deriv=grams.slice(1,-1).map(G=>Array.from({length:22},(_,j)=>Array.from({length:22},(_,k)=>Math.min(j,k)<3?z:mul(G[j-3][k-3],sqrt(r(BigInt(j*(j-1)*(j-2)*k*(k-1)*(k-2))))))));
 let tailGram=grams[0].map((rr,i)=>rr.map((x,j)=>plus(x,grams[37][i][j]))),tailMass=plus(masses[0],masses[37]);
 return function verifyCurvature(meta){
 const row=parsed.rows[meta.row];
 function decimal(s){let m=String(s).match(/^(-?)(\d+)(?:\.(\d+))?(?:[eE]([+-]?\d+))?$/);must(m,"decimal");let f=m[3]||"",a=BigInt(m[2]+f)*(m[1]?-1n:1n),d=f.length-Number(m[4]||0);must(Number.isSafeInteger(d)&&Math.abs(d)<1000,"exponent");return d>=0?r(a,10n**BigInt(d)):r(a*10n**BigInt(-d))}
 let H=Array.from({length:22},()=>Array(22).fill(z)),K=Array.from({length:22},()=>Array(22).fill(z));
 for(let b=0;b<4;b++)for(let j=0;j<11;j++)for(let k=0;k<11;k++)(b<2?H:K)[2*j+b%2][2*k+b%2]=decimal(row.matrices[b][j][k]);
 let AA=H.map((rr,i)=>rr.map((x,j)=>scale(plus(x,K[i][j]),1n,4n))),BB=H.map((rr,i)=>rr.map((x,j)=>scale(sub(x,K[i][j]),1n,4n)));
 let lh=Array(22).fill(z),lk=Array(22).fill(z);lh[1]=decimal(row.t);for(let k=0;k<11;k++){lh[2*k+1]=sub(lh[2*k+1],scale(decimal(row.lh[k]),2n));lk[2*k+1]=neg(scale(decimal(row.lk[k]),2n))}
 let ell=[lh.map((x,i)=>scale(plus(x,lk[i]),1n,2n)),lh.map((x,i)=>scale(sub(x,lk[i]),1n,2n))];
 function dot(a,b){let L=0n,U=0n;for(let i=0;i<a.length;i++){let p=product(a[i],b[i]);L+=p[0];U+=p[1]}return[floor(L,Q),ceil(U,Q)]}
 function transpose(a){return a[0].map((_,j)=>a.map(rr=>rr[j]))}
 function mm(a,b){let t=transpose(b);return a.map(rr=>t.map(c=>dot(rr,c)))}
 function trace(a){return a.reduce((s,rr,i)=>plus(s,rr[i]),z)}
 function quadratic(v,G){return dot(v,G.map(rr=>dot(rr,v)))}
 let values=Array(36).fill(z),tail=z;
 for(let e of ell){for(let q=0;q<36;q++)values[q]=plus(values[q],sqrt(mul(masses[q+1],quadratic(e,deriv[q]))));tail=plus(tail,sqrt(mul(tailMass,quadratic(e,tailGram))))}
 for(let M of [AA,BB]){let Mt=transpose(M),Y=deriv.map(G=>mm(mm(M,G),Mt)),T=mm(mm(M,tailGram),Mt);
 tail=plus(tail,scale(sqrt(mul(tailMass,trace(T))),4n));
 let gf=grams.map(G=>G.flat());for(let q=0;q<36;q++){let sum=z,yf=transpose(Y[q]).flat();for(let k=0;k<38;k++){let val=dot(gf[k],yf);sum=plus(sum,sqrt(mul(mul(masses[q+1],masses[k]),val)))}values[q]=plus(values[q],scale(sum,4n))}
 }
 function expPos(x){must(x[0]>=0n&&x[1]<=5n*Q,"exp range");let s=one,t=one;for(let k=1;k<=192;k++){t=scale(mul(t,x),1n,BigInt(k));s=plus(s,t)}let next=scale(mul(t,x),1n,193n),ratio=scale(x,1n,194n),rem=div(next,sub(one,ratio));return[s[0],s[1]+rem[1]]}
 const frac=s=>{let [a,b="1"]=String(s).split("/");return[BigInt(a),BigInt(b)]},bound=(x,s,desc)=>{let[n,d]=frac(s);must(x[1]*d<=n*Q,desc);return String(ceil(x[1]*(1n<<90n),Q))};
 must(Number.isSafeInteger(meta.row)&&meta.row>=0&&meta.row<35&&meta.counts.length===36&&meta.curvature_bounds.length===36,"metadata shape");
 let results=[],sum=tail;for(let j=0;j<36;j++){let n=BigInt(meta.counts[j]),R=BigInt(Math.max(Math.abs(j-18),Math.abs(j-17))),delta=r(1n,2n*n),coef=scale(mul(expPos(r(R,4n*n)),mul(mul(delta,delta),delta)),1n,96n);sum=plus(sum,mul(coef,values[j]));results.push({panel:j,computedCeilingQ90:bound(values[j],meta.curvature_bounds[j],"curvature panel "+j),stored:meta.curvature_bounds[j]})}
 let out={rows:1,gaussianIntervals:38,gramEntries:38*484,orthogonalityChecks:484,curvaturePanels:36,panels:results,tailCeilingQ90:bound(tail,meta.tail_error,"tail exceeds stored"),interpolationTailCeilingQ90:bound(sum,meta.interpolation_and_tail_error,"total exceeds stored"),sourceTail:meta.tail_error,sourceTotal:meta.interpolation_and_tail_error,scope:"exact directed continuum curvature and tail arithmetic; no graph or feature replay"};
 return out
}
}

function makeVerifier(raw){let parsed=parseExactSource(raw),curvature=makeCurvatureVerifier(parsed);return function verifyRow(base64,meta){verifyInputDigest(base64,meta.input_sha256);return {row:meta.row,features:verifyFeatures(base64,meta,parsed),curvature:curvature(meta)};}}
if(typeof require==='function'&&require.main===module){let fs=require('fs'),[b,m,s]=process.argv.slice(2);let v=makeVerifier(fs.readFileSync(s,'utf8'));console.log(JSON.stringify(v(fs.readFileSync(b).toString('base64'),JSON.parse(fs.readFileSync(m,'utf8'))),null,2));}
