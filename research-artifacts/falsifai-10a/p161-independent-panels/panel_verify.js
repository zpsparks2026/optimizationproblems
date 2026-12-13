function panelVerify(raw, split=4, select=null) {
 const ck=(b,m)=>{if(!b)throw Error(m)}, Q=1n<<128n,D=10n**18n, EScale=10n**8n;
 const abs=x=>x<0n?-x:x, mn=(a,b)=>a<b?a:b,mx=(a,b)=>a>b?a:b;
 const fl=(a,b)=>{ck(b>0n,"den");return a>=0n?a/b:-((-a+b-1n)/b)}, ce=(a,b)=>-fl(-a,b);
 function isqrt(n){ck(n>=0n,"sqrt negative");if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
 const csqrt=n=>{let a=isqrt(n);return a*a===n?a:a+1n};
 const lines=raw.trimEnd().split("\n");ck(lines.length===3,"line count");
 const rows=lines.map((l,i)=>{let prefix=["P ","E ","OLD "][i];ck(l.startsWith(prefix),"prefix");let t=l.slice(prefix.length).split(",");ck(t.every(x=>/^-?(0|[1-9][0-9]*)$/.test(x)),"integer syntax");return t.map(BigInt)});
 const [P,E,old]=rows;
 ck(P.length===81&&E.length===70&&old.length===768,"shape");
 ck(P.reduce((a,b)=>a+abs(b),0n)===999998991214846427n,"P norm");
 ck(E.every(x=>x>0n)&&old.every(x=>x>0n),"positive input");
 for(let k=0;k<14;k++)for(let j=1;j<5;j++)ck(E[14*j+k]>=E[14*(j-1)+k],"monotone energy");
 ck(Number.isSafeInteger(split)&&split>=1&&split<=32&&(split&(split-1))===0,"split");
 // Interval endpoints at scale Q. Machin pi, alternating partial sums.
 const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], minus=(a,b)=>[a[0]-b[1],a[1]-b[0]];
 const times=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [fl(x.reduce(mn),Q),ce(x.reduce(mx),Q)]};
 const div=(a,n)=>[fl(a[0],n),ce(a[1],n)], scale=(a,n)=>n>=0n?[a[0]*n,a[1]*n]:[a[1]*n,a[0]*n];
 const root=a=>{ck(a[0]>=0n&&a[1]>=a[0],"root interval");return [isqrt(a[0]*Q),csqrt(a[1]*Q)]};
 function atanInv(q){let a=[0n,0n];for(let j=0;j<40;j++){let d=BigInt(2*j+1)*q**BigInt(2*j+1);a=plus(a,scale([fl(Q,d),ce(Q,d)],j%2?-1n:1n))}return [a[0],a[1]+ce(Q,81n*q**81n)]}
 const pi=minus(scale(atanInv(5n),16n),scale(atanInv(239n),4n));
 ck(3n*Q<pi[0]&&pi[1]<4n*Q,"pi");
 const h=ce(pi[1],8192n*BigInt(split));
 // Angle step alpha=pi/(4096*split). Use independent algebraic half-angles, no trig library.
 let c=[0n,0n],s=[Q,Q],halfSteps=11+Math.log2(split);
 for(let k=0;k<halfSteps;k++){let nc=root(div(plus([Q,Q],c),2n)),ns=root(div(minus([Q,Q],c),2n));c=nc;s=ns}
 const quarter=2048*split,L=4*quarter;
 let re=[Q,Q],im=[0n,0n],ct=[],st=[],eps=0n;
 for(let k=0;k<quarter;k++){
   const x=fl(re[0]+re[1],2n),y=fl(im[0]+im[1],2n);
   eps=mx(eps,mx(mx(x-re[0],re[1]-x),mx(y-im[0],im[1]-y)));
   ct.push(x);st.push(y);
   const nr=minus(times(re,c),times(im,s)),ni=plus(times(re,s),times(im,c));re=nr;im=ni;
 }
 ck(re[0]<=0n&&re[1]>=0n&&im[0]<=Q&&im[1]>=Q,"quarter closure");
 ck(eps<Q/(10n**20n),"root precision");
 let cos=Array(L),sin=Array(L);
 for(let k=0;k<quarter;k++){let x=ct[k],y=st[k];cos[k]=x;sin[k]=y;cos[quarter+k]=-y;sin[quarter+k]=x;cos[2*quarter+k]=-x;sin[2*quarter+k]=-y;cos[3*quarter+k]=y;sin[3*quarter+k]=-x;}
 ck(cos[0]===Q&&sin[quarter]===Q&&cos[2*quarter]===-Q&&sin[3*quarter]===-Q,"quadrants");
 // Exact labelled set partitions of four derivatives, followed by two colors.
 function partitions(n){if(n===0)return [[]];let out=[];for(let b of partitions(n-1)){out.push([...b,[n-1]]);for(let i=0;i<b.length;i++)out.push(b.map((a,j)=>j===i?[...a,n-1]:a))}return out}
 function mul(a,b){let o=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)o[i+j]+=a[i]*b[j];return o}
 function add(a,b){let o=Array(Math.max(a.length,b.length)).fill(0n);for(let i=0;i<a.length;i++)o[i]+=a[i];for(let i=0;i<b.length;i++)o[i]+=b[i];return o}
 const Dk=Array.from({length:5},(_,k)=>P.map((a,i)=>a*BigInt(2*i+1)**BigInt(k)));
 const jets=new Map(),cache=new Map(),counts=new Map(),part=partitions(4);ck(part.length===15,"Bell count");
 let colored=0;
 for(let b of part)for(let mask=0;mask<2**b.length;mask++){
   let ks=b.filter((_,j)=>mask&(1<<j)).map(x=>x.length).sort((a,b)=>a-b),p=ks.length,q=b.length-p,key=p+","+q,k=ks.join(",");
   if(!cache.has(k))cache.set(k,ks.reduce((v,x)=>mul(v,Dk[x]),[1n]));
   jets.set(key,add(jets.get(key)||[0n],cache.get(k)));counts.set(key,(counts.get(key)||0)+1);colored++;
 }
 ck(jets.size===14&&colored===94,"colored partitions");
 const equal=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]), timesP=(a,k)=>a.map(x=>x*k);
 ck(equal(jets.get("1,0"),Dk[4]),"J10");
 ck(equal(jets.get("2,0"),add(timesP(mul(Dk[1],Dk[3]),4n),timesP(mul(Dk[2],Dk[2]),3n))),"J20");
 ck(equal(jets.get("3,0"),timesP(mul(mul(Dk[1],Dk[1]),Dk[2]),6n)),"J30");
 ck(equal(jets.get("4,0"),mul(mul(Dk[1],Dk[1]),mul(Dk[1],Dk[1]))),"J40");
 ck([1n,7n,6n,1n].every((x,i)=>equal(jets.get("0,"+(i+1)),[x])),"aux jets");
 ck(equal(jets.get("1,1"),add(add(timesP(Dk[1],4n),timesP(Dk[2],6n)),timesP(Dk[3],4n))),"J11");
 // On unit circle the common z^p and auxiliary unit factor have modulus one.
 // Correlation coefficients are exact integers, g=|J|^2, g'' bound exact.
 function corr(a,p){
   let R=Array(a.length).fill(0n);
   for(let k=0;k<a.length;k++)for(let j=0;j+k<a.length;j++)R[k]+=a[j]*a[j+k];
   let B0=0n,B1=0n,B2=0n,der=[];
   for(let k=1;k<R.length;k++){let v=2n*BigInt(k);B0+=2n*abs(R[k]);B1+=2n*v*abs(R[k]);B2+=2n*v*v*abs(R[k]);der.push(-2n*v*R[k])}
   // R0 + 2 sum Rk cos(2k theta).
   return {R:R.slice(1).map(x=>2n*x),R0:R[0],der,den:D**BigInt(2*p),e0:eps*B0,e1:eps*B1,curv:ce(h*h*B2,2n*Q)};
 }
 const radius=corr(P,1),models=[];
 for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++)if(p+q)models.push(corr(jets.get(p+","+q),p));
 function bound(m,idx){
   let v=m.R0*Q,dv=0n,k=idx;
   for(let j=0;j<m.R.length;j++){v+=m.R[j]*cos[k];dv+=m.der[j]*sin[k];k+=idx;if(k>=L)k%=L}
   let upper=v+m.e0+ce(h*(abs(dv)+m.e1),Q)+m.curv;
   ck(upper>=0n,"squared norm upper");
   return csqrt(ce(upper,m.den)*Q);
 }
 function energy(r,j){
   let t=100n*r;
   if(t<=81n*Q)return ce(E[j]*Q,EScale);
   for(let i=1;i<5;i++){let lo=BigInt(79+2*i)*Q,hi=lo+2n*Q;if(t<=hi)return ce((hi-t)*E[14*(i-1)+j]+(t-lo)*E[14*i+j],2n*EScale)}
   throw Error("radius uncovered");
 }
 let maxR=0n,out=[],pass=0;
 const wanted=select===null?Array.from({length:768},(_,i)=>i):select;
 for(let i of wanted){
   ck(Number.isSafeInteger(i)&&i>=0&&i<768,"panel index");
   let cap=0n;
   for(let l=0;l<split;l++){
     let idx=2*(i*split+l)+1,r=bound(radius,idx);maxR=mx(maxR,r);
     let t=0n;
     for(let j=0;j<14;j++)t+=bound(models[j],idx)*energy(r,j);
     let b=ce(t*pi[1],2n*Q**3n);cap=mx(cap,b);
   }
   if(cap<=old[i])pass++;
   out.push([i,cap.toString(),old[i].toString()]);
 }
 return {split,panels:out.length,subpanels:out.length*split,pass,fail:out.length-pass,root_error_units:eps.toString(),root_scale:Q.toString(),root_quarter:quarter,colored_partitions:colored,jet_count:models.length,jet_counts:Object.fromEntries(counts),max_radius_Q128:maxR.toString(),rows:out};
}
