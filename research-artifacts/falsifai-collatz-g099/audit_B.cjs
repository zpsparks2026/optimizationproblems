console.log(JSON.stringify((function windowAudit(){
 const ok=(x,s)=>{if(!x)throw Error(s)};
 const mod=(x,m)=>((x%m)+m)%m;
 const inv=(a,m)=>{let r=m,s=mod(a,m),u=0n,v=1n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}ok(r===1n,"unit");return mod(u,m)};
 const next=(i,m,k)=>(i+m-k%m)%m, prev=(i,m,k)=>(i+k)%m, d=(i,m,k)=>(k+next(i,m,k)-i)/m;
 const T=v=>[2n*v.at(-1),...v.slice(0,-1)];const diff=(v,h)=>{let w=v;for(let j=0;j<h;j++)w=T(w);return w.map((x,i)=>x-v[i])};
 const affine=(v,m,k)=>v.map((x,i)=>(1n<<BigInt(d(i,m,k)))*v[next(i,m,k)]-3n*x);
 function lift(f,m,k){let R=(1n<<BigInt(k))-3n**BigInt(m);let U=f.map((_,i)=>{let A=0n,S=0,j=i;for(let t=0;t<m;t++){A=3n*A+(1n<<BigInt(S))*f[j];S+=d(j,m,k);j=next(j,m,k)}ok(S===k&&j===i,"return");return A});ok(affine(U,m,k).every((x,i)=>x===R*f[i]),"physical lift");return [U,R]}
 function root(m){let B=1n<<96n,t=2n*B**BigInt(m),l=B,u=2n*B;while(u-l>1n){let z=(l+u)/2n;if(z**BigInt(m)<t)l=z;else u=z}return {B,l,u}}
 function weight(v,{B,l,u}){let a=0n,b=0n,m=v.length;for(let i=0;i<m;i++){let lo=l**BigInt(i)*B**BigInt(m-1-i),hi=u**BigInt(i)*B**BigInt(m-1-i);a+=v[i]*(v[i]>=0n?lo:hi);b+=v[i]*(v[i]>=0n?hi:lo)}return [a,b,B**BigInt(m-1)]}
 function advance(q,i,L,m,k){let A=0n,S=0;for(let t=0;t<L;t++){A=3n*A+(1n<<BigInt(S))*q[i];S+=d(i,m,k);i=next(i,m,k)}return {A,S,i}}
 function congr(q,i,L,m,k){const {A,S}=advance(q,i,L,m,k),M=1n<<BigInt(S),N=3n**BigInt(L),a=mod(-A*inv(N,M),M);let j=i;for(let t=0;t<L;t++)j=prev(j,m,k);const p=advance(q,j,L,m,k);ok(p.i===i,"backward window");let b=mod(p.A*inv(1n<<BigInt(p.S),N),N),r=a+M*mod((b-a)*inv(M,N),N);return {r,P:M*N}}
 function direct(q,i,L,m,k,x){let a=x,j=i;for(let t=0;t<L;t++){let z=3n*a+q[j],D=1n<<BigInt(d(j,m,k));if(z%D)return false;a=z/D;j=next(j,m,k)}a=x;j=i;for(let t=0;t<L;t++){j=prev(j,m,k);let z=(1n<<BigInt(d(j,m,k)))*a-q[j];if(z%3n)return false;a=z/3n}return true}
 function interval(r,P,a,b){return a<=b&&a+mod(r-a,P)<=b}
 function directions(q,L,m,k){let pos=0,neg=0;for(let i=0;i<m;i++){if(q[i]>-3n&&q[i]<3n)continue;let {r,P}=congr(q,i,L,m,k);if(q[i]<=-3n&&interval(r,P,1n,-q[i]/3n))pos++;if(q[i]>=3n&&interval(r,P,-q[i]/3n,-1n))neg++}return [pos,neg]}
 let c={integerRecurrenceControls:0,congruenceDirectControls:0,actualCrossingEdges:0,rationalMasks:0,tinyTraceMasks:0,rawBothSignsMasks:0,windowSurvivors:{1:0,2:0,4:0,8:0,12:0},windowRejectsDespiteRawBoth:0,guardChecks:0,thueMorseTVControls:0};
 for(const [m,k] of [[5,8],[7,12],[11,18],[13,21]])for(let seed=0;seed<18;seed++){
  let y=Array.from({length:m},(_,i)=>BigInt((i*i+5*i*seed+seed*seed)%31)-15n),q=affine(y,m,k);c.integerRecurrenceControls+=m;
  for(const L of [1,2,4,6])for(let i=0;i<m;i++){let {r,P}=congr(q,i,L,m,k);ok(mod(y[i]-r,P)===0n,"actual integer residue");for(let x=-8n;x<=8n;x++){ok((mod(x-r,P)===0n)===direct(q,i,L,m,k,x),"CRT vs explicit");c.congruenceDirectControls++}if(y[i]>0n&&y[next(i,m,k)]<=0n){ok(interval(r,P,1n,-q[i]/3n),"positive crossing");c.actualCrossingEdges++}if(y[i]<0n&&y[next(i,m,k)]>=0n){ok(interval(r,P,-q[i]/3n,-1n),"negative crossing");c.actualCrossingEdges++}}
 }
 let seed=0x12345678;function bit(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed>>>31)}
 for(const [m,k] of [[67,107],[71,113],[83,132]]){const rt=root(m),b=k-m;for(let trial=0;trial<40;trial++){let f=Array.from({length:m},(_,i)=>1n+(i>0&&i<b?bit():0n));let [g,R]=lift(f,m,k),q=f;g=diff(g,1);q=diff(q,1);for(let j=0;j<4;j++){g=diff(g,2**j);q=diff(q,2**j)}ok(affine(g,m,k).every((x,i)=>x===R*q[i]),"filtered");c.rationalMasks++;let [l,u,B]=weight(g,rt);if(!(l>0n&&u<R*B))continue;c.tinyTraceMasks++;let raw=q.some(x=>x<=-3n)&&q.some(x=>x>=3n);if(raw)c.rawBothSignsMasks++;let survived=true;for(let L of [1,2,4,8,12]){let [p,n]=directions(q,L,m,k);let yes=p>0&&n>0;ok(survived||!yes,"nested survival");if(yes)c.windowSurvivors[L]++;survived=yes}if(raw&&!survived)c.windowRejectsDespiteRawBoth++}}
 for(let n=1;n<=6;n++){let a=[1n];for(let j=0;j<n;j++)a=[...a.map(x=>-x),...a];for(let len=1;len<=12;len++)for(let l=0;l<len;l++)for(let r=l;r<len;r++)for(let sign of [-1n,1n]){let p=Array.from({length:len},(_,i)=>l<=i&&i<=r?sign:0n);for(let i=0;i<len+a.length-1;i++){let s=a.reduce((t,x,j)=>t+x*(p[i-j]||0n),0n);ok(s>=-2n&&s<=2n,"TV <= 2");c.thueMorseTVControls++}}}
 for(const v of [4n*(1n<<14n)<3n*(1n<<15n),19*9<8*32768,151*9<32768,8*8<7*32768,16*20<3*32768]){ok(v,"scalar");c.guardChecks++}
 return c;
})(),null,2));
