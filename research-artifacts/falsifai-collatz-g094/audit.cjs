"use strict";
console.log(JSON.stringify((function audit(){
  const A=(ok,msg)=>{if(!ok)throw Error(msg)};
  const abs=x=>x<0n?-x:x;
  const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
  const eg=(a,b)=>{let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}return [a,x]};
  const mod=(a,r)=>(a%r+r)%r;
  const power=(a,t,r)=>{a=mod(a,r);if(t<0n){const [g,x]=eg(a,r);A(g===1n,"inverse");a=mod(x,r);t=-t}let v=1n;while(t){if(t&1n)v=v*a%r;a=a*a%r;t>>=1n}return v};
  const trim=p=>{let q=p.slice();while(q.length>1&&q[q.length-1]===0n)q.pop();return q.length?q:[0n]};
  const zero=p=>p.length===1&&p[0]===0n;
  const add=(p,q)=>trim(Array.from({length:Math.max(p.length,q.length)},(_,i)=>(p[i]||0n)+(q[i]||0n)));
  const scale=(p,a)=>trim(p.map(x=>x*a));
  const sub=(p,q)=>add(p,scale(q,-1n));
  const shift=(p,t)=>zero(p)?[0n]:[...Array(t).fill(0n),...p];
  const mul=(p,q)=>{let r=Array(p.length+q.length-1).fill(0n);for(let i=0;i<p.length;i++)for(let j=0;j<q.length;j++)r[i+j]+=p[i]*q[j];return trim(r)};
  const ppower=(p,t)=>{let v=[1n];while(t){if(t%2)v=mul(v,p);t=Math.floor(t/2);if(t)p=mul(p,p)}return v};
  const bin=t=>sub([1n],shift([1n],t));
  const evalp=(p,x,r)=>{let v=0n;for(let i=p.length-1;i>=0;i--)v=r?mod(v*x+p[i],r):v*x+p[i];return v};
  const norm=p=>p.reduce((v,x)=>v+abs(x),0n);
  const equal=(p,q)=>zero(sub(p,q));
  const pdiv=(p,q)=>{p=trim(p);q=trim(q);A(!zero(q),"divide by zero");if(zero(p))return [0n];A(p.length>=q.length,"degree division");let z=Array(p.length-q.length+1).fill(0n);while(!zero(p)&&p.length>=q.length){const d=p.length-q.length,a=p[p.length-1],b=q[q.length-1];A(a%b===0n,"polynomial division coefficient");z[d]=a/b;p=sub(p,shift(scale(q,z[d]),d))}A(zero(p),"polynomial division remainder");return trim(z)};
  function pdet(M){M=M.map(row=>row.map(p=>p.slice()));let n=M.length,sign=1n,prev=[1n];if(!n)return [1n];
    for(let k=0;k<n-1;k++){let r=k;while(r<n&&zero(M[r][k]))r++;if(r===n)return [0n];if(r!==k){[M[k],M[r]]=[M[r],M[k]];sign=-sign}let p=M[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++){let u=sub(mul(p,M[i][j]),mul(M[i][k],M[k][j]));M[i][j]=pdiv(u,prev)}M[i][k]=[0n]}prev=p}return scale(M[n-1][n-1],sign)
  }
  function det(M){M=M.map(row=>row.slice());let n=M.length,sign=1n,prev=1n;if(!n)return 1n;
    for(let k=0;k<n-1;k++){let r=k;while(r<n&&M[r][k]===0n)r++;if(r===n)return 0n;if(r!==k){[M[k],M[r]]=[M[r],M[k]];sign=-sign}let p=M[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++){let u=p*M[i][j]-M[i][k]*M[k][j];A(u%prev===0n,"Bareiss exact");M[i][j]=u/prev}M[i][k]=0n}prev=p}return sign*M[n-1][n-1]
  }
  function res(F,B){let d=F.length-1,a=B.length-1,n=d+a,M=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<a;i++)for(let j=0;j<=d;j++)M[i][i+j]=F[j];for(let i=0;i<d;i++)for(let j=0;j<=a;j++)M[a+i][i+j]=B[j];return det(M)}
  function clock(m){let k=1;while((1n<<BigInt(k))<=3n**BigInt(m))k++;if(gcd(BigInt(m),BigInt(k))!==1n||2*k<=3*m||k>=2*m)return null;let R=(1n<<BigInt(k))-3n**BigInt(m);if(R===1n)return null;let [g,u]=eg(BigInt(m),BigInt(k));A(g===1n,"Bezout");let v=(1n-u*BigInt(m))/BigInt(k),w=power(2n,u,R)*power(3n,v,R)%R;A(power(w,BigInt(m),R)===2n%R&&power(w,BigInt(k),R)===3n%R&&gcd(w-1n,R)===1n,"root");return {m,k,R,w}}
  function close({m,k},T){let rs=Array.from({length:T+1},(_,i)=>({i,x:k*i%m})).sort((a,b)=>a.x-b.x);let best=m,t=0;for(let i=0;i<=T;i++){let j=(i+1)%(T+1),gap=rs[j].x-rs[i].x+(j===0?m:0);if(gap<best){best=gap;t=Math.abs(rs[j].i-rs[i].i)}}let S=Math.round(k*t/m),a=m*S-k*t;A(t>=1&&t<=T&&S>=1&&S<=2*t&&Math.abs(a)===best&&best*(T+1)<=m,"circular return");let u=2n**BigInt(S),v=3n**BigInt(t);return {B:add([a>0?-u:-v],shift([a>0?v:u],Math.abs(a))),a:Math.abs(a),S,t}}
  let counts={clocks:0,localResultants:0,zeroResultantControls:0,periodicNorms:0,twoBlockNorms:0,polynomialIdentities:0,determinantEvaluations:0,periodicResultants:0,physicalTransitions:0,denominatorChecks:0,cutChecks:0,scalarGuards:0};
  let seed=123456789;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
  function testResultant(c,F,T){
    const {B,a}=close(c,T),d=F.length-1,R=c.R,w=c.w;
    A(evalp(B,w,R)===0n,"binomial root");let v=res(F,B),g=gcd(R,evalp(F,w,R));
    A(v!==0n&&v%g===0n,"resultant nonzero/divisibility");
    let sf=F.reduce((z,x)=>z+x*x,0n),sb=B.reduce((z,x)=>z+x*x,0n);
    A(v*v<=sf**BigInt(a)*sb**BigInt(d),"exact Hadamard");return v;
  }
  function periodic(c,q,ps,ts,patterns,doRes){
    const {m,k,R,w}=c,s=ps.length,n=q**s,L=ts.reduce((a,b)=>a+b,0),cuts=[0,...ps.map(p=>Math.floor(p*m/q))],e=Array(m).fill(0n);
    let Q=[1n], Es=[],As=[],Cs=[];
    for(let i=0;i<s;i++){const l=cuts[i],r=cuts[i+1],t=ts[i];A(r-l>=t&&r<k-m,"physical block");for(let j=l+1;j<=r;j++)e[j]=patterns[i][(j-l-1)%t];Q=mul(Q,bin(t));As.push(trim(e.slice(l+1,l+1+t)));Cs.push(trim(e.slice(r-t+1,r+1)));let Ei=shift(trim(e.slice(l+1,r+1)),l+1);Es.push(Ei);A(equal(mul(bin(t),Ei),sub(shift(As[i],l+1),shift(Cs[i],r+1))),"block compression");counts.polynomialIdentities++}
    let P=add([1n],mul([-1n,1n],trim(e))),H=ts.map((t,i)=>ts.reduce((v,u,j)=>j===i?v:mul(v,bin(u)),[1n]));let L0=add(Q,shift(mul([-1n,1n],mul(H[0],As[0])),1)),Ls=[];
    for(let i=0;i<s;i++){let z=scale(mul(H[i],Cs[i]),-1n);if(i+1<s)z=add(z,mul(H[i+1],As[i+1]));Ls.push(mul([-1n,1n],z))}
    let rhs=L0;for(let i=0;i<s;i++)rhs=add(rhs,shift(Ls[i],cuts[i+1]+1));A(equal(rhs,mul(Q,P)),"total compression");counts.polynomialIdentities++;
    let rs=ps.map((p,i)=>q*(cuts[i+1]+1)-p*m);for(let i=0;i<s;i++){A(rs[i]>=1&&rs[i]<=q,"r bounds");A(power(w,BigInt(q*(cuts[i+1]+1)),R)===power(2n,BigInt(ps[i]),R)*power(w,BigInt(rs[i]),R)%R,"cut relation");counts.cutChecks++}
    let M=Array.from({length:n},()=>Array.from({length:n},()=>[0n]));for(let j=0;j<n;j++){M[j][j]=add(M[j][j],L0);for(let i=0;i<s;i++){let stride=q**i,di=Math.floor(j/stride)%q,r=di===q-1?j-(q-1)*stride:j+stride,coef=di===q-1?shift(scale(Ls[i],2n**BigInt(ps[i])),rs[i]):Ls[i];M[r][j]=add(M[r][j],coef)}}
    let F=pdet(M),C=(2n**BigInt(s+q+2))*BigInt(L+1);A(F[0]===1n&&F.length-1<=n*(L+q+1)&&norm(F)<=C**BigInt(n),"norm bounds");let g=gcd(R,evalp(P,w,R));A(evalp(F,w,g)===0n||g===1n,"norm divisibility");counts.periodicNorms++;if(s===2)counts.twoBlockNorms++;
    if(s===1){let explicit=sub(ppower(L0,q),shift(scale(ppower(scale(Ls[0],-1n),q),2n**BigInt(ps[0])),rs[0]));A(equal(F,explicit),"independent one-variable norm");counts.polynomialIdentities++}
    for(const x of [0n,1n,2n,3n]){A(det(M.map(row=>row.map(p=>evalp(p,x))))===evalp(F,x),"numeric determinant");counts.determinantEvaluations++}
    if(doRes){testResultant(c,F,Math.min(5,m-1));counts.periodicResultants++}
    // Independent direct temporal affine numerator, not polynomial modular reconstruction.
    let U=0n,S=0,rank=0;for(let j=0;j<m;j++){U+=3n**BigInt(m-1-j)*2n**BigInt(S)*(1n+e[rank]);let nr=(rank+2*m-k)%m,d=(k+nr-rank)/m;S+=d;rank=nr}
    A(S===k&&rank===0,"clock closure");let initial=U,delta=R/gcd(R,U);A(delta===R/g,"physical denominator identity");counts.denominatorChecks++;
    for(let j=0;j<m;j++){let nr=(rank+2*m-k)%m,d=(k+nr-rank)/m,v=d+Number(e[nr]-e[rank]),t=3n*U+R*(1n+e[rank]);A(t%2n**BigInt(d)===0n&&v>=1,"lift edge");let next=t/2n**BigInt(d),x=U/2n**e[rank],xn=next/2n**e[nr];A(U%2n**e[rank]===0n&&next%2n**e[nr]===0n&&x%2n===1n&&xn%2n===1n&&2n**BigInt(v)*xn===3n*x+R,"odd physical edge");A(R/gcd(R,x)===delta,"common denom");U=next;rank=nr;counts.physicalTransitions++}
    A(U===initial,"return");
  }
  for(const m of [7,11,13,17,19,23,29,31,37,41,43,47,53,59,61]){
    let c=clock(m);if(!c)continue;counts.clocks++;
    for(let d=1;d<=5;d++)for(let j=0;j<7;j++){let F=Array.from({length:d+1},()=>BigInt(rand(3)-1));F[d]=j%2?1n:-1n;testResultant(c,F,Math.min(5,m-1));counts.localResultants++}
    let {B}=close(c,Math.min(5,m-1));A(res(B,B)===0n,"shared-factor negative control");counts.zeroResultantControls++;
    for(const q of [3,4,5,7]){let p=Math.floor(q/2),t=Math.min(2,Math.floor(p*m/q));periodic(c,q,[p],[t],[Array.from({length:t},()=>BigInt(rand(2)))],q<=4)}
    if([11,19,29].includes(m)){periodic(c,4,[1,2],[1,1],[[1n],[0n]],false);periodic(c,4,[1,2],[2,1],[[1n,0n],[1n]],false)}
  }
  const j=32768n,J=j+1n,m=2n**j,n=2n**384n;
  const guards=[3n**16n>2n**25n,14n*(j+2n)*64n<m,192n<2n*J,2n*n*J<m,521n*256n<8n*J,325n*J*(2n**768n)*256n<m,17n*64n===68n*16n,99n-68n===31n,91n*12n-17n*64n===4n];
  for(const ok of guards){A(ok,"large scalar");counts.scalarGuards++}
  return counts;
})(),null,2));
