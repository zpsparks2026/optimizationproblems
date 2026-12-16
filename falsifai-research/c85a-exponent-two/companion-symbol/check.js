function runChecks(){
 const p=1009; let seed=85202616; const rnd=()=>{seed=(1664525*seed+1013904223)>>>0;return seed%p}, mod=x=>((x%p)+p)%p;
 const M=(n,m=n,f=()=>0)=>Array.from({length:n},(_,i)=>Array.from({length:m},(_,j)=>mod(f(i,j))));
 const I=n=>M(n,n,(i,j)=>+(i===j)), add=(a,b)=>M(a.length,a[0].length,(i,j)=>a[i][j]+b[i][j]), neg=a=>M(a.length,a[0].length,(i,j)=>-a[i][j]), sub=(a,b)=>add(a,neg(b)), sc=(a,s)=>M(a.length,a[0].length,(i,j)=>s*a[i][j]);
 const mul=(a,b)=>{let z=M(a.length,b[0].length);for(let i=0;i<a.length;i++)for(let k=0;k<b.length;k++)if(a[i][k])for(let j=0;j<b[0].length;j++)z[i][j]=mod(z[i][j]+a[i][k]*b[k][j]);return z};
 const comm=(a,b)=>sub(mul(a,b),mul(b,a)), eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j])), block=(a,i,j,d)=>M(d,d,(x,y)=>a[i*d+x][j*d+y]), set=(a,i,j,x,d)=>{for(let u=0;u<d;u++)for(let v=0;v<d;v++)a[i*d+u][j*d+v]=x[u][v]};
 const stats={cases:0,recurrenceEntries:0,terminalEntries:0,similarityEntries:0,derivativeEntries:0,compressionEntries:0,laurentEntries:0,coefficientEntries:0,negativeControls:0,c030ScalarRows:0};
 function ck(a,b,key){if(!eq(a,b))throw Error(key);stats[key]+=a.length*a[0].length}
 for(let n=3;n<=10;n++)for(let trial=0;trial<6;trial++){
  const d=2,m=n+2,N=n*d,dim=m*d,Z=()=>M(d),u=Array.from({length:m+1},()=>M(d,d,rnd)),c=Array.from({length:m+1},()=>rnd()||1);
  function G(k){let g=M(k*d);for(let j=0;j<k-1;j++){set(g,0,j,sc(u[j+1],c[j+1]),d);set(g,j+1,j,I(d),d)}return g}
  let g=G(n), D=M(N,N,rnd),E=sub(comm(D,g),I(N)), b=Array.from({length:n},(_,i)=>block(D,i,0,d));
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    let rhs;
    if(i>=j){rhs=b[i-j];for(let k=1;k<=j;k++){rhs=sub(rhs,mul(sc(b[i-j+k],c[k]),u[k]));rhs=add(rhs,block(E,i-j+k,k-1,d))}}
    else {let l=j-i;rhs=block(D,0,l,d);if(l===1)rhs=add(rhs,sc(I(d),i));for(let k=1;k<=i;k++){rhs=sub(rhs,mul(sc(b[k],c[l+k]),u[l+k]));rhs=add(rhs,block(E,k,l+k-1,d))}}
    ck(block(D,i,j,d),rhs,"recurrenceEntries");
  }
  let negOK=false;
  for(let l=1;l<n;l++){let i=n-1-l,rhs=neg(block(E,i+1,n-1,d));if(l===1)rhs=sub(rhs,sc(I(d),i+1));for(let k=1;k<=i;k++){rhs=add(rhs,mul(sc(b[k],c[l+k]),u[l+k]));rhs=sub(rhs,block(E,k,l+k-1,d))}let act=block(D,0,l,d);ck(act,rhs,"terminalEntries");if(!eq(act,add(rhs,block(E,i+1,n-1,d))))negOK=true}
  if(!negOK)throw Error("omitted terminal residual");stats.negativeControls++;
  const h=Array.from({length:n},(_,k)=>k?sc(u[k],-c[k]):I(d)),w=[I(d)];
  for(let k=1;k<n;k++){let x=Z();for(let r=1;r<=k;r++)x=add(x,mul(sc(u[r],c[r]),w[k-r]));w.push(x)}
  function upper(co){let a=M(N);for(let i=0;i<n;i++)for(let j=i;j<n;j++)if(j-i<co.length)set(a,i,j,co[j-i],d);return a}
  let W=upper(w),H=upper(h);ck(mul(W,H),I(N),"similarityEntries");ck(mul(H,W),I(N),"similarityEntries");
  let J=M(N),U=M(N);for(let j=0;j<n-1;j++){set(J,j+1,j,I(d),d);set(U,j,j+1,sc(I(d),j+1),d)}
  let Y=J.map(r=>r.slice());for(let i=1;i<n;i++)set(Y,i,n-1,sc(u[n-i],c[n-i]),d);
  ck(mul(g,W),mul(W,Y),"similarityEntries");
  let dh=Array.from({length:n},(_,k)=>k>=2?sc(u[k-1],(k-1)*c[k-1]):Z()),K=mul(W,upper(dh));
  ck(comm(W,U),mul(K,W),"derivativeEntries");
  let bigG=G(m),bigD=M(dim,dim,rnd),P=a=>M(N,N,(i,j)=>a[i][j]),Dn=P(bigD),tail=M(N);
  for(let k=N;k<dim;k++)for(let i=0;i<N;i++)for(let j=0;j<N;j++)tail[i][j]=mod(tail[i][j]-bigD[i][k]*bigG[k][j]+bigG[i][k]*bigD[k][j]);
  let last=M(N);set(last,0,n-1,sc(u[n],c[n]),d);
  ck(comm(Dn,g),sub(add(P(comm(bigD,bigG)),tail),comm(Dn,last)),"compressionEntries");
  // Laurent product: upper w, analytic b, upper h. Compare missing negative-index convolution exactly.
  const r=3,wb=new Map(),wf=new Map(),hf=new Map(),bf=new Map();
  for(let k=0;k<=r;k++){wf.set(-k,M(d,d,rnd));hf.set(-k,M(d,d,rnd));bf.set(k,M(d,d,rnd))}
  function conv(a,b){let out=new Map();for(let [i,x] of a)for(let [j,y] of b)out.set(i+j,add(out.get(i+j)||Z(),mul(x,y)));return out}
  const wb0=conv(wf,bf),wh=conv(wb0,hf),L=n+2*r+2;
  function toe(a){let z=M(L*d);for(let i=0;i<L;i++)for(let j=0;j<L;j++)if(a.has(i-j))set(z,i,j,a.get(i-j),d);return z}
  let finite=mul(mul(toe(wf),toe(bf)),toe(hf));
  let bad=false;
  for(let i=1;i<=n;i++)for(let j=1;j<=n;j++){let full=wh.get(i-j)||Z(),miss=Z();for(let k=-r;k<=0;k++)if(wb0.has(i-k)&&hf.has(k-j))miss=add(miss,mul(wb0.get(i-k),hf.get(k-j)));ck(sub(full,miss),block(finite,i-1,j-1,d),"laurentEntries");if(!eq(full,block(finite,i-1,j-1,d)))bad=true}
  if(!bad)throw Error("missing negative index");stats.negativeControls++;
  // Analytic coefficient recurrence: finite arbitrary noncommuting matrices T_k, a, t; solve descending f.
  let a=M(d,d,rnd),t=rnd()||1,L0=5,T=Array.from({length:L0+1},()=>M(d,d,rnd)),f=Array(L0+2);f[L0+1]=Z();f[L0]=T[L0];
  for(let k=L0-1;k>=0;k--)f[k]=add(sub(T[k],sc(mul(a,T[k+1]),t)),sc(mul(f[k+1],a),t));
  let power=I(d),X=Z(),powt=t;
  for(let k=0;k<=L0;k++){X=add(X,sc(mul(T[k],power),powt));power=mul(power,a);powt=mod(powt*t)}
  ck(comm(a,X),sc(sub(mul(a,T[0]),mul(f[0],a)),t),"coefficientEntries");stats.cases++;
 }
 // Exact C030 scalar regression in integers.
 for(let n=3;n<=500;n++){let den=4*n;for(let i=2;i<=n;i++){let a=2*n+i,c=den-a,v=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);if(v>den*(den-1))throw Error("C030");if(i>2&&i<n&&v!==den*(den-1))throw Error("C030 interior");stats.c030ScalarRows++}}
 return stats;
}
console.log(JSON.stringify(runChecks(),null,2));
