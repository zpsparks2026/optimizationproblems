"use strict";
function check(){
  const p=1009, md=x=>((x%p)+p)%p, pow=(x,n)=>{let y=1;while(n){if(n%2)y=md(y*x);x=md(x*x);n=Math.floor(n/2)}return y}, inv=x=>{if(!md(x))throw Error("zero inverse");return pow(md(x),p-2)}, assert=(x)=>{if(!x)throw Error("check failed")};
  let seed=91502, rnd=()=>{seed=(seed*1664525+1013904223)>>>0;return seed%p};
  const out={matrix_covariance:0,diagonal_second_order:0,omitted_connection_rejected:0,ordered_cycle:0,gauge_cycle:0,regular_polygon:0,pair_difference:0};
  for(let N=2;N<=7;N++)for(let rep=0;rep<18;rep++){
    const L=10, zero=()=>Array(L+1).fill(0), poly=(c=0)=>{let a=zero();a[0]=c;return a}, mul=(a,b)=>{let c=zero();for(let i=0;i<=L;i++)for(let j=0;j+i<=L;j++)c[i+j]=md(c[i+j]+a[i]*b[j]);return c}, invp=a=>{let c=poly(inv(a[0]));for(let i=1;i<=L;i++){let x=0;for(let j=1;j<=i;j++)x=md(x+a[j]*c[i-j]);c[i]=md(-x*c[0])}return c}, diff=a=>{let b=zero();for(let i=3;i<=L;i++)b[i]=md((i-2)*a[i-2]);return b}, mat=()=>Array.from({length:N},()=>Array.from({length:N},zero));
    const a=Array.from({length:N},(_,i)=>i+1), tau=1+rnd()%998, P=mat();
    for(let x=0;x<N;x++)for(let y=0;y<N;y++){P[x][y][0]=x===y?a[x]:0;for(let i=1;i<=4;i++)P[x][y][i]=rnd()}
    const normal=P=>{let G=mat(),D=Array.from({length:N},zero);for(let y=0;y<N;y++){G[y][y][0]=1;D[y][0]=a[y]}
      for(let m=1;m<=L;m++)for(let y=0;y<N;y++)for(let x=0;x<N;x++){let v=0;for(let j=1;j<=m;j++)for(let k=0;k<N;k++)v=md(v+P[x][k][j]*G[k][y][m-j]);if(x===y){D[y][m]=v;continue}for(let j=1;j<m;j++)v=md(v-G[x][y][m-j]*D[y][j]);if(m>=3)v=md(v-tau*(m-2)*G[x][y][m-2]);G[x][y][m]=md(v*inv(a[y]-a[x]))}
      return {G,D}};
    const h=Array.from({length:N},()=>{let x=poly(1+rnd()%998);x[1]=1+rnd()%998;for(let i=2;i<=4;i++)x[i]=rnd();return x}), hi=h.map(invp), K=h.map((x,i)=>mul(hi[i],diff(x))), Q=mat(), Qbad=mat();
    for(let x=0;x<N;x++)for(let y=0;y<N;y++){Q[x][y]=mul(mul(hi[x],P[x][y]),h[y]);Qbad[x][y]=Q[x][y].slice();if(x===y)for(let m=0;m<=L;m++)Q[x][x][m]=md(Q[x][x][m]-tau*K[x][m])}
    let U=normal(P), V=normal(Q), W=normal(Qbad);
    for(let x=0;x<N;x++){assert(V.D[x][2]===U.D[x][2]);out.diagonal_second_order++;for(let m=0;m<=L;m++){assert(V.D[x][m]===md(U.D[x][m]-tau*K[x][m]));out.matrix_covariance++}assert(W.D[x][3]!==V.D[x][3]);out.omitted_connection_rejected++;
      for(let y=0;y<N;y++){let g=mul(mul(hi[x],U.G[x][y]),h[y]);for(let m=0;m<=L;m++){assert(g[m]===V.G[x][y][m]);out.matrix_covariance++}}}
  }
  for(let N=2;N<=14;N++)for(let rep=0;rep<40;rep++){
    const L=N+3, zero=()=>Array(L+1).fill(0), poly=(c=0)=>{let a=zero();a[0]=c;return a}, mul=(a,b)=>{let c=zero();for(let i=0;i<=L;i++)for(let j=0;j+i<=L;j++)c[i+j]=md(c[i+j]+a[i]*b[j]);return c}, invp=a=>{let c=poly(inv(a[0]));for(let i=1;i<=L;i++){let x=0;for(let j=1;j<=i;j++)x=md(x+a[j]*c[i-j]);c[i]=md(-x*c[0])}return c}, shift=a=>[0,...a.slice(0,L)], random=()=>{let a=poly(1+rnd()%998);a[1]=rnd();a[2]=rnd();a[3]=rnd();return a};
    const g=Array.from({length:N-1},random),e=Array.from({length:N},random), h=Array.from({length:N},random),hi=h.map(invp), w=1+rnd()%998, tau=1+rnd()%998;
    function walk(g,e,w,tau){let f=poly(1);for(let k=0;k<N-1;k++){let rhs=shift(mul(e[k],f)),a=zero();for(let m=0;m<=L;m++){let v=rhs[m];for(let j=1;j<=m;j++)v=md(v-g[k][j]*a[m-j]);if(m>=2)v=md(v-(w+tau*(m-2))*a[m-2]);a[m]=md(v*inv(g[k][0]))}f=a}return shift(mul(e[N-1],f))}
    let baseline=walk(g,e,0,0), dynamic=walk(g,e,w,tau), C=baseline[N], v=0;assert(C!==0);for(let k=0;k<N-1;k++)v=md(v-(w+tau*(k+1))*inv(g[k][0]));
    assert(md((dynamic[N+2]-baseline[N+2])*inv(C))===v);assert(dynamic[N]===C&&dynamic[N+1]===baseline[N+1]);out.ordered_cycle+=3;
    let E=e.map((x,k)=>mul(mul(hi[(k+1)%N],x),h[k]));let G=g.map(x=>{let y=x.slice();y[3]=md(y[3]+rnd());return y});let b=walk(G,E,0,0),d=walk(G,E,w,tau);assert(b[N]===C);assert(md((d[N+2]-b[N+2])*inv(C))===v);assert(d[N+2]===dynamic[N+2]);out.gauge_cycle+=3;
  }
  let gen=2;while([2,3,7].some(q=>pow(gen,(p-1)/q)===1))gen++;
  for(let N=2;N<=36;N++)if((p-1)%N===0){
    let root=pow(gen,(p-1)/N), a=Array.from({length:N},(_,i)=>pow(root,i));
    for(let y=0;y<N;y++){let arr=a.filter((_,j)=>j!==y);
      for(let rep=0;rep<8;rep++){
        for(let k=arr.length-1;k>0;k--){let j=rnd()%(k+1);[arr[k],arr[j]]=[arr[j],arr[k]]}
        let s=0,t=0,tbar=0;for(let k=0;k<N-1;k++){let v=md(a[y]*inv(a[y]-arr[k])),vb=md(inv(a[y])*inv(inv(a[y])-inv(arr[k])));assert(md(v+vb)===1);s=md(s+v);t=md(t+(k+1)*v);tbar=md(tbar+(k+1)*vb);out.regular_polygon++}
        assert(s===md((N-1)*inv(2)));assert(md(t+tbar)===md(N*(N-1)*inv(2)));out.regular_polygon+=2;
        const w=rnd(),tau=rnd(), wB=md(w+1); // formal real-part surrogate, shared real w, tau
        let R=md(-w*s-tau*(t+tbar)*inv(2)),RB=md(-wB*s-tau*(t+tbar)*inv(2));assert(md(R-RB)===s);out.pair_difference++;
      }
    }
  }
  return out;
}
console.log(JSON.stringify(check(),null,2));
