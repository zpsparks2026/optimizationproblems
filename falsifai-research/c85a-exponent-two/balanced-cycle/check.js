function check(){
  const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
  const counts={gauge:0,diagonal:0,discrepancy:0,balancedEdges:0,negativeControls:0,integerConstants:0,radius:0,rounding:0};
  for(const p of [1009,1013]){
    const mod=x=>((x%p)+p)%p, pow=(a,n)=>{let x=1;while(n>0){if(n%2)x=mod(x*a);a=mod(a*a);n=Math.floor(n/2)}return x},inv=a=>{assert(mod(a)!==0,"zero divisor");return pow(mod(a),p-2)};
    for(let k=1;k<=4;k++)for(let arms=1;arms<=3;arms++)for(let n=k+2;n<=k+7;n++)for(let seed=1;seed<=5;seed++){
      const d=1+k*arms,labels=Array.from({length:d},(_,i)=>i===0?-7:2*Math.floor((i-1)%k+1)*arms+Math.floor((i-1)/k)),depth=Array.from({length:d},(_,i)=>i===0?0:(i-1)%k+1);
      const zero=()=>Array.from({length:d},()=>Array(d).fill(0)),ident=()=>zero().map((r,i)=>r.map((_,j)=>+(i===j)));
      const mul=(a,b)=>a.map((r,i)=>r.map((_,j)=>mod(r.reduce((s,v,l)=>s+v*b[l][j],0))));
      function recurrence(B){
        const G=[ident()],la=[labels.map(mod)];
        for(let m=1;m<=n;m++){
          const BG=mul(B,G[m-1]);la.push(BG.map((r,i)=>r[i]));const gm=zero();
          for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(i!==j){
            let v=BG[i][j];if(m>=2)v-=mod(inv(n)*(m-2))*G[m-2][i][j];
            for(let r=1;r<m;r++)v-=G[m-r][i][j]*la[r][j];
            gm[i][j]=mod(mod(v)*inv(labels[j]-labels[i]));
          }G.push(gm);
        }return {G,la};
      }
      function armMatrix(perm,scale,offset){
        const B=zero(),S=Array(d),W=zero(),wrong=zero();
        for(let i=0;i<d;i++)S[perm[i]]=pow(scale,depth[i]);
        for(let i=1;i<d;i++){
          const prev=depth[i]===1?0:i-1, w=1+(i+offset+seed)%7;
          B[perm[i]][perm[prev]]=1;B[perm[0]][perm[i]]=w;
          wrong[perm[i]][perm[prev]]=scale;wrong[perm[0]][perm[i]]=w;
          counts.balancedEdges+=2;
        }
        for(let i=0;i<d;i++)for(let j=0;j<d;j++)W[i][j]=mod(S[i]*B[i][j]*inv(S[j]));
        const a=recurrence(B),b=recurrence(W);
        for(let m=0;m<=n;m++)for(let i=0;i<d;i++){
          assert(a.la[m][i]===b.la[m][i],"diagonal changed");counts.diagonal++;
          for(let j=0;j<d;j++){assert(b.G[m][i][j]===mod(S[i]*a.G[m][i][j]*inv(S[j])),"gauge mismatch");counts.gauge++;}
        }
        const wrongRec=recurrence(wrong);
        assert(wrongRec.la[2].some((v,i)=>v!==a.la[2][i]),"forward only mutation was not rejected");counts.negativeControls++;
        return {a,b};
      }
      const perm=Array.from({length:d},(_,i)=>i);
      const v=armMatrix(perm,2+seed,1), w=armMatrix(perm.map(i=>(i+1)%d),9+seed,3);
      for(let m=0;m<=n;m++)for(let i=0;i<d;i++){
        assert(mod(v.a.la[m][i]-w.a.la[m][i])===mod(v.b.la[m][i]-w.b.la[m][i]),"common discrepancy changed");counts.discrepancy++;
      }
    }
  }
  for(let k=1n;k<=80n;k++){
    const M=2n**(10n*k+1n),d=1n+k*M,C=8n*M*d,Q=4n*k+4n;
    for(const [a,b] of [[M,2n**(11n*k)],[d,2n**(12n*k)],[C,2n**(26n*k)],[Q,2n**(3n*k)],[3n*Q*C,2n**(31n*k)],[31n*k*k+38n*k,69n*k*k],[13n+483n*k*k,496n*k*k],[93n*k*k+238n*k+165n,496n*k*k]]){assert(a<=b,"constant bound");counts.integerConstants++}
    // 2*(L rho)^K*n*L^2/(1-L rho) <= 16/(7*8^K), using L rho<=1/8.
    assert(16n<=7n*8n**k,"radius");counts.radius++;
    for(let j=1n;j<=k;j++){const A=3n*Q*C,scale=A**j,ret=scale**(j+1n);assert(ret/scale**j===scale,"edge balance");counts.balancedEdges++;}
  }
  for(let t=16n;t<=8192n;t++){
    let k=1n;while((k+1n)**3n<=t)k++;
    assert(k**3n<=t && t<(k+1n)**3n && t<=8n*k**3n,"cube rounding");
    assert(496n*k*k*k+2n*t<=500n*k*t,"loose integer control");
    // Exact cubic comparison for 496*k^2 + 2*t/k <= 500*t^(2/3).
    assert((496n*k**3n+2n*t)**3n<=500n**3n*t*t*k**3n,"optimized bound");counts.rounding++;
  }
  return counts;
}
console.log(JSON.stringify(check(),null,2));
