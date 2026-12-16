function weightedChecks(){
 const p=1009,mod=x=>((x%p)+p)%p;let seed=16121685;const rnd=()=>{seed=(1664525*seed+1013904223)>>>0;return 1+seed%(p-1)};
 const inv=x=>{let a=mod(x),b=p-2,r=1;if(!a)throw Error("zero");while(b){if(b&1)r=mod(r*a);a=mod(a*a);b>>=1}return r};
 const M=(n,f=()=>0)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>mod(f(i,j))));
 const I=n=>M(n,(i,j)=>+(i===j)),add=(a,b)=>M(a.length,(i,j)=>a[i][j]+b[i][j]),sub=(a,b)=>M(a.length,(i,j)=>a[i][j]-b[i][j]),sc=(a,s)=>M(a.length,(i,j)=>a[i][j]*s),mul=(a,b)=>{let c=M(a.length);for(let i=0;i<a.length;i++)for(let k=0;k<a.length;k++)if(a[i][k])for(let j=0;j<a.length;j++)c[i][j]=mod(c[i][j]+a[i][k]*b[k][j]);return c};
 const eq=(a,b)=>a.every((r,i)=>r.every((v,j)=>v===b[i][j])),comm=(a,b)=>sub(mul(a,b),mul(b,a));
 const out={cases:0,weightedShiftEntries:0,pencilEntries:0,residueEntries:0,finiteTraceEntries:0,ratioChecks:0,negativeControls:0};
 const ck=(a,b,k)=>{if(!eq(a,b))throw Error(k);out[k]+=a.length*a.length};
 for(let m=3;m<=12;m++)for(let tr=0;tr<5;tr++){
  let c=[0,rnd()],r=Array.from({length:m-1},rnd);for(let j=0;j<m-1;j++)c.push(mod(c[c.length-1]*r[j]));
  let a=M(m,(i,j)=>j===i+1?r[i]:0),v=M(m,(i,j)=>i===j+1?inv(r[j]):0),B=M(m,(i,j)=>+(i===0&&j===0)),b=B,s=add(a,sc(b,c[1]));
  let last=M(m,(i,j)=>+(i===m-1&&j===m-1));
  ck(comm(a,v),sub(B,last),"weightedShiftEntries");
  ck(comm(a,sub(sc(B,inv(c[1])),v)),add(sc(mul(B,s),-inv(c[1])),last),"weightedShiftEntries");
  let power=I(m),z=rnd(),zi=inv(z),zpow=zi,series=M(m),Rinv=M(m);
  for(let k=0;k<m;k++){
   let uj=M(m,(i,j)=>+(i===0&&j===k));ck(mul(b,power),sc(uj,mod(c[k+1]*inv(c[1]))),"weightedShiftEntries");
   series=add(series,sc(uj,mod(c[k+1]*zpow)));Rinv=add(Rinv,sc(power,zpow));
   power=mul(power,a);zpow=mod(zpow*zi)
  }
  let R=sub(sc(I(m),z),a),S=sub(sc(I(m),z),s),H=sub(I(m),series);ck(mul(R,Rinv),I(m),"pencilEntries");ck(mul(S,Rinv),H,"pencilEntries");
  // Finite partial embedding B has bB=P_first, NOT I. Retain that factor in the residue check.
  let lambda=rnd(),T=sc(mul(B,s),mod(-lambda*inv(c[1])));ck(sc(mul(b,T),c[1]),sc(mul(mul(b,B),s),-lambda),"residueEntries");
  power=a;for(let k=1;k<m;k++){ck(mul(mul(b,power),T),M(m),"residueEntries");power=mul(power,a)}
  for(let k=1;k<m;k++){let P=M(m,(i,j)=>+(i===j&&i<k)),E=M(m,(i,j)=>i===k-1&&j===k?r[k-1]:0);ck(comm(P,a),E,"finiteTraceEntries")}
  if(eq(comm(a,v),B))throw Error("finite terminal defect wrongly omitted");out.negativeControls++;
  if(eq(sc(mul(b,T),c[1]),sc(s,-lambda)))throw Error("finite coisometry defect wrongly omitted");out.negativeControls++;
  out.cases++
 }
 for(let j=1n;j<=100n;j++){let q=2n*4n**j,num=16n*q*q+1n,den=4n*(q*q-1n);if(!(num>4n*den&&10n*num<41n*den))throw Error("ratio");out.ratioChecks+=2}
 return out;
}
console.log(JSON.stringify(weightedChecks(),null,2));
