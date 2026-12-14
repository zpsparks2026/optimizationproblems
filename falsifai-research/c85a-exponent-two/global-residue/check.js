console.log(JSON.stringify((function check(){
  let counts={rational:0,determinant:0,residue:0,mutations:0};
  const f=(n,d=1n)=>[BigInt(n),BigInt(d)],add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
  const req=(c,m)=>{if(!c)throw Error(m)};
  for(let k=1n;k<=1000n;k++){
    const q=f(1n,2500n*k*k),r=f(1n,100n*k),R=f(1n,100000n*k*k),inv=f(100,99),inv2=mul(inv,inv),a=f(24,1000),M=k+1n;
    const B=mul(mul(f(108n*k*k*k),mul(q,q)),inv2),A=add(inv,mul(mul(f(18n*k*k),q),inv2));
    const N=add(f(1,99),mul(mul(q,add(f(18n*k*k),mul(f(216n*k*k*k),q))),inv2));
    const d0=mul(f(3n*k*M),mul(R,R)); // upper bound n>=1
    const tests=[le(mul(f(2),q),f(1n,6n*k)),lt(mul(f(18n*k*k),q),f(1,100)),lt(B,f(1,10000)),lt(A,f(103,100)),lt(add(A,mul(f(2),B)),f(2)),lt(N,f(1,16)),lt(d0,f(1,1000)),lt(add(mul(a,f(9,4)),mul(d0,f(1,2))),f(1,2)),lt(add(mul(a,f(3)),d0),f(1,8)),lt(mul(a,f(M,4000000n*k*k)),f(1,16)),le(f(12n*k*(800n*k+1n)),f(10000n*k*k)),le(mul(f(2n*k),q),f(1)),le(f(4n,8n*k+1n),f(1)),le(f(1n,3n*k),f(4n,8n*k+1n)),le(mul(f(3),r),f(1))];
    for(const x of tests){req(x,"rational K="+k);counts.rational++}
  }
  const p=1009, mod=x=>((x%p)+p)%p, inv=x=>{x=mod(x);req(x!==0,"zero inverse");let y=1,n=p-2;while(n){if(n&1)y=mod(y*x);x=mod(x*x);n>>=1}return y};
  const prod=a=>a.reduce((x,y)=>mod(x*y),1);
  function det(A){A=A.map(x=>x.slice());let d=1;for(let i=0;i<A.length;i++){let j=i;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0;if(j!==i){[A[j],A[i]]=[A[i],A[j]];d=mod(-d)}const v=A[i][i];d=mod(d*v);const vi=inv(v);for(let k=i+1;k<A.length;k++){const c=mod(A[k][i]*vi);for(let l=i;l<A.length;l++)A[k][l]=mod(A[k][l]-c*A[i][l])}}return d}
  for(let K=1;K<=8;K++)for(let seed=1;seed<=24;seed++){
    const d=2*K+1, labels=Array.from({length:d},(_,i)=>mod(3+i*(seed+1))), z=seed+2, lambda=500+seed, residues=Array(d).fill(0), mat=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?mod(lambda-labels[i]):0));
    const prefix=[];for(let arm=0;arm<2;arm++)for(let j=1;j<=K;j++){const y=arm*K+j, prev=j===1?0:y-1, nodes=[0,...Array.from({length:j},(_,k)=>arm*K+k+1)];mat[y][prev]=mod(-z);let r=mod(seed*17+arm*11+j*7);if(!r)r=1;mat[0][y]=mod(-z*r);let zp=1;for(let k=0;k<=j;k++)zp=mod(zp*z);let W=mod(r*zp);const part=prod(nodes.map(i=>lambda-labels[i]));let sum=0;for(const i of nodes){const P=prod(nodes.filter(x=>x!==i).map(x=>labels[i]-labels[x]));residues[i]=mod(residues[i]+W*inv(P));sum=mod(sum+inv(P)*inv(lambda-labels[i]))}
      req(sum===inv(part),"partial fraction");counts.residue++;prefix.push([W,part]);}
    let normalized=1;for(let i=0;i<d;i++)normalized=mod(normalized-residues[i]*inv(lambda-labels[i]));let direct=1;for(const [W,part] of prefix)direct=mod(direct-W*inv(part));const expected=mod(prod(labels.map(a=>lambda-a))*normalized);req(normalized===direct&&det(mat)===expected,"determinant");counts.determinant++;mat[0][1]=mod(mat[0][1]-z);req(det(mat)!==expected,"mutation");counts.mutations++;
  }
  return counts;
})(),null,2));
