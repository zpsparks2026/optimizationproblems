const result = (function run(){
  let seed=20261214n, positive=0, negative=0, cases=0;
  function rnd(){seed=(1664525n*seed+1013904223n)%4294967296n;return seed%7n-3n}
  const zero=()=>[0n], clean=a=>{while(a.length>1&&a.at(-1)===0n)a.pop();return a}, add=(a,b)=>clean(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n))), neg=a=>a.map(x=>-x), sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return clean(c)}, eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
  const matrix=(d,f)=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>f(i,j))), eye=d=>matrix(d,(i,j)=>[i===j?1n:0n]), Z=d=>matrix(d,zero), mAdd=(a,b)=>matrix(a.length,(i,j)=>add(a[i][j],b[i][j])), mSub=(a,b)=>matrix(a.length,(i,j)=>sub(a[i][j],b[i][j])), mMul=(a,b)=>matrix(a.length,(i,j)=>a[i].reduce((s,x,k)=>add(s,mul(x,b[k][j])),zero())), scale=(p,a)=>matrix(a.length,(i,j)=>mul(p,a[i][j])), mEq=(a,b)=>a.every((r,i)=>r.every((p,j)=>eq(p,b[i][j]))), assert=(x)=>{if(!x)throw Error("positive failure");positive++}, reject=(x)=>{if(x)throw Error("negative accepted");negative++};
  function det(a){if(a.length===0)return [1n];let s=zero();for(let j=0;j<a.length;j++){let t=mul(a[0][j],det(a.slice(1).map(r=>r.filter((_,k)=>k!==j))));s=add(s,j%2?neg(t):t)}return s}
  function char(a){let d=a.length,p=Array.from({length:d+1},zero);for(let mask=0;mask<(1<<d);mask++){let ix=Array.from({length:d},(_,i)=>i).filter(i=>(mask>>i)&1), k=ix.length;let x=det(ix.map(i=>ix.map(j=>a[i][j])));p[d-k]=add(p[d-k],k%2?neg(x):x)}return p}
  function evalP(p,a){let out=Z(a.length);for(let j=p.length-1;j>=0;j--)out=mAdd(mMul(out,a),scale(p[j],eye(a.length)));return out}
  for(let d=1;d<=4;d++)for(let t=0;t<60;t++){
    cases++;let A=matrix(d,()=>clean([rnd(),rnd()])), B=matrix(d,()=>clean([rnd(),rnd()])), C=mSub(B,scale([0n,0n,1n],eye(d))), F=matrix(d,(i,j)=>clean([i===j?1n:0n,rnd(),rnd()])), P=char(A), powersA=[eye(d)],powersC=[eye(d)];
    for(let j=1;j<=d;j++){powersA.push(mMul(powersA[j-1],A));powersC.push(mMul(powersC[j-1],C))}
    assert(eq(P[d],[1n]));for(let j=0;j<d;j++)assert(P[j].length<=d-j+1);
    assert(mEq(evalP(P,A),Z(d)));
    let pc=evalP(P,C), leading=matrix(d,(i,j)=>[pc[i][j][2*d]??0n]);
    assert(mEq(leading,scale([d%2?-1n:1n],eye(d))));assert(pc.every(r=>r.every(p=>p.length<=2*d+1)));
    reject(mEq(matrix(d,(i,j)=>[evalP(P,B)[i][j][2*d]??0n]),leading));
    let delta=mSub(mMul(A,F),mMul(F,C)), total=Z(d);
    for(let j=1;j<=d;j++){let E=mSub(mMul(powersA[j],F),mMul(F,powersC[j])), sum=Z(d);for(let k=0;k<j;k++)sum=mAdd(sum,mMul(mMul(powersA[j-1-k],delta),powersC[k]));assert(mEq(E,sum));total=mAdd(total,scale(P[j],E))}
    assert(mEq(mMul(F,pc),scale([-1n],total)));
    reject(mEq(mMul(F,pc),total));
  }
  function choose(n,k){let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x}
  for(let d=1;d<=25;d++)for(let a=1n;a<=5n;a++)for(let m=a;m<=7n;m++){
    let sum=0n, weighted=0n;for(let j=1;j<=d;j++){let v=BigInt(j)*choose(d,j)*a**BigInt(d-j)*m**BigInt(j-1);sum+=v;weighted+=BigInt(d-j+1)*v}
    let closed=BigInt(d)*(a+m)**BigInt(d-1);assert(sum===closed);assert(weighted<=BigInt(d+1)*closed);assert(BigInt(d*(d+1))<=4n**BigInt(d));
  }
  // q=1/(4(M+1)), M positive integer. Exact geometric/inverse/derivative majorants.
  for(let M=1n;M<=1000n;M++){let k=4n*(M+1n);assert(3n*M<=k-1n);assert(M*k<=(k-1n)**2n);reject(3n*M>k-1n)}
  // Incorrect coefficient-degree hypothesis: higher-degree coefficient cancels quadratic shift.
  // P(z,x)=x+z^2, C=-z^2 -> P(C)=0, so degree restriction cannot be dropped from finite quantitative statement.
  assert(eq(add([0n,0n,-1n],[0n,0n,1n]),[0n]));reject([0n,0n,1n].length<=2);
  return {matrix_cases:cases,positive_checks:positive,negative_controls_rejected:negative,seed:"20261214",scope:"exact BigInt polynomial matrices, coefficient leading degree, telescoping identities and scalar estimates; no universal operator certification"};
})();
console.log(JSON.stringify(result,null,2));
