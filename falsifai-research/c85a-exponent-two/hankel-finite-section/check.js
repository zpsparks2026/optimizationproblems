// Original reproducible static fixed-block Hankel rank test; Zach Sparks, falsIF.ai, with GPT-6.2.
function run(p,R){
  const mod=x=>((x%p)+p)%p;
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  const pow=(a,n)=>{let b=1;for(;n;n=Math.floor(n/2),a=mod(a*a))if(n%2)b=mod(b*a);return b};
  const inv=a=>{assert(mod(a)!==0,"zero denominator");return pow(mod(a),p-2)};
  const omega=Array.from({length:p-2},(_,i)=>i+2).find(x=>mod(x*x+x+1)===0);
  const vertex=(b,g,h)=>[b,((g%3)+3)%3,h].join(",");
  const parts=y=>y.split(",").map(Number);
  const color=y=>parts(y)[0], label=y=>pow(omega,parts(y)[1]);
  const parent=y=>{const [b,g,h]=parts(y);return vertex(1-b,g-1-h%2,Math.floor(h/2))};
  const block=c=>{const [b,g,h]=parts(c);return [c,vertex(1-b,g+1,2*h),vertex(1-b,g+2,2*h+1)]};
  const center=(y,b)=>color(y)===b?y:parent(y);
  const root=vertex(0,0,0),v=block(root),ws=v.map(y=>center(y,1)),cols=[...new Set(ws.flatMap(block))].sort();
  const centers=new Set([root,...ws]);
  for(const c of [...centers]){let y=c;while(!centers.has(parent(y))){y=parent(y);centers.add(y)}}
  const vertices=[...centers].sort(),idx=new Map(vertices.map((y,i)=>[y,i]));
  assert(vertices.every(y=>centers.has(parent(y))),"ancestor closure");
  const vars=R=>Array.from({length:R-1},(_,i)=>i+2).flatMap(r=>cols.filter(y=>r%2===(color(y)^color(root))).map(y=>[r,y]));
  const Z=2*(vars(R).length+4)+R+2,M=Math.floor((Z+2)/2),key=(c,y)=>c+";"+y;
  function solve(A,B){
    const N=A.length,m=A[0].length;
    A=A.map((row,i)=>[...row.map(mod),mod(B[i])]);
    const piv=[],rowids=Array.from({length:N},(_,i)=>i);let rank=0;
    for(let j=0;j<m&&rank<N;j++){
      let k=rank;while(k<N&&!A[k][j])k++;if(k===N)continue;
      [A[k],A[rank]]=[A[rank],A[k]];[rowids[k],rowids[rank]]=[rowids[rank],rowids[k]];
      const z=inv(A[rank][j]);A[rank]=A[rank].map(x=>mod(z*x));
      for(let i=0;i<N;i++)if(i!==rank&&A[i][j]){const s=A[i][j];A[i]=A[i].map((x,l)=>mod(x-s*A[rank][l]))}
      piv.push(j);rank++;
    }
    const bad=A.some(row=>!row.slice(0,m).some(Boolean)&&row[m]!==0),sol=Array(m).fill(0);
    if(!bad)piv.forEach((j,i)=>sol[j]=A[i][m]);
    return {rank,bad,sol};
  }
  const L=vertices.map(y=>{const row=Array(vertices.length).fill(0),sgn=color(y)?-1:1;row[idx.get(y)]=sgn;row[idx.get(parent(y))]+=sgn*inv(2);return row});
  const s=new Map(vertices.map(c=>[c,Array(M+1).fill(0)])),lam=new Map(vertices.flatMap(c=>block(c).map(y=>[key(c,y),[label(y),...Array(M).fill(0)]])));
  const conv=(A,B,k)=>{let x=0;for(let i=0;i<=k;i++)x=mod(x+(A[i]||0)*(B[k-i]||0));return x};
  const cubic=(A,k)=>{let x=0;for(let i=0;i<=k;i++)for(let j=0;j<=k-i;j++)x=mod(x+A[i]*A[j]*A[k-i-j]);return x};
  let rootChecks=0,matchChecks=0,eigenChecks=0,inverseChecks=0,parityChecks=0;
  for(let k=1;k<=M;k++){
    for(const c of vertices)for(const y of block(c)){
      const A=lam.get(key(c,y));A[k]=mod((3*label(c)*inv(2)*conv(s.get(c),A,k)-cubic(A,k))*inv(3*label(y)**2));
    }
    const rhs=vertices.map(y=>-Number(k===1)-lam.get(key(center(y,0),y))[k]+lam.get(key(center(y,1),y))[k]);
    const ans=solve(L,rhs);assert(ans.rank===vertices.length&&!ans.bad,"source inverse");
    vertices.forEach((c,i)=>{
      const x=ans.sol[i];s.get(c)[k]=x;
      for(const y of block(c)){const A=lam.get(key(c,y));A[k]=mod(A[k]+x*(y===c?1:-inv(2)));
        assert(mod(cubic(A,k)-3*label(c)*inv(2)*(conv(s.get(c),A,k)+label(c)*x))===0,"characteristic");rootChecks++}
    });
    for(const y of vertices){assert(mod(lam.get(key(center(y,0),y))[k]-lam.get(key(center(y,1),y))[k]+Number(k===1))===0,"matching");matchChecks++}
  }
  const mul=(A,B)=>Array.from({length:Z+1},(_,k)=>conv(A,B,k));
  const inverse=A=>{const B=[inv(A[0]),...Array(Z).fill(0)];for(let k=1;k<=Z;k++)B[k]=mod(-B[0]*conv(A,B,k));return B};
  const shift=(A,d)=>Array.from({length:Z+1},(_,k)=>mod(A[k-d]||0));
  const unit=()=>[1,...Array(Z).fill(0)];
  const eigenSeries=(c,y)=>Array.from({length:Z+2},(_,k)=>k%2?0:lam.get(key(c,y))[k/2]);
  function eigenmat(c){
    const vs=block(c),G=new Map();
    for(const y of vs){
      const eigen=eigenSeries(c,y),gap=x=>{const e=eigen.slice(0,Z+1);e[0]=mod(e[0]-label(x));return inverse(e)};
      G.set(key(y,y),unit());
      if(y===c)for(const x of vs.slice(1))G.set(key(x,y),shift(gap(x),1));
      else{const e=eigen.slice();e[0]=0;G.set(key(c,y),shift(e,-1));const x=vs.find(x=>x!==c&&x!==y);G.set(key(x,y),mul(shift(G.get(key(c,y)),1),gap(x)))}
    }
    // Independent direct coefficient verification of P G = G Lambda in the original star.
    const source=Array.from({length:Z+2},(_,k)=>k%2?0:(s.get(c)[k/2]||0));
    const ret=x=>shift(source,-1).map(u=>mod(u*(label(c)-label(x))*inv(2)));
    for(const x of vs)for(const y of vs){
      const A=G.get(key(x,y)),eigen=eigenSeries(c,y);
      for(let k=0;k<=Z;k++){
        let lhs=label(x)*A[k];
        if(x===c)for(const u of vs.slice(1))lhs+=conv(ret(u),G.get(key(u,y)),k);
        else if(k)lhs+=G.get(key(c,y))[k-1];
        assert(mod(lhs-conv(A,eigen,k))===0,"direct eigen identity");eigenChecks++;
      }
    }
    return G;
  }
  function matinv(c,G){
    const vs=block(c),B=new Map(vs.flatMap(x=>vs.map(y=>[key(x,y),[Number(x===y),...Array(Z).fill(0)]])));
    for(let k=1;k<=Z;k++)for(const x of vs)for(const y of vs){
      let a=0;for(const z of vs)for(let j=1;j<=k;j++)a=mod(a+G.get(key(x,z))[j]*B.get(key(z,y))[k-j]);B.get(key(x,y))[k]=mod(-a);
    }
    for(const x of vs)for(const y of vs)for(let k=0;k<=Z;k++){
      const a=vs.reduce((v,z)=>v+conv(B.get(key(x,z)),G.get(key(z,y)),k),0);
      assert(mod(a-Number(k===0&&x===y))===0,"reverse inverse");inverseChecks++;
    }
    return B;
  }
  const G=eigenmat(root),F=new Map(cols.map(x=>[x,Array(Z+1).fill(0)]));
  v.forEach((k,i)=>{const c=ws[i],B=matinv(c,eigenmat(c));for(const x of block(c)){const a=mul(G.get(key(root,k)),B.get(key(k,x)));F.set(x,F.get(x).map((u,j)=>mod(u+a[j])))}});
  for(const x of cols){assert(F.get(x)[0]===Number(x===root),"F0");for(let k=0;k<=Z;k++)if(k%2!==(color(x)^color(root))){assert(F.get(x)[k]===0,"parity");parityChecks++}}
  const target=v[1],coef=mod((label(root)-label(target))*inv(2));
  const cases=[...new Set([2,3,4,6,8,12,16,20,R].filter(x=>x<=R))];
  const ranks=cases.map(r=>{
    const vv=vars(r),N=vv.length,ls=Array.from({length:N+4},(_,i)=>2*(i+1));
    const A=ls.map(l=>vv.map(([j,y])=>-F.get(y)[l+j])),B=ls.map(l=>mod(coef*s.get(root)[(l+2)/2]));
    const test=solve(A,B);
    // Positive consistency control: replace target by an actual linear combination.
    const good=solve(A,A.map(row=>mod(row.reduce((acc,x,j)=>acc+x*(j+1),0))));
    assert(good.rank===test.rank&&!good.bad,"generated-target positive control");
    assert(test.rank===N&&test.bad,"full-column augmented rank obstruction");
    return {R:r,columns:N,rank:test.rank,augmented_rank:test.rank+1,rows:ls.length,positive_control:true};
  });
  return {p,omega,centers:vertices,support:cols,degree:Z,root_t2:s.get(root)[1],root_t4:s.get(root)[2],checks:{rootChecks,matchChecks,eigenChecks,inverseChecks,parityChecks},ranks};
}
const R=Number(process.argv[2]||32); console.log(JSON.stringify([run(1009,R),run(1093,R)],null,2));
