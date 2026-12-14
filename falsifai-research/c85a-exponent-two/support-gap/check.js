function check(){
  const assert=(b,msg)=>{if(!b)throw Error(msg)};
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){a=abs(a);b=abs(b);while(b){let z=a%b;a=b;b=z;}return a||1n}
  function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denom");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
  const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],zero=Q(0),one=Q(1),mag=a=>Q(abs(a[0]),a[1]),le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
  const sum=xs=>xs.reduce(add,zero);
  let counts={forest_cases:0,edge_gap_checks:0,distinct_labels:0,negative_coloring:0,star_cases:0,coefficient_entries:0,diagonal_formula_checks:0,support_checks:0,negative_derivative:0,dyadic_checks:0};
  let seed=20261214n;
  function rand(n){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(n))}
  function forest(n){let order=Array.from({length:n},(_,i)=>i);for(let i=n-1;i;i--){let j=rand(i+1);[order[i],order[j]]=[order[j],order[i]]}let e=[];for(let i=1;i<n;i++)if(rand(5))e.push([order[i],order[rand(i)]]);return e}
  function color(n,edges){let adj=Array.from({length:n},()=>new Set());for(let [u,v] of edges){adj[u].add(v);adj[v].add(u)}let alive=new Set(Array.from({length:n},(_,i)=>i)),order=[];while(alive.size){let v=[...alive].find(i=>[...adj[i]].filter(j=>alive.has(j)).length<=3);if(v===undefined)return null;alive.delete(v);order.push(v)}let c=Array(n).fill(-1);for(let v of order.reverse()){let used=new Set([...adj[v]].map(i=>c[i]));c[v]=[0,1,2,3].find(k=>!used.has(k))}return c}
  for(let n=2;n<=64;n++)for(let run=0;run<16;run++){let edges=[...forest(n),...forest(n)],c=color(n,edges);assert(c&&c.every(i=>i>=0&&i<=3),"color");let labels=c.map((v,i)=>v*2*(n+1)+i),d=8*(n+1);assert(new Set(labels).size===n,"distinct");counts.distinct_labels+=n;for(let [u,v] of edges){assert(c[u]!==c[v]&&8*Math.abs(labels[u]-labels[v])>=d,"gap");counts.edge_gap_checks++;assert(8*Math.abs(u-v)<d,"bad all-one coloring");counts.negative_coloring++}counts.forest_cases++}
  let k5=[];for(let i=0;i<5;i++)for(let j=0;j<i;j++)k5.push([i,j]);assert(color(5,k5)===null,"K5 rejection");counts.negative_coloring++;
  for(let m=2;m<=16;m++)for(let sig of [-1,1])for(let position of [0,1,2])for(let tnum of [-1,0,1]){
    const n=m+1,t=Q(tnum,4),a=[sig===1?Q(position,8):Q(6+position,8)];for(let j=1;j<=m;j++)a.push(add(sig===1?Q(3,4):zero,Q(j,4*m)));
    let alpha=[Q(-sig*m,m-1),...Array(m).fill(Q(sig,m-1))],g=a.map(x=>sub(x,a[0]));
    const mat=()=>Array.from({length:n},()=>Array(n).fill(zero));
    let B=mat();for(let j=1;j<n;j++){B[0][j]=one;B[j][0]=mul(alpha[j],g[j]);assert(le(Q(1,2),mag(g[j]))&&le(mag(g[j]),one),"star gap")}
    let G=[mat()],lam=[a];for(let i=0;i<n;i++)G[0][i][i]=one;
    for(let k=1;k<=4;k++){let BG=mat();for(let i=0;i<n;i++)for(let j=0;j<n;j++)BG[i][j]=i===0?sum(G[k-1].slice(1).map(row=>row[j])):mul(B[i][0],G[k-1][0][j]);let L=BG.map((row,i)=>row[i]);lam.push(L);let V=mat();if(k<4){for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(i===j)continue;let z=BG[i][j];for(let r=1;r<k;r++)z=sub(z,mul(G[k-r][i][j],lam[r][j]));if(k>=3)z=sub(z,mul(mul(t,Q(k-2)),G[k-2][i][j]));V[i][j]=div(z,sub(a[j],a[i]));counts.coefficient_entries++;if(k===1||k===3){if((i===0)===(j===0)){assert(eq(V[i][j],zero),"odd support");counts.support_checks++}}else if(i===0||j===0){assert(eq(V[i][j],zero),"even support");counts.support_checks++}}G.push(V)}}
    for(let j=0;j<n;j++){assert(eq(lam[1][j],zero)&&eq(lam[3][j],zero)&&eq(lam[2][j],alpha[j]),"diagonal orders");counts.diagonal_formula_checks+=3;
      let formula=j===0?neg(mul(add(alpha[0],t),sum(alpha.slice(1).map((x,i)=>div(x,g[i+1]))))):add(mul(alpha[j],sum(alpha.slice(1).map((x,i)=>i+1===j?zero:div(x,sub(a[j],a[i+1]))))),div(mul(alpha[j],sub(alpha[0],t)),g[j]));assert(eq(lam[4][j],formula),"fourth formula");counts.diagonal_formula_checks++;
      if(tnum!==0&&j>0){let wrong=add(mul(alpha[j],sum(alpha.slice(1).map((x,i)=>i+1===j?zero:div(x,sub(a[j],a[i+1]))))),div(mul(alpha[j],add(alpha[0],t)),g[j]));assert(!eq(lam[4][j],wrong),"derivative negative");counts.negative_derivative++}
    }counts.star_cases++;
  }
  for(let k=9n;k<=512n;k++){assert(4n*(8n*k+25n)<(1n<<k),"dyadic bound");assert(8n*(k+1n)+25n<2n*(8n*k+25n),"dyadic monotonic");counts.dyadic_checks+=2}
  return counts
}
console.log(JSON.stringify(check(), null, 2));
