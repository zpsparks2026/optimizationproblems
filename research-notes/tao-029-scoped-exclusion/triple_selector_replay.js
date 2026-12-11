function selectorAudit(w){
  const I=[0,1,2,3],E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],N=BigInt(w.N),d=BigInt(w.den),W=BigInt(w.weights_den);
  const det=A=>!A.length?1n:A.length===1?A[0][0]:A[0].reduce((z,a,j)=>z+(j%2?-1n:1n)*a*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
  const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,abs=a=>a<0n?-a:a;
  const rat=(a,b)=>{const g=gcd(a,b);return `${a/g}/${b/g}`};
  const normVec=v=>{let g=v.reduce((a,b)=>gcd(a,b),0n);return g?v.map(x=>x/g):v};
  const assert=(a,m)=>{if(!a)throw Error(m)};
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n);
  const quad=(M,v)=>dot(v,M.map(r=>dot(r,v)));
  // Exact recursive Schur congruence. Matrix and witness rescalings are positive.
  function neg(M){
    let n=M.length;if(!n)return null;
    let i=M.findIndex((r,k)=>r[k]<0n);if(i>=0)return Array.from({length:n},(_,j)=>j===i?1n:0n);
    for(let i=0;i<n;i++)if(M[i][i]===0n)for(let j=0;j<n;j++)if(M[i][j]!==0n){
      let v=Array(n).fill(0n);v[i]=-(M[i][j]>0n?1n:-1n)*(abs(M[j][j])+abs(M[i][j])+1n);v[j]=abs(M[i][j]);assert(quad(M,v)<0n,"zero pivot witness");return normVec(v)}
    let p=M.findIndex((r,k)=>r[k]>0n);if(p<0)return null;
    let ix=Array.from({length:n},(_,j)=>j).filter(j=>j!==p),a=M[p][p],b=ix.map(i=>M[p][i]);
    let S=ix.map((i,k)=>ix.map((j,l)=>a*M[i][j]-b[k]*b[l]));let g=S.flat().reduce((a,b)=>gcd(a,b),0n);if(g)S=S.map(r=>r.map(t=>t/g));
    let y=neg(S);if(!y)return null;let v=Array(n).fill(0n);v[p]=-dot(b,y);ix.forEach((i,k)=>v[i]=a*y[k]);v=normVec(v);assert(quad(M,v)<0n,"Schur lifting");return v;
  }
  let bins={};for(const row of w.support){let a=BigInt(row[6]),G=I.map(i=>I.map(j=>i===j?d:0n));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=BigInt(row[k]));let g4=det(G);
    for(let j=0;j<4;j++){let A=I.filter(i=>i!==j),G3=A.map(i=>A.map(k=>G[i][k])),g3=det(G3),u=[G3[0][1],G3[0][2],G3[1][2]].sort((a,b)=>a<b?-1:a>b?1:0),key=u.join(","),b=bins[key]||{x:u[0]+u[1]+u[2],y:u[0]*u[1]+u[0]*u[2]+u[1]*u[2],z:u[0]*u[1]*u[2],a:0n,b:0n};b.a+=a*g3;b.b+=a*g4;bins[key]=b}}
  const cells=Object.values(bins);
  function makeBasis(D){let ex=[];for(let i=0;i<=D;i++)for(let j=0;i+2*j<=D;j++)for(let k=0;i+2*j+3*k<=D;k++)ex.push([i,j,k]);ex.sort((a,b)=>a[0]+2*a[1]+3*a[2]-b[0]-2*b[1]-3*b[2]||a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);return ex}
  // Find a compact floating candidate by Jacobi, then test exactly. Exact Schur witness is fallback.
  function compact(M,v){
    let n=M.length, sc=M.map((r,i)=>Math.sqrt(Math.max(1,Number(abs(r[i]))))),A=M.map((r,i)=>r.map((x,j)=>Number(x)/(sc[i]*sc[j]))),Q=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
    for(let it=0;it<100*n*n;it++){let p=0,q=0,best=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let z=Math.abs(A[i][j]);if(z>best){best=z;p=i;q=j}}if(best<1e-12)break;let ang=.5*Math.atan2(2*A[p][q],A[q][q]-A[p][p]),c=Math.cos(ang),s=Math.sin(ang),app=A[p][p],aqq=A[q][q],apq=A[p][q];for(let i=0;i<n;i++)if(i!==p&&i!==q){let x=A[i][p],y=A[i][q];A[i][p]=A[p][i]=c*x-s*y;A[i][q]=A[q][i]=s*x+c*y}A[p][p]=c*c*app-2*s*c*apq+s*s*aqq;A[q][q]=s*s*app+2*s*c*apq+c*c*aqq;A[p][q]=A[q][p]=0;for(let i=0;i<n;i++){let x=Q[i][p],y=Q[i][q];Q[i][p]=c*x-s*y;Q[i][q]=s*x+c*y}}
    let p=A.reduce((b,r,i)=>r[i]<A[b][b]?i:b,0),x=Q.map((r,i)=>r[p]/sc[i]),mx=Math.max(...x.map(Math.abs));for(let scale of [10,100,1000,10000,100000,1000000]){let z=normVec(x.map(t=>BigInt(Math.round(scale*t/mx))));if(quad(M,z)<0n)return {v:z,method:"exact check of rounded Jacobi direction"}}return {v,method:"exact Schur congruence"};
  }
  let result={};
  for(let side of ["lower","upper"]){let trials=[],found=null;
    for(let D=0;D<=8;D++){let ex=makeBasis(D),M=ex.map(()=>ex.map(()=>0n));for(const b of cells){let gap=side==="lower"?100n*(N-3n)*b.b-1339n*d*b.a:2101n*d*b.a-100n*(N-3n)*b.b;let val=ex.map(([i,j,k])=>b.x**BigInt(i)*b.y**BigInt(j)*b.z**BigInt(k)*d**BigInt(D-i-2*j-3*k));for(let i=0;i<ex.length;i++)for(let j=0;j<ex.length;j++)M[i][j]+=gap*val[i]*val[j]}
      let v=neg(M);trials.push({degree:D,dimension:ex.length,negative:v!==null});if(v){let c=compact(M,v),q=quad(M,c.v);assert(q<0n,"negative selector");let norm=0n;
        for(const b of cells){let val=ex.map(([i,j,k])=>b.x**BigInt(i)*b.y**BigInt(j)*b.z**BigInt(k)*d**BigInt(D-i-2*j-3*k));norm+=b.a*dot(val,c.v)**2n}
        assert(norm>0n,"positive anchor norm");found={degree:D,terms:ex.map((e,i)=>({exponents:e,coefficient:String(c.v[i])})).filter(t=>t.coefficient!=="0"),method:c.method,exact_weighted_gap:rat(q,100n*d**BigInt(4+2*D)*W),exact_conditional_gap:rat(q,100n*d*norm),exact_anchor_weight:rat(norm,d**BigInt(3+2*D)*W),integer_quadratic:String(q)};break}
    }result[side]={trials,found};
  }
  return result;
}
if(require.main===module){const fs=require('fs');for(const p of process.argv.slice(2))console.log(JSON.stringify(selectorAudit(JSON.parse(fs.readFileSync(p,'utf8'))),null,2));}
module.exports={selectorAudit};
