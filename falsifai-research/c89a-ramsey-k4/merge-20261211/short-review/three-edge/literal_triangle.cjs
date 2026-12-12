function literalTriangle(R,vertices,amplitudes,D=1048576n){
 const need=(x,m)=>{if(!x)throw Error(m)},n=R.length,abs=x=>x<0n?-x:x;
 need(vertices.length===3&&new Set(vertices).size===3&&vertices.every(x=>Number.isInteger(x)&&x>=0&&x<n)&&amplitudes.length===3,"vertices/edges");
 const [i,j,k]=vertices,[a,b,c]=amplitudes.map(BigInt),A=[[0n,a,b],[a,0n,c],[b,c,0n]];
 for(let x=0;x<3;x++){need(R[vertices[x]].length===n,"row length");for(let y=0;y<n;y++){const r=R[vertices[x]][y];need(Number.isSafeInteger(r)&&r>=0&&BigInt(r)<=D&&r===R[y][vertices[x]],"row validity");}for(let y=0;y<3;y++){let r=BigInt(R[vertices[x]][vertices[y]]);need(abs(A[x][y])<=r&&abs(A[x][y])<=D-r,"capacity");}}
 const ind=new Map(vertices.map((x,i)=>[x,i])),edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 const delta16=labels=>{let base=edges.map(([x,y])=>BigInt(R[labels[x]][labels[y]]));let pert=edges.map(([x,y])=>ind.has(labels[x])&&ind.has(labels[y])?A[ind.get(labels[x])][ind.get(labels[y])]:0n);let p=1n,q=1n;for(let r of base){p*=r;q*=D-r}let total=0n;for(let s=0;s<16;s++){let red=1n,blue=1n;for(let e=0;e<6;e++){let [x,y]=edges[e],r=base[e]+(((s>>x)^(s>>y))&1?-pert[e]:pert[e]);red*=r;blue*=D-r;}total+=red+blue;}return total-16n*(p+q);};
 let outside=0n,inside=0n;for(let l=0;l<n;l++)if(!ind.has(l))outside+=delta16([i,j,k,l]);for(const u of vertices)for(const w of vertices)for(const x of vertices)for(const y of vertices)inside+=delta16([u,w,x,y]);
 let z=24n*outside+inside;need(z%16n===0n,"averaging exact");return {outsideDelta:String(24n*outside/16n),insideDelta:String(inside/16n),total:String(z/16n),outsideCases:n-3,insideCases:81,signCases:16*(n-3+81)};
}
module.exports={literalTriangle};
