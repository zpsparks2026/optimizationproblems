function verify(base,patch){
  "use strict";
  const A=(ok,msg)=>{if(!ok)throw new Error(msg)};
  const D=base.pendant_families, N=D.length;
  A(N===20,"unexpected dictionary size");
  A(base.products.length===459,"base product count");
  const drop=new Set(patch.remove);
  A(drop.size===31&&patch.remove.every(i=>Number.isInteger(i)&&i>=0&&i<459),"invalid deletion indices");
  A(patch.add.length===30,"addition count");
  const P=base.products.filter((_,i)=>!drop.has(i)).concat(patch.add);
  A(P.length===458,"reconstructed product count");
  const mem=new Int32Array(1024);
  for(let i=0;i<N;i++){
    A(Array.isArray(D[i])&&D[i].length&&new Set(D[i]).size===D[i].length,"bad pendant family");
    for(const x of D[i]){A(Number.isInteger(x)&&x>=0&&x<1024,"bad pendant mask");mem[x]|=1<<i}
  }
  const subset=(x,y)=>(x&y)===x, ie=(x,y,z)=>(x&y)===(x&z)&&(x&y)===(y&z);
  const le=new Uint8Array(N*N), strict=new Uint8Array(N*N), T=new Int32Array(N*N), U=new Int32Array(N*N);
  for(let i=0;i<N;i++)for(let j=0;j<N;j++){
    const p=i*N+j;
    for(const x of D[i])for(const y of D[j]){
      if(subset(x,y)){le[p]=1;if(x!==y)strict[p]=1}
      const b=x&y,f=1023^(x|y);
      for(let s=f;;s=(s-1)&f){
        const z=b|s;T[p]|=mem[z];
        if(x!==y||x!==z)U[p]|=mem[z];
        if(s===0)break;
      }
    }
  }
  for(let i=0;i<N;i++){A(!strict[i*N+i],"pendant containment "+i);A(!(U[i*N+i]&(1<<i)),"pendant sunflower "+i)}
  const boxLe=(x,y)=>subset(x[0],y[0])&&le[x[1]*N+y[1]]&&le[x[2]*N+y[2]];
  const boxTri=(x,y,z)=>ie(x[0],y[0],z[0])&&(T[x[1]*N+y[1]]&(1<<z[1]))&&(T[x[2]*N+y[2]]&(1<<z[2]));
  const cp=(H,J)=>{for(const x of H)for(const y of J)if(boxLe(x,y))return true;return false};
  const ct=(H,J,K)=>{for(const x of H)for(const y of J)for(const z of K)if(boxTri(x,y,z))return true;return false};
  let internal=0,halfPairs=0,pairs=0,triples=0;
  let counts=[0n,0n,0n,0n];
  for(let i=0;i<P.length;i++){
    A(Array.isArray(P[i])&&P[i].length===2,"bad product");
    const w=[];
    for(let s=0;s<2;s++){
      const H=P[i][s],v=[0n,0n],allowed=s===0?1009:1010;
      A(Array.isArray(H)&&H.length>0,"empty half");
      for(const box of H){
        A(Array.isArray(box)&&box.length===3,"bad box");
        const [m,a,b]=box;
        A(Number.isInteger(m)&&m>=0&&m<1024&&(m&~allowed)===0,"bad core");
        A(Number.isInteger(a)&&a>=0&&a<N&&Number.isInteger(b)&&b>=0&&b<N,"bad pendant type");
        v[(m>>s)&1]+=BigInt(D[a].length)*BigInt(D[b].length);
      }
      for(let a=0;a<H.length;a++)for(let b=a+1;b<H.length;b++){halfPairs++;A(!boxLe(H[a],H[b])&&!boxLe(H[b],H[a]),"half containment "+i+","+s+","+a+","+b)}
      for(let a=0;a<H.length;a++)for(let b=a;b<H.length;b++)for(let c=b;c<H.length;c++){
        internal++;
        if(a!==c)A(!boxTri(H[a],H[b],H[c]),"half triple "+i+","+s+","+a+","+b+","+c);
      }
      w.push(v)
    }
    for(let a=0;a<2;a++)for(let b=0;b<2;b++)counts[2*a+b]+=w[0][a]*w[1][b];
  }
  for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
    pairs++;
    A(!(cp(P[i][0],P[j][0])&&cp(P[i][1],P[j][1]))&&!(cp(P[j][0],P[i][0])&&cp(P[j][1],P[i][1])),"product containment "+i+","+j);
  }
  for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)for(let k=j;k<P.length;k++){
    if(i===k)continue;triples++;
    A(!(ct(P[i][0],P[j][0],P[k][0])&&ct(P[i][1],P[j][1],P[k][1])),"product sunflower "+i+","+j+","+k);
  }
  A(counts.every((x,i)=>x===BigInt(patch.counts[i])),"port counts differ");
  const [a,b,c,d]=counts, q=BigInt(patch.q),den=BigInt(patch.den),S=10n**90n, steps=patch.squarings;
  A(q===15678684781350837082n&&den===10n**19n&&steps===59,"unexpected endpoint or certificate parameters");
  const q52=q**52n,d52=den**52n;
  let H=[b,a,d,c].map(v=>S*v*d52/q52);
  for(let i=0;i<steps;i++){const [w,x,y,z]=H;H=[w*w+x*y,w*x+x*z,y*w+z*y,y*x+z*z].map(v=>v/S)}
  const sum=(H[0]+H[2])*(a+b)+(H[1]+H[3])*(c+d);
  A(sum*den**54n>S*q**54n,"finite strict rate fails");
  const denom52=den**52n;
  const sign=(u)=>{const v=u**52n;A(v>b*denom52&&v>c*denom52,"root branch");return (v-b*denom52)*(v-c*denom52)-a*d*denom52**2n};
  A(sign(q)<0n&&sign(q+1n)>0n,"limit bracket");
  return {products:P.length,pendants:N,halfPairs,halfTriples:internal,productPairs:pairs,productTriples:triples,counts:counts.map(String),total:String(counts.reduce((s,x)=>s+x,0n)),q:String(q),den:String(den),squarings:steps,chainLength:String((1n<<BigInt(steps))+1n),scaledCountLower:String(sum),strict:true,limitBracket:{lower:"1.5678684781350837082",upper:"1.5678684781350837083"}}
}
if (require.main === module) {
  const fs = require("node:fs"), path = require("node:path"), crypto = require("node:crypto");
  if (process.argv.length !== 3) throw new Error("usage: node verify.cjs base-c49.json");
  const raw=fs.readFileSync(process.argv[2]);
  const patch=JSON.parse(fs.readFileSync(path.join(__dirname,"delta.json"),"utf8"));
  const blob=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
  if(blob!=="38bd6333b242a63ee301e3c09f71071bdb4c0308"||blob!==patch.source.gitBlob)throw new Error("upstream source pin mismatch");
  console.log(JSON.stringify(verify(JSON.parse(raw.toString("utf8")),patch),null,2));
}
module.exports={verify};
