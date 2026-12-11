// Exact integer coefficient calculations in the two-isometry word algebra.
// No relation uu*+vv*=1 is imposed. Run with Node.js.
function check(){
  const I=new Map([["|",1]]);
  const term=(a,b=a)=>new Map([[a+"|"+b,1]]);
  const add=(...xs)=>{const r=new Map();for(const x of xs)for(const[k,v]of x){const z=(r.get(k)||0)+v;if(z)r.set(k,z);else r.delete(k)}return r};
  const neg=x=>new Map([...x].map(([k,v])=>[k,-v]));
  const sub=(x,y)=>add(x,neg(y));
  const star=x=>new Map([...x].map(([k,v])=>{const[a,b]=k.split("|");return[b+"|"+a,v]}));
  const mul=(x,y)=>{const r=new Map();for(const[k,v]of x)for(const[l,w]of y){const[a,b]=k.split("|"),[c,d]=l.split("|");let t;if(c.startsWith(b))t=a+c.slice(b.length)+"|"+d;else if(b.startsWith(c))t=a+"|"+d+b.slice(c.length);else continue;const z=(r.get(t)||0)+v*w;if(!Number.isSafeInteger(z))throw Error("overflow");if(z)r.set(t,z);else r.delete(t)}return r};
  const eq=(x,y)=>sub(x,y).size===0, proj=x=>eq(x,star(x))&&eq(mul(x,x),x);
  const s=j=>"0".repeat(j-1)+"1";
  const counts={partition:0,projections:0,orthogonality:0,partial_isometries:0,corner_isometries:0,matrix_units:0,scalar:0,negative:0};
  function yes(ok,k){if(!ok)throw Error(k);counts[k]++}
  for(let n=3;n<=40;n++){
    const es=Array.from({length:n-1},(_,i)=>term(s(i+1)));
    const e0=sub(I,add(...es)),q=sub(I,add(es[0],es[1]));
    const f=[];for(let j=1;j<n;j++)for(let k=1;k<=2;k++)f.push(s(j)+s(k));
    const P=f.slice(0,n+1), rem=f.slice(n+1);
    const w=Array.from({length:n-1},(_,i)=>mul(term(s(i+1),""),q));
    w.push(add(e0,...rem.map((word,i)=>term(word,s(i+3)))));
    const ps=w.map(x=>mul(x,star(x))), qs=P.map(word=>term(word));
    yes(eq(ps[n-1],add(e0,...rem.map(word=>term(word)))),"partition");
    yes(eq(add(...ps,...qs),I),"partition");
    yes(ps.every(p=>p.size>0)&&qs.every(p=>p.size>0),"partition");
    for(const p of [...ps,...qs,q,e0])yes(proj(p),"projections");
    const all=[...ps,...qs];for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++)yes(mul(all[i],all[j]).size===0,"orthogonality");
    for(const x of w)yes(eq(mul(star(x),x),q),"partial_isometries");
    const v=P.map(word=>term(word,""));for(const x of v)yes(eq(mul(star(x),x),I),"partial_isometries");
    const z=["0","1"].map(letter=>mul(term(s(3)+letter,""),q));
    for(const x of z){yes(eq(mul(star(x),x),q),"corner_isometries");yes(eq(mul(q,x),x)&&eq(mul(x,q),x),"corner_isometries")}
    yes(mul(star(z[0]),z[1]).size===0,"corner_isometries");
    if(n<=8)for(const family of [w,v]){const m=family.length,units=family.map(x=>family.map(y=>mul(x,star(y))));for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++)for(let l=0;l<m;l++)yes(eq(mul(units[i][j],units[k][l]),j===k?units[i][l]:new Map()),"matrix_units")}
    yes(!eq(add(...qs),I),"negative");
    yes(!eq(add(...ps),I),"negative");
    yes(!eq(add(...ps,...qs.slice(1)),I),"negative");
    yes(!eq(mul(w[0],star(w[0])),q),"negative");
    const N=BigInt(n);yes(49152n*N*N+258n*N<=50000n*N*N,"scalar");
  }
  for(let k=1n;k<=512n;k++){const n=2n*k+10n;yes(65n*n<=2n**(k+9n),"scalar");yes(n+1n<=15n*(k===1n?1n:k-1n),"scalar")}
  return counts;
}
console.log(JSON.stringify(check()));
