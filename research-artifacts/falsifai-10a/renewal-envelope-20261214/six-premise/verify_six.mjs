// Source-linked fixed-point downstream proof checker. No upstream data redistributed.
function verifySix(arrays) {
  const F=10n**45n, min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
  const floor=(n,d)=>{if(d<=0n)throw Error("denominator");const q=n/d;return n<0n&&n%d!==0n?q-1n:q;};
  const ceil=(n,d)=>-floor(-n,d);
  const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);return[floor(n*F,d),ceil(n*F,d)]};
  const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
  const mul=(a,b)=>{const v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[floor(v.reduce(min),F),ceil(v.reduce(max),F)]};
  const div=(a,b)=>{if(b[0]<=0n)throw Error("division guard");let l=[],u=[];for(const n of a)for(const d of b){l.push(floor(n*F,d));u.push(ceil(n*F,d))}return[l.reduce(min),u.reduce(max)]};
  const pow=(a,n)=>{let z=Q(1);for(let i=0;i<n;i++)z=mul(z,a);return z};
  const fac=n=>{let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f};
  const one=Q(1),zero=Q(0),two=Q(2);
  const require=(v,m)=>{if(!v)throw Error(m)};
  const atan=(x,n=64)=>{require(x[0]>0n&&x[1]<F&&n%2===0,"atan domain");let z=zero,t=x,xx=mul(x,x);for(let j=0;j<n;j++){const a=div(t,Q(2*j+1));z=j%2?sub(z,a):add(z,a);t=mul(t,xx)}return[z[0],add(z,div(t,Q(2*n+1)))[1]]};
  const arc=(r,n=192)=>{require(r[0]>0n&&r[1]<F,"arcsin domain");let z=zero,t=r,rr=mul(r,r);for(let j=0;j<n;j++){z=add(z,t);t=mul(mul(t,rr),Q(BigInt(2*j+1)**2n,BigInt(2*j+2)*BigInt(2*j+3)))}return[z[0],add(z,div(t,sub(one,rr)))[1]]};
  const pi=sub(mul(Q(16),atan(Q(1,5))),mul(Q(4),atan(Q(1,239))));
  const A=[114760n,38780n,14170n,5030n,31602000n,720n];
  const g0=Q(882634026899790n,10n**15n),gFresh=Q(882634027026319n,10n**15n);
  const W=Q(13n,10n**12n),E=Q(2n,10n**15n),target=Q(17796685580n,10n**10n);
  function dyad(s){const m=s.match(/^([+-]?)0x([0-9a-f]+)(?:\.([0-9a-f]*))?p([+-]?\d+)$/i);require(m,"hex dyad");const n=BigInt("0x"+m[2]+(m[3]||""))*(m[1]==="-"?-1n:1n),e=Number(m[4])-4*(m[3]||"").length;return e>=0?Q(n*2n**BigInt(e)):Q(n,2n**BigInt(-e))}
  require(arrays.length===2&&arrays.every(a=>a.length===1604),"arrays");
  let checks=[];
  for(const k of [1,3,5,7,9,11,13]){
    const p=arrays.map(a=>a[k].map(dyad));require(p.every(a=>a[0][1]<=a[1][0]),"ordered endpoints");
    require(p[0][0][1]<=p[1][1][0]&&p[1][0][1]<=p[0][1][0],"overlap");
    const lo=min(p[0][0][0],p[1][0][0]),hi=max(p[0][1][1],p[1][1][1]);
    if(k===1)require(lo-E[1]-W[1]>Q(882668,10**6)[1]&&hi+E[1]+W[1]<Q(882669,10**6)[0],"fresh linear interval");
    else require(hi+E[1]<-Q(A[(k-3)/2],10n**12n)[1],"negative stored premise");
    checks.push(k)
  }
  function calc(g,p=Q(8183,10n**10n),mags=A,width=zero){
    const s=Q(159,50),ss=mul(s,s),r=div(ss,add(one,ss)),lam=div(add(one,ss),two);
    const L=arc(r),b=div(mul(two,atan(div(one,s))),pi),c0=mul(b,b),c=sub(add(div(mul(two,L),pi),mul(two,b)),one);
    require(c0[0]>0n&&c0[1]<c[0]&&c[1]<F,"C domain");
    const den=sub(one,mul(p,c0)),x=div(add(mul(sub(one,p),[Q(882668,10**6)[0],Q(882669,10**6)[1]]),mul(p,r)),den);
    let m=zero;
    for(let j=1;j<=6;j++){
      let B=zero;for(let k=0;k<j;k++){
        const a=div(Q((k%2?-1n:1n)*fac(2*j-1)*fac(j-1-k),2n**BigInt(k)*fac(k)*fac(2*j-1-2*k)),pow(lam,j-1-k));B=add(B,a);
      }
      const C=div(mul(ss,mul(B,B)),mul(mul(mul(pi,pi),mul(lam,lam)),Q(fac(2*j))));
      require(C[0]>=0n,"moment square");
      const Lj=mul(Q(fac(2*j),fac(j)**2n*4n**BigInt(j)*BigInt(2*j+1)),pow(r,2*j+1));
      const aa=mul(sub(one,p),Q(mags[j-1],10n**12n)),hh=mul(p,add(Lj,mul(x,C)));
      m=add(m,[min(aa[0],hh[0]),min(aa[1],hh[1])])
    }
    const J=add(mul(p,sub(sub(mul(two,r),L),mul(mul(two,x),sub(c,c0)))),mul(two,m));
    const numerator=sub(add(mul(sub(one,p),g),J),mul(mul(two,sub(one,p)),width));
    require(numerator[0]>0n,"positive numerator");
    const w=div(numerator,sub(one,mul(p,c))),K=div(pi,mul(two,w));
    return {w,K,m}
  }
  const f=calc(g0),h=calc(gFresh,Q(8183,10n**10n),A,W);
  require(f.K[1]<target[0]&&h.K[1]<target[0],"target");
  require(f.w[0]>Q(8826341959n,10n**10n)[1],"exact Gu denominator");
  const c4=Q(847012311,1024),tail=Q(13376,10n**10n);
  require(mul(c4,c4)[1]<mul(Q(14n*1604n**7n),mul(tail,tail))[0],"midpoint tail");
  require(calc(g0,zero).K[0]>target[1],"zero p control");
  require(calc(g0,Q(8183,10n**10n),[0n,0n,0n,0n,0n,0n]).K[0]>target[1],"no cancellation control");
  // A 1e-9 width charge is too large for the same frozen proof.
  require(calc(gFresh,Q(8183,10n**10n),A,Q(1,10n**9n)).K[0]>target[1],"width control");
  const fmt=n=>{let s=n.toString().padStart(46,"0");return s.slice(0,-45)+"."+s.slice(-45)};
  return {scale:F.toString(),actual_source_degrees_checked:checks,ordinary_six_premise:{W_lower:fmt(f.w[0]),K_upper:fmt(f.K[1])},reported_receipt_bridge:{W_lower:fmt(h.w[0]),K_upper:fmt(h.K[1])},negative_controls:3,warning:"Exact downstream arithmetic only. Fresh CPU and repaired FLINT reports are externally reported, not locally or natively executed."};
}

if (typeof process !== "undefined" && process.argv.length === 4) {
 const fs = await import("node:fs/promises");
 const crypto = await import("node:crypto");
 const hashes=["cc3c48376b87887d3dc40b27882af8cf54092ef0","451c5042befaf4e5eff96d778aa75af1d9beaa5b"];
 const a=[];
 for(let i=0;i<2;i++){const raw=await fs.readFile(process.argv[i+2]); const h=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");if(h!==hashes[i])throw Error("source blob mismatch");a.push(JSON.parse(raw).coefficients_hex);}
 console.log(JSON.stringify(verifySix(a),null,2));
}
