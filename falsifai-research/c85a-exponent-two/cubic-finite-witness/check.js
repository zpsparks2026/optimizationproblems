#!/usr/bin/env node
// Exact rational supplementary controls; no native/kernel claim.
function check(){
 const assert=(b,m)=>{if(!b)throw Error(m)};
 const abs=a=>a<0n?-a:a;
 const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a};
 const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);assert(b!==0n,"zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
 const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
 const mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]);
 const neg=x=>[-x[0],x[1]], zero=Q(0), one=Q(1);
 const mon=(w,c=one)=>new Map(c[0]?[[w,c]]:[]);
 const pa=(...ps)=>{let out=new Map;for(let p of ps)for(let [w,c] of p){let z=add(out.get(w)||zero,c);if(z[0])out.set(w,z);else out.delete(w)}return out};
 const ps=(p,c)=>new Map([...p].map(([w,a])=>[w,mul(a,c)]).filter(([w,a])=>a[0]));
 const pm=(p,q)=>{let out=new Map;for(let [w,a] of p)for(let [v,b] of q){let k=w+v,c=add(out.get(k)||zero,mul(a,b));if(c[0])out.set(k,c);else out.delete(k)}return out};
 const eq=(p,q)=>p.size===q.size&&[...p].every(([w,c])=>{let d=q.get(w);return d&&c[0]===d[0]&&c[1]===d[1]});
 const u=mon("u"),v=mon("v"),U=mon("U"),V=mon("V");
 const reduce=p=>{let out=mon("",zero);for(let [w,q] of p){let bad=false;while(/Uu|Vu/.test(w)){if(w.includes("Vu")){bad=true;break}w=w.replace("Uu","")}if(!bad)out=pa(out,mon(w,q))}return out};
 let recRows=0,stabilized=0,zeroResidual=0,degree=0,negative=0,scalar=0;
 for(let n of [3,4,5]){
  const J=6, a=Array.from({length:n+2},(_,i)=>Q(282n*BigInt(n)**3n+407n*BigInt(i)*BigInt(n)**2n+18n*BigInt(i)**2n*BigInt(n)+37n*BigInt(i)**3n,1000n*BigInt(n)**3n));
  const b=a.map(x=>add(one,neg(x))),c=a.map((_,i)=>i<n?b[i+1]:zero),lam=Q(25,352*n);
  const Z=()=>Array.from({length:n+2},()=>mon("",zero));
  const zp=(z,i)=>pa(ps(pm(z[i],V),neg(a[i])),ps(pm(z[i+1],U),neg(c[i])));
  const e=(z,i)=>pa(ps(pm(pm(v,z[i]),V),a[i]),ps(pm(pm(v,z[i+1]),U),c[i]),ps(pm(pm(u,z[i-1]),V),a[i-1]),ps(pm(pm(u,z[i]),U),b[i]));
  const s=Z();s[n]=mon("");
  const rr=[Z(),s];
  for(let j=2;j<=J;j++){
    let z=Z();
    for(let i=2;i<=n;i++){
      let terms=[e(rr[j-1],i)];
      if(i<n){
        terms.push(ps(zp(rr[j-1],i+1),mul(lam,Q(-i,n))));
        for(let k=1;k<j-1;k++){let l=j-1-k;terms.push(ps(pm(pm(zp(rr[k],i),u),zp(rr[l],n)),neg(lam)))}
      }
      let raw=pa(...terms);
      assert([...raw.keys()].every(w=>w.length<=2*(j-1)),"degree");degree++;
      z[i]=reduce(raw);recRows++;
    }
    rr.push(z);
  }
  const F=(old,wrong=false)=>{
    let out=Array.from({length:J+1},Z);out[1]=s;
    for(let j=2;j<=J;j++)for(let i=2;i<=n;i++){
      let terms=[e(old[j-1],i)];
      if(i<n){
        const x=Q(i,n);
        terms.push(ps(pm(old[j-1][i+1],V),mul(lam,mul(x,a[i+1]))));
        terms.push(ps(pm(old[j-1][i+2],U),mul(lam,mul(x,c[i+1]))));
        for(let k=1;k<j-1;k++){
          let l=j-1-k,p=old[k][i+1],q=old[l][n];
          terms.push(ps(pm(wrong?pm(q,p):pm(p,q),V),neg(mul(lam,mul(a[n],c[i])))));
        }
      }
      out[j][i]=reduce(pa(...terms));
    }
    return out;
  };
  let direct=Array.from({length:J+1},Z);
  for(let r=1;r<=J+1;r++){
   direct=F(direct);
   for(let j=1;j<=Math.min(r,J);j++)for(let i=2;i<=n;i++){assert(eq(direct[j][i],rr[j][i]),"coefficient stabilization");stabilized++}
  }
  const next=F(rr);
  for(let j=1;j<=J;j++)for(let i=2;i<=n;i++){assert(eq(next[j][i],rr[j][i]),"zero truncated defect");zeroResidual++}
  if(n>=4){let synthetic=Array.from({length:J+1},Z);synthetic[1][3]=u;synthetic[1][n]=v;assert(!eq(F(synthetic)[3][2],F(synthetic,true)[3][2]),"reversed product negative");negative++}
 }
 for(let n of [100000n,100001n,131071n,131072n,200003n,999983n,10000000n]){
  let B=200000n*n,L=0n,t=1n;while(t<B){t*=2n;L++}
  assert(t>=B&&t/2n<B,"ceil log2");
  let J=B*(2n*n+24n+L);
  assert(J>B*(2n*n+24n),"degree budget");
  assert(2n*J+2n*n<900000n*n*n,"explicit degree coarse cap");
  assert(5n<=2n*16n&&100000n<=2n**17n,"tail constants");scalar+=4;
 }
 const modpow=(a,k)=>{let r=1;for(let i=0;i<k;i++)r=r*a%97;return r};
 let fourier=0;for(let N of [4,8,16,32]){let z=modpow(5,96/N);assert(modpow(z,N)===1&&modpow(z,N/2)!==1,"primitive root");for(let j=0;j<N;j++)for(let k=0;k<N;k++){let sum=0;for(let l=0;l<N;l++)sum=(sum+modpow(z,((j-k+N)%N)*l))%97;assert(sum===(j===k?N:0),"DFT orthogonality");fourier++}}
 return {recurrence_rows:recRows,degree_checks:degree,stabilization_checks:stabilized,zero_defect_coefficients:zeroResidual,reversed_product_negative_controls:negative,tail_integer_controls:scalar,finite_field_DFT_orthogonality_controls:fourier,scope:"exact local rational formal-word and integer arithmetic; finite field control not complex norm proof; not native/kernel execution"};
}
console.log(JSON.stringify(check(),null,2));
