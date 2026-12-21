function check(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const f=(a,b=0n,d=1n)=>{a=BigInt(a);b=BigInt(b);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){a=-a;b=-b;d=-d}const g=gcd(gcd(a,b),d);return[a/g,b/g,d/g]};
const Z=f(0),I=f(1),t=f(-1,1,2),is0=x=>x[0]===0n&&x[1]===0n,add=(x,y)=>f(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]),neg=x=>f(-x[0],-x[1],x[2]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>f(x[0]*y[0]+5n*x[1]*y[1],x[0]*y[1]+x[1]*y[0],x[2]*y[2]),div=(x,y)=>mul(x,f(y[0]*y[2],-y[1]*y[2],y[0]*y[0]-5n*y[1]*y[1])),pow=(x,k)=>{let a=I;for(let j=0;j<k;j++)a=mul(a,x);return a},eq=(x,y)=>is0(sub(x,y)),nn=x=>{let[a,b]=x;if(a>=0n&&b>=0n)return true;if(a<=0n&&b<=0n)return a===0n&&b===0n;return a>=0n?a*a>=5n*b*b:5n*b*b>=a*a},ab=x=>nn(x)?x:neg(x);
const assert=(b,m)=>{if(!b)throw Error(m)}, choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}, sum=xs=>xs.reduce((a,b)=>a+b,0);
function* words(l){if(!l){yield [];return}for(const r of words(l-1)){yield[1,...r];yield[2,...r]}}
const stats={systems:0,rows:0,pivots:0,residuals:0,positive_row_sums:0,peak_bounds:0,monotonic_mass:0,no_activation_bounds:0,negative_controls:0};
function solve(mat,N){
 if(N===0)return[];
 const old=mat.map(x=>x.slice());
 for(let j=0;j<N;j++){
  let p=j;while(p<N&&is0(mat[p][j]))p++;assert(p<N,"singular");
  [mat[p],mat[j]]=[mat[j],mat[p]];
  const v=mat[j][j];for(let h=j;h<=N;h++)mat[j][h]=div(mat[j][h],v);
  for(let i=j+1;i<N;i++){const v=mat[i][j];if(!is0(v))for(let h=j;h<=N;h++)mat[i][h]=sub(mat[i][h],mul(v,mat[j][h]))}
  stats.pivots++;
 }
 const ans=Array(N).fill(Z);
 for(let i=N-1;i>=0;i--){let v=mat[i][N];for(let j=i+1;j<N;j++)v=sub(v,mul(mat[i][j],ans[j]));ans[i]=v}
 for(let i=0;i<N;i++){let v=Z;for(let j=0;j<N;j++)v=add(v,mul(old[i][j],ans[j]));assert(eq(v,old[i][N]),"residual");stats.residuals++}
 stats.systems++;stats.rows+=N;return ans;
}
const out=[];
for(const n of [3,5,7,9,11,13]){
 const k=(n-1)/2,a=Array(n+1).fill(Z),c=Array(n+1).fill(Z);
 for(let i=1;i<=n;i++)a[i]=f(2*n+i,0,4*n);for(let i=1;i<n;i++)c[i]=sub(I,a[i+1]);
 const tm=[I],g=j=>add(mul(t,pow(a[n],j)),mul(pow(t,2),pow(c[n-1],j)));
 function term(m){while(tm.length<=m){let r=tm.length,s=Z;for(let j=0;j<r;j++)s=add(s,mul(f(choose(r,j)*BigInt(n)**BigInt(r-j)),mul(g(j),tm[j])));tm.push(div(s,sub(I,g(r))))}return tm[m]}
 let den=Z;for(let j=0;j<n;j++)den=add(den,pow(t,j));const w1=div(pow(t,n-1),den);
 const Kfrom=(v,u)=>neg(mul(w1,add(mul(mul(t,c[1]),v),mul(c[2],u))));
 const key=(xs,w)=>xs.join(",")+"|"+w.join(","),act=xs=>xs.filter(i=>i<n).length;
 function peak(cap,sg){
  function* comps(s,r){if(!r){if(!s)yield[];return}for(let j=0;j<=Math.min(s,n-2);j++)for(const v of comps(s-j,r-1))yield[n-j,...v]}
  function expand(xs,w){
   const out=[];function put(ys,z,v){if(is0(v)||act(ys)>cap)return;assert(sum(ys.map(i=>n-i))===sum(z),"degree");out.push({ys,z,v})}
   function cross(pre,j,post,v){
    if(is0(v))return;if(!pre.length){put(post,[...w.slice(1),j],mul(v,pow(t,j)));return}
    let i=pre[pre.length-1],p=pre.slice(0,-1),go=(letter,y,coef)=>cross(p,letter,[y,...post],mul(v,coef));
    if(i===n)cross(p,j,post,mul(v,f(n)));
    if(j===1){
     go(1,i,a[i]);if(i>2)go(2,i-1,a[i-1]);
     if(i<n){put([...p,i+1,...post],w.slice(1),mul(v,mul(f(i),a[i+1])));put([...p,i+1,n,...post],w.slice(1),mul(v,mul(f(sg),mul(c[i],a[n]))))}
    }else{
     if(i<n)go(1,i+1,c[i]);go(2,i,c[i-1]);
     if(i+2<=n)put([...p,i+2,...post],w.slice(1),mul(v,mul(f(i),c[i+1])))
    }
   }
   cross(xs,w[0],[],I);return out;
  }
  const memo=new Map();
  function group(r,l){
   const tag=r+","+l;if(memo.has(tag))return memo.get(tag);
   if(!l){const m=new Map([[key(Array(r).fill(n),[]),term(r)]]);memo.set(tag,m);return m}
   const states=[];for(const w of words(l))for(const xs of comps(sum(w),r))if(act(xs)<=cap)states.push([xs,w]);
   const idx=new Map(states.map(([x,w],i)=>[key(x,w),i])),N=states.length,mat=[];
   for(let i=0;i<N;i++){
    const row=Array(N+1).fill(Z);row[i]=I;let lin=Z;
    for(const {ys,z,v} of expand(...states[i])){
     if(ys.length===r&&z.length===l){assert(nn(v),"preserve sign");const j=idx.get(key(ys,z));assert(j!==undefined,"missing same group");row[j]=sub(row[j],v);lin=add(lin,v)}
     else{assert(z.length<l||(z.length===l&&ys.length<r),"recursion");const p=group(ys.length,z.length).get(key(ys,z));assert(p!==undefined,"missing lower state");row[N]=add(row[N],mul(v,p))}
    }
    assert(nn(sub(f(3,0,4),lin)),"row bound");stats.positive_row_sums++;mat.push(row);
   }
   const ans=solve(mat,N),m=new Map(states.map(([x,w],i)=>[key(x,w),ans[i]]));memo.set(tag,m);return m;
  }
  return Kfrom(group(1,k).get(key([2],[...Array(k-1).fill(2),1])),group(1,k-1).get(key([3],Array(k-1).fill(2))));
 }
 // Independent terminal polynomial recurrence: omit every terminal v->u activation,
 // but retain exactly all signed consumptions, source and affine diagonal terms.
 function noact(sg){
  const memo=new Map();
  function group(l,r){
   const tag=l+","+r;if(memo.has(tag))return memo.get(tag);
   if(!l){const m=new Map([["",term(r+1)]]);memo.set(tag,m);return m}
   const states=[...words(l)].filter(w=>sum(w)<=n-2), idx=new Map(states.map((w,i)=>[w.join(","),i])),N=states.length,mat=[];
   for(let h=0;h<N;h++){
    const w=states[h],i=n-sum(w),j=w[0],tail=w.slice(1),slope=j===1?a[n]:c[n-1],row=Array(N+1).fill(Z);row[h]=I;let lin=Z;
    for(let s=0;s<=r;s++){
     const poly=mul(f(choose(r,s)*BigInt(n)**BigInt(r-s)),pow(slope,s));
     function preserve(letter,coord,coef){
      if(coord<2||coord>n||is0(coef))return;
      const z=[...tail,letter],tag=z.join(","),v=mul(poly,mul(coef,pow(t,letter)));
      assert(n-coord===sum(z),"preserve degree");
      if(s===r){const q=idx.get(tag);assert(q!==undefined,"missing preserve");row[q]=sub(row[q],v);lin=add(lin,v)}
      else{const p=group(l,s).get(tag);assert(p!==undefined,"missing lower poly");row[N]=add(row[N],mul(v,p))}
     }
     function consume(coord,coef,extra){
      if(coord<2||coord>n||is0(coef))return;assert(n-coord===sum(tail),"consume degree");
      const p=group(l-1,s+extra).get(tail.join(","));assert(p!==undefined,"missing consume");row[N]=add(row[N],mul(poly,mul(coef,p)));
     }
     if(j===1){preserve(1,i,a[i]);if(i>2)preserve(2,i-1,a[i-1]);consume(i+1,mul(f(i),a[i+1]),0);consume(i+1,mul(f(sg),mul(c[i],a[n])),1)}
     else{preserve(1,i+1,c[i]);preserve(2,i,c[i-1]);if(i+2<=n)consume(i+2,mul(f(i),c[i+1]),0)}
    }
    assert(nn(sub(f(3,0,4),lin)),"noact row bound");stats.positive_row_sums++;mat.push(row)
   }
   const ans=solve(mat,N),m=new Map(states.map((w,i)=>[w.join(","),ans[i]]));memo.set(tag,m);return m;
  }
  return Kfrom(group(k,0).get([...Array(k-1).fill(2),1].join(",")),group(k-1,0).get(Array(k-1).fill(2).join(",")));
 }
 const no=noact(-1),noMass=neg(noact(1));assert(nn(noMass)&&nn(sub(noMass,ab(no))),"noact triangle");
 assert(nn(sub(f(16n*BigInt(n)*(6n*BigInt(n))**BigInt(k)),ab(no))),"noact bound");stats.no_activation_bounds++;
 // A sign mutation changes the result at each tested n.
 assert(!eq(no,neg(noMass)),"unsigned mutation");stats.negative_controls++;
 const rec={n,k,no_activation:no.map(String),no_activation_mass:noMass.map(String),peak:[]};
 if(n<=9){
  let prev=Z;
  const caps=[...new Set([1,2,k+1])];
  for(const cap of caps){
   const K=peak(cap,-1),mass=neg(peak(cap,1));
   assert(nn(sub(mass,ab(K)))&&nn(mass),"peak triangle");
   assert(nn(sub(mass,prev)),"peak mass monotonic");stats.monotonic_mass++;prev=mass;
   assert(nn(sub(f(16n*BigInt(n)*(18n*BigInt(n)*BigInt(cap))**BigInt(k)),mass)),"peak bound");stats.peak_bounds++;
   assert(nn(sub(mass,noMass)),"peak includes no activation");
   rec.peak.push({cap,K:K.map(String),mass:mass.map(String)});
   if(n===3){assert(eq(K,f(-7797,-19167,136004))&&eq(K,no),"known n3");}
   if(n===5&&cap===k+1)assert(eq(K,f(18781896446882125095n,-24611117181575045205n,121978532783440094564n)),"known n5");
  }
 }
 out.push(rec);
}
return {stats,results:out};
}
console.log(JSON.stringify(check(),null,2));
