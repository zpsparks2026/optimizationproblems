function checker(ns=[3,4]){
 const abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 function Q(a,b=0n,d=1n){a=BigInt(a);b=BigInt(b);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){a=-a;b=-b;d=-d}let g=gcd(gcd(a,b),d);return [a/g,b/g,d/g]}
 const z=Q(0),o=Q(1),t=Q(-1,1,2),eq=(a,b)=>a.every((x,i)=>x===b[i]),is0=a=>eq(a,z),add=(a,b)=>Q(a[0]*b[2]+b[0]*a[2],a[1]*b[2]+b[1]*a[2],a[2]*b[2]),neg=a=>Q(-a[0],-a[1],a[2]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0]+5n*a[1]*b[1],a[0]*b[1]+a[1]*b[0],a[2]*b[2]),inv=a=>Q(a[0]*a[2],-a[1]*a[2],a[0]*a[0]-5n*a[1]*a[1]),div=(a,b)=>mul(a,inv(b)),pow=(a,k)=>{if(k<0)return pow(inv(a),-k);let r=o;while(k-- >0)r=mul(r,a);return r},sum=xs=>xs.reduce(add,z),prod=xs=>xs.reduce(mul,o),nonneg=a=>{let [x,y]=a;if(x>=0n&&y>=0n)return true;if(x<0n&&y<0n)return false;return x>=0n?x*x>=5n*y*y:5n*y*y>=x*x},str=a=>a.map(String),num=a=> (Number(a[0])/Number(a[2]))+Math.sqrt(5)*(Number(a[1])/Number(a[2]));
 const assert=(v,m)=>{if(!v)throw Error(m)};
 function run(n){
  const a=i=>Q(2*n+i,0,4*n),c=i=>i===n?z:sub(o,a(i+1)),x=i=>"x"+i, ix=s=>Number(s.slice(1)),pos=s=>s==="v"||s==="u",adj=s=>s==="V"||s==="U",isx=s=>s[0]==="x",letter=j=>j===1?"v":"u",deg=s=>pos(s)?(s==="v"?1:2):adj(s)?(s==="V"?-1:-2):ix(s)-n,grade=w=>w.reduce((r,s)=>r+deg(s),0);
  const key=(xs,w)=>JSON.stringify([xs,w]), memo=new Map(),tm=new Map([[0,o]]), stats={systems:0,rows:0,pivots:0,rowBounds:0,adjointReductions:0,rotations:0,normalReductions:0,rotationChecks:0,negativeControls:0,strictSignChecks:0};
  function choose(m,j){let r=1n;for(let i=1;i<=j;i++)r=r*BigInt(m-i+1)/BigInt(i);return Q(r)}
  function terminal(m){if(tm.has(m))return tm.get(m);const g=j=>add(mul(t,pow(a(n),j)),mul(pow(t,2),pow(c(n-1),j)));let r=div(sum(Array.from({length:m},(_,j)=>prod([choose(m,j),pow(Q(n),m-j),g(j),terminal(j)]))),sub(o,g(m)));tm.set(m,r);return r}
  function rules(i,j){let out=[];const addRule=(co,w)=>{if(!is0(co)){assert(grade([x(i),letter(j)])===grade(w),"row grade");out.push([co,w])}};
   if(i===n)addRule(Q(n),[letter(j)]);
   if(j===1){addRule(a(i),["v",x(i)]);if(i>2)addRule(a(i-1),["u",x(i-1)]);if(i<n){addRule(mul(Q(i),a(i+1)),[x(i+1)]);addRule(neg(mul(c(i),a(n))),[x(i+1),x(n)])}}
   else{if(i<n)addRule(c(i),["v",x(i+1)]);addRule(c(i-1),["u",x(i)]);if(i+2<=n)addRule(mul(Q(i),c(i+1)),[x(i+2)])}
   return out
  }
  function expand(xs,w){let out=new Map();function emit(ys,ws,co){assert(ys.reduce((r,i)=>r+n-i,0)===ws.reduce((r,j)=>r+j,0),"neutral");let k=key(ys,ws);out.set(k,add(out.get(k)||z,co))}
   function cross(pre,j,post,co){if(!pre.length){emit(post,w.slice(1).concat(j),mul(co,pow(t,j)));return}
    let i=pre[pre.length-1],p=pre.slice(0,-1);
    for(let [f,r] of rules(i,j)){let cf=mul(co,f);if(pos(r[0]))cross(p,deg(r[0]),r.slice(1).map(ix).concat(post),cf);else emit(p.concat(r.map(ix),post),w.slice(1),cf)}
   }cross(xs,w[0],[],o);return out
  }
  function* comps(total,m){if(!m){if(!total)yield [];return}for(let j=0;j<=Math.min(total,n-2);j++)for(let r of comps(total-j,m-1))yield [n-j,...r]}
  function* words(l){if(!l){yield [];return}for(let w of words(l-1)){yield [1,...w];yield [2,...w]}}
  function group(m,l){let g=m+","+l;if(memo.has(g))return memo.get(g);if(!l){let ret=new Map([[key(Array(m).fill(n),[]),terminal(m)]]);memo.set(g,ret);return ret}
    let states=[];for(let w of words(l))for(let xs of comps(w.reduce((r,j)=>r+j,0),m))states.push([xs,w]);
    let ids=new Map(states.map((s,i)=>[key(...s),i])),N=states.length;let aug=states.map(([xs,w],i)=>{let row=Array(N+1).fill(z);row[i]=o;let bound=z;for(let [k,co] of expand(xs,w)){if(is0(co))continue;let [ys,ws]=JSON.parse(k);if(ys.length===m&&ws.length===l){assert(nonneg(co),"positive linear");bound=add(bound,co);let j=ids.get(k);row[j]=sub(row[j],co)}else{assert(ws.length<l||(ws.length===l&&ys.length<m),"well-founded");row[N]=add(row[N],mul(co,group(ys.length,ws.length).get(k)))}}assert(nonneg(sub(Q(3,0,4),bound)),"row bound");stats.rowBounds++;return row});
    let old=aug.map(r=>r.slice());for(let j=0;j<N;j++){let p=j;while(p<N&&is0(aug[p][j]))p++;assert(p<N,"pivot");stats.pivots++;[aug[j],aug[p]]=[aug[p],aug[j]];let d=aug[j][j];aug[j]=aug[j].map(v=>div(v,d));for(let i=j+1;i<N;i++){let c=aug[i][j];if(!is0(c))aug[i]=aug[i].map((v,k)=>sub(v,mul(c,aug[j][k])))}}
    let ans=Array(N).fill(z);for(let i=N-1;i>=0;i--)ans[i]=sub(aug[i][N],sum(aug[i].slice(i+1,N).map((v,k)=>mul(v,ans[i+1+k]))));for(let i=0;i<N;i++)assert(eq(sum(old[i].slice(0,N).map((v,j)=>mul(v,ans[j]))),old[i][N]),"exact equation");stats.systems++;stats.rows+=N;let ret=new Map(states.map((s,i)=>[key(...s),ans[i]]));memo.set(g,ret);return ret
  }
  const wm=new Map();
  function moment(w){
    if(grade(w)!==0)return z;let k=w.join(",");if(wm.has(k))return wm.get(k);let value;
    if(w.some(adj)){
      assert(w.some(pos),"neutral adjoint needs positive");
      let i=w.findIndex((s,i)=>{if(!adj(s))return false;let j=(i+1)%w.length;while(isx(w[j]))j=(j+1)%w.length;return pos(w[j])});
      assert(i>=0,"adjacent cyclic pair");let prefix=w.slice(0,i),r=w.slice(i).concat(prefix);let j=1;while(isx(r[j]))j++;
      const walk=(pre,l,post,co)=>{if(!pre.length){stats.adjointReductions++;return r[0].toLowerCase()===l?mul(co,moment(post.concat(r.slice(j+1)))):z}
       let h=ix(pre.at(-1));return sum(rules(h,deg(l)).map(([f,b])=>{let cf=mul(co,f);return pos(b[0])?walk(pre.slice(0,-1),b[0],b.slice(1).concat(post),cf):mul(cf,moment([r[0],...pre.slice(0,-1),...b,...post,...r.slice(j+1)]))}))};
      value=mul(pow(t,grade(prefix)),walk(r.slice(1,j),r[j],[],o));stats.rotations++;
    }else{
      let i=w.findIndex(pos);if(i<0)value=terminal(w.length);
      else if(w.slice(i).every(pos))value=group(i,w.length-i).get(key(w.slice(0,i).map(ix),w.slice(i).map(deg)));
      else if(i===0){let j=0;while(j<w.length&&pos(w[j]))j++;value=mul(pow(t,grade(w.slice(0,j))),moment(w.slice(j).concat(w.slice(0,j))));stats.rotations++}
      else {
       const walk=(pre,l,post,co)=>{if(!pre.length)return mul(mul(co,pow(t,deg(l))),moment(post.concat(w.slice(i+1),l)));
        let h=ix(pre.at(-1));return sum(rules(h,deg(l)).map(([f,b])=>{let cf=mul(co,f);return pos(b[0])?walk(pre.slice(0,-1),b[0],b.slice(1).concat(post),cf):mul(cf,moment(pre.slice(0,-1).concat(b,post,w.slice(i+1))))}))};
       value=walk(w.slice(0,i),w[i],[],o);stats.normalReductions++;
      }
    }
    assert(value!==undefined,"missing state "+k);wm.set(k,value);return value;
  }
  const r=[[neg(c(1)),["v",x(2),"U"]],[neg(c(2)),[x(3),"U"]],[neg(a(2)),[x(2),"V"]],[mul(c(1),a(n)),[x(2),x(n),"V"]]];
  const W=div(pow(t,n-1),sum(Array.from({length:n},(_,j)=>pow(t,j)))), u=k=>Array(k).fill("u");
  const T=p=>mul(W,sum(r.flatMap(([a,A])=>r.map(([b,B])=>prod([a,b,moment(A.concat(u(p),B,u(n-1-p)))])))));
  let vals=Array.from({length:n},(_,p)=>T(p));
  for(let p=0;p<n;p++){assert(eq(vals[p],mul(pow(t,2*p-(n-1)),vals[n-1-p])),"T rotation");stats.rotationChecks++;if(n===3||n===4){assert(!is0(vals[p])&&nonneg(n===3?vals[p]:neg(vals[p])),"strict sign");stats.strictSignChecks++}}
  let k=(n-1)/2;
  if(Number.isInteger(k)){let K=mul(W,sum(r.map(([co,w])=>mul(co,moment(w.concat(u(k)))))));let baseline=n===3?Q(-7797,-19167,136004):Q(0);if(n===3)assert(eq(K,baseline),"prior K replay")}
  assert(eq(moment(["U","v"]),z),"nonneutral");
  assert(eq(moment(["U","u"]),o),"Cuntz");
  assert(eq(moment(["u","U"]),pow(t,2)),"KMS");
  assert(!eq(moment(["u","U"]),pow(t,-2)),"wrong KMS control");stats.negativeControls++;
  if(n>1&& !is0(vals[0])){assert(!eq(vals[0],mul(pow(t,n-1),vals[n-1])),"wrong two-defect rotation");stats.negativeControls++}
  return {n,T:vals.map(str),approx:vals.map(num),stats}
 }
 return ns.map(run)
}
console.log(JSON.stringify(checker([3,4]),null,2));
