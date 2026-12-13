function verify(x,maxNodes=20000,prior=null){
 const S=10n**26n,abs=x=>x<0n?-x:x,fd=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},cd=(a,b)=>-fd(-a,b),min=a=>a.reduce((a,b)=>a<b?a:b),max=a=>a.reduce((a,b)=>a>b?a:b),gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},parse=s=>F(...String(s).split("/")),fa=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),fm=(a,b)=>F(a[0]*b[0],a[1]*b[1]),fn=a=>[-a[0],a[1]],fs=(a,b)=>fa(a,fn(b)),fq=(a,b)=>F(a[0]*b[1],a[1]*b[0]),I=a=>[fd(a[0]*S,a[1]),cd(a[0]*S,a[1])],i=n=>I(F(n)),A=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>[-a[1],-a[0]],B=(a,b)=>A(a,N(b)),M=(a,b)=>{let p=a.flatMap(v=>b.map(w=>v*w));return[fd(min(p),S),cd(max(p),S)]},Q=(a,b)=>{if(b[0]<=0n)throw Error("idiv");let p=a.flatMap(v=>b.map(w=>[v*S,w]));return[min(p.map(([v,w])=>fd(v,w))),max(p.map(([v,w])=>cd(v,w)))]},root=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)/2n;if(b>=a)return a;a=b}},R=a=>[root(max([0n,a[0]])*S),root(a[1]*S)+1n],atan=a=>{if(a[0]<0n||a[1]>=S)throw Error("atan range");let v=a,z=M(a,a),sum=i(0);for(let j=0;j<=80;j++){let t=[fd(v[0],BigInt(2*j+1)),cd(v[1],BigInt(2*j+1))];if(j===80)return[sum[0],A(sum,t)[1]];sum=j%2?B(sum,t):A(sum,t);v=M(v,z)}},pi=B(M(i(16),atan(I(F(1,5)))),M(i(4),atan(I(F(1,239))))),r2=I(F(3,2)),theta=I(parse(x.theta)),sq=a=>M(a,a);
 const dmax=parse(x.dmax),umax=fs(F(1),fq(F(2),fm(dmax,dmax))),dm=fs(dmax,F(2)),uw=fa(umax,F(1)),r=x.r,D=x.D,n=r+1,m=D+1,zero=F(0),one=F(1);
 const comb=(n,k)=>{let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b},padd=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,j)=>fa(a[j]??zero,b[j]??zero)),ps=(a,c)=>a.map(v=>fm(v,c)),pm=(a,b)=>{let p=Array.from({length:a.length+b.length-1},()=>zero);for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)p[j+k]=fa(p[j+k],fm(a[j],b[k]));return p},series=(lin,d,cheb)=>{let p=[[one]];if(d)p.push(cheb?lin:ps(lin,F(2)));while(p.length<=d)p.push(padd(ps(pm(lin,p.at(-1)),F(2)),ps(p.at(-2),F(-1))));return p.map((a,j)=>cheb?a:ps(a,F(1,j+1)))},bern=(p,d)=>Array.from({length:d+1},(_,j)=>{let z=zero;for(let k=0;k<=j&&k<p.length;k++)z=fa(z,fm(p[k],F(comb(j,k),comb(d,k))));return z});
 let T=series([F(-1),F(2)],r,true).map(p=>bern(p,r)),G=series([F(-1),uw],D,false).map(p=>bern(p,D)),AA=x.A.map(v=>v.map(w=>w.map(parse))),idx=(a,b,c)=>(a*n+b)*m+c,init=Array(n*n*m).fill(0n);
 // Exact root coefficients, then directed ceiling. Contract radial matrices first.
 for(let a=0;a<n;a++)for(let b=0;b<n;b++){
   let v=AA.map(H=>{let q=zero;for(let j=0;j<n;j++)for(let k=0;k<n;k++)q=fa(q,fm(H[j][k],fm(T[j][a],T[k][b])));return q});
   for(let c=0;c<m;c++){let q=zero;for(let k=0;k<m;k++)q=fa(q,fm(v[k],G[k][c]));init[idx(a,b,c)]=I(q)[1]}
 }
 function split(v,ax){let deg=ax===2?D:r,L=Array(v.length),H=Array(v.length),others=ax===2?[n,n]:[n,m];for(let a=0;a<others[0];a++)for(let b=0;b<others[1];b++){let f=t=>ax===0?idx(t,a,b):ax===1?idx(a,t,b):idx(a,b,t),w=Array.from({length:deg+1},(_,j)=>v[f(j)]);L[f(0)]=w[0];H[f(deg)]=w[deg];for(let j=1;j<=deg;j++){w=w.slice(1).map((q,k)=>cd(q+w[k],2n));L[f(j)]=w[0];H[f(deg-j)]=w.at(-1)}}return[L,H]}
 const coord=(ax,j,lev)=>{let t=F(j,1n<<BigInt(lev));return ax===2?fa(F(-1),fm(uw,t)):fa(F(2),fm(dm,t))};
 const tau=(d,e)=>fq(fs(fa(fm(d,d),fm(e,e)),F(4)),fm(F(2),fm(d,e))),less=(a,b)=>a[0]*b[1]<b[0]*a[1];
 function lens(d,e,u){let h=Q(d,i(2)),k=Q(e,i(2));if(u[1]<=S/3n||sq(h)[0]>=r2[1]||sq(k)[0]>=r2[1])return 0n;
 let aa=B(r2,sq(h)),bb=B(r2,sq(k));if(aa[0]<=0n||bb[0]<=0n)return 0n;
 let s=R(B(i(1),sq(u))),q=Q(B(k,M(u,h)),s),z=Q(B(h,M(u,k)),s),a=R(aa),b=R(bb);if(q[0]<0n||z[0]<0n||q[1]>=a[0]||z[1]>=b[0])return 0n;
 let fun=(h,t)=>B(A(M(sq(r2),atan(t)),M(sq(sq(h)),A(t,Q(M(sq(t),t),i(3))))),M(M(i(2),M(r2,sq(h))),t));
 let v=M(Q(pi,i(4)),A(B(fun(h,Q(a,h)),fun(h,Q(q,h))),B(fun(k,Q(b,k)),fun(k,Q(z,k)))));return max([0n,M(theta,v)[0]])}
 // lower bound on derivative magnitudes across entire box, valid by cap formula and interval arithmetic.
 function gradients(d,e,u){let h=Q(d,i(2)),k=Q(e,i(2)),a2=B(r2,sq(h)),b2=B(r2,sq(k));if(a2[0]<=0n||b2[0]<=0n||u[0]<=0n)return[0n,0n,0n];let s=R(B(i(1),sq(u)));if(s[0]<=0n)return[0n,0n,0n];let a=R(a2),b=R(b2),q=Q(B(k,M(u,h)),s),z=Q(B(h,M(u,k)),s); if(h[0]>M(u,k)[1]&&k[0]>M(u,h)[1]){let U=[u[0],u[0]],sl=R(B(i(1),sq(U))),H=[h[1],h[1]],K=[k[1],k[1]],hl=[h[0],h[0]],kl=[k[0],k[0]];q[1]=min([q[1],Q(B(K,M(U,hl)),sl)[1]]);z[1]=min([z[1],Q(B(H,M(U,kl)),sl)[1]])}
 let cap=(a,q)=>{let al=a[0],qh=q[1];if(qh>=al||qh<0n)return 0n;let t=al-qh;return fd(t*t*(2n*al+qh),6n*S*S)};
 let v=B(b2,sq(z));if(h[0]>M(u,k)[1]&&k[0]>M(u,h)[1]){let U=[u[0],u[0]],H=[h[1],h[1]],K=[k[1],k[1]],w=B(r2,Q(B(A(sq(H),sq(K)),M(i(2),M(U,M(H,K)))),B(i(1),sq(U))));v[0]=max([v[0],w[0]])}let cu=v[0]>0n&&z[0]>=0n?fd(v[0]*v[0],4n*s[1]):0n;return[cap(a,q),cap(b,z),cu].map(v=>M(M(theta,pi),[v,v])[0])}
 let stack=[{j:[0n,0n,0n],l:[0,0,0],v:init}],visited=0,closed=0,dropped=0,grad=0,guardClosed=0,lensClosed=0,zeroClosed=0,maxDepth=0,minMargin=null,fail=null,cache=new Map();
 if(prior){stack=prior.frontier.map(z=>{let j=z.j.map(BigInt),l=z.l,k=[0,0,0],v=init;while(k.some((q,a)=>q<l[a])){let w=k.map((n,a)=>(a===2?1.25:1)*2**(-n)),ax=w.indexOf(Math.max(...w));if(k[ax]>=l[ax])throw Error('frontier path mismatch');let bit=Number((j[ax]>>BigInt(l[ax]-1-k[ax]))&1n);v=split(v,ax)[bit];k[ax]++}return{j,l,v}});visited=prior.visited;closed=prior.closed;dropped=prior.dropped;zeroClosed=prior.zeroClosed;lensClosed=prior.lensClosed;grad=prior.gradClosed;guardClosed=prior.guardClosed??0;maxDepth=prior.maxDepth;minMargin=BigInt(prior.minMargin);if(visited!==2*(closed+dropped)+stack.length-1)throw Error('frontier accounting')}
 let limit=visited+maxNodes;while(stack.length&&visited<limit){let {j,l,v}=stack.pop();visited++;let depth=l.reduce((a,b)=>a+b);maxDepth=Math.max(maxDepth,depth);let lo=j.map((q,k)=>coord(k,q,l[k])),hi=j.map((q,k)=>coord(k,q+1n,l[k]));if(less(hi[1],lo[0])||less(tau(hi[0],hi[1]),lo[2])){dropped++;continue}
 let vtest=v,hiU=hi[2],capU=tau(hi[0],hi[1]);if(less(capU,hiU)){let lam=fq(fs(capU,lo[2]),fs(hiU,lo[2]));let [a,b]=lam;vtest=Array(v.length);for(let i=0;i<n;i++)for(let j=0;j<n;j++){let w=Array.from({length:m},(_,k)=>v[idx(i,j,k)]);vtest[idx(i,j,0)]=w[0];for(let k=1;k<m;k++){w=w.slice(1).map((q,k)=>cd((b-a)*w[k]+a*q,b));vtest[idx(i,j,k)]=w[0]}}hiU=capU}let ub=max(vtest);if(ub<=0n){closed++;zeroClosed++;let margin=-ub;if(minMargin===null||margin<minMargin)minMargin=margin;continue}
 let dl=I(lo[0]),dh=I(hi[0]),el=I(lo[1]),eh=I(hi[1]),ul=I(lo[2]),uh=I(hiU);let rhs=0n;
 if(ul[0]>S/3n){let key=[dh[1],eh[1],ul[0]].join(",");if(!cache.has(key))cache.set(key,lens(dh,eh,ul));rhs=cache.get(key)}
 if(ub<=rhs){closed++;lensClosed++;let margin=rhs-ub;if(minMargin===null||margin<minMargin)minMargin=margin;continue}
 let residual=vtest; if(rhs>0n){let g=gradients([dl[0],dh[1]],[el[0],eh[1]],[ul[0],uh[1]]),width=[dh[0]-dl[1],eh[0]-el[1],uh[0]-ul[1]],c=g.map((q,k)=>fd(q*width[k],S));let adj=null;residual=Array(v.length);
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let t=0;t<m;t++){let debit=fd(c[0]*BigInt(r-a)+c[1]*BigInt(r-b),BigInt(r))+fd(c[2]*BigInt(t),BigInt(D)),z=vtest[idx(a,b,t)]-debit;residual[idx(a,b,t)]=z;if(adj===null||z>adj)adj=z}
 if(adj<=rhs){closed++;grad++;let margin=rhs-adj;if(minMargin===null||margin<minMargin)minMargin=margin;continue}}
 // Exact polynomial packing guard, added with a nonnegative multiplier only.
 if(r>=2&&D>=1&&less(tau(lo[0],lo[1]),hiU)&&less(lo[2],hiU)){
 let dmid=Q(A(dl,dh),i(2)),emid=Q(A(el,eh),i(2)),du=B(uh,ul),slope=residual[idx(Math.floor(r/2),Math.floor(r/2),D)]-residual[idx(Math.floor(r/2),Math.floor(r/2),0)];
 if(slope>0n&&du[0]>0n){let lam=Q([slope,slope],M(M(i(2),dmid),M(emid,du)))[0]; if(lam>0n){
 let dlx=lo[0],elx=lo[1],dw=fs(hi[0],lo[0]),ew=fs(hi[1],lo[1]),uwx=fs(hiU,lo[2]);
 let lin=(a,w,j,n)=>fa(a,fm(w,F(j,n))),sqr=(a,w,j,n)=>fa(fa(fm(a,a),fm(fm(F(2),fm(a,w)),F(j,n))),fm(fm(w,w),F(j*(j-1),n*(n-1))));
 let ds=Array.from({length:n},(_,j)=>I(lin(dlx,dw,j,r))),es=Array.from({length:n},(_,j)=>I(lin(elx,ew,j,r))),d2s=Array.from({length:n},(_,j)=>I(sqr(dlx,dw,j,r))),e2s=Array.from({length:n},(_,j)=>I(sqr(elx,ew,j,r))),us=Array.from({length:m},(_,j)=>I(lin(lo[2],uwx,j,D)));
 let top=null;for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let t=0;t<m;t++){let gg=B(B(A(d2s[a],e2s[b]),i(4)),M(i(2),M(M(ds[a],es[b]),us[t]))),z=residual[idx(a,b,t)]+cd(lam*gg[1],S);if(top===null||z>top)top=z}
 if(top<=rhs){closed++;guardClosed++;let margin=rhs-top;if(minMargin===null||margin<minMargin)minMargin=margin;continue}
 }}}
 if(depth>=65){fail={j:j.map(String),l,ub:String(ub),rhs:String(rhs)};stack.push({j,l,v});break}
 let weights=l.map((k,a)=>(a===2?1.25:1)*2**(-k)),ax=weights.indexOf(Math.max(...weights)),[L,H]=split(v,ax),jj=j.slice(),kk=j.slice(),ll=l.slice();ll[ax]++;jj[ax]*=2n;kk[ax]=jj[ax]+1n;stack.push({j:kk,l:ll,v:H},{j:jj,l:ll,v:L})
 }
 return {name:x.name,scale:String(S),visited,closed,dropped,zeroClosed,lensClosed,gradClosed:grad,guardClosed,maxDepth,remaining:stack.length,pass:!stack.length&&!fail&&visited===2*(closed+dropped)-1,minMargin:String(minMargin),failure:fail,cache:cache.size,frontier:stack.map(x=>({j:x.j.map(String),l:x.l}))}
}
const fs=require('fs'); console.log(JSON.stringify(verify(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),Number(process.argv[3]||20000),process.argv[4]?JSON.parse(fs.readFileSync(process.argv[4],'utf8')):null),null,2));
