function replayR3(g,profiles,indices){
 const Q=10n**65n, Z=[0n,0n], ONE=[Q,Q], TWO=[2n*Q,2n*Q];
 const floor=(a,b)=>{if(b<=0n)throw Error("bad denominator");let v=a/b;return a<0n&&a%b!==0n?v-1n:v};
 const ceil=(a,b)=>-floor(-a,b);
 const rat=(a,b=1n)=>[floor(a*Q,b),ceil(a*Q,b)];
 function parse(s){s=String(s);if(s.includes("/")){const [a,b]=s.split("/").map(BigInt);return rat(a,b)}const m=s.match(/^(-?)(\d*)(?:\.(\d*))?(?:e([+-]?\d+))?$/i);if(!m)throw Error("parse "+s);let n=BigInt((m[2]||"0")+(m[3]||""))*(m[1]?-1n:1n), k=(m[3]||"").length-Number(m[4]||0);return k>=0?rat(n,10n**BigInt(k)):rat(n*10n**BigInt(-k))}
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let p=a[0]*b[0],q=a[0]*b[1],r=a[1]*b[0],s=a[1]*b[1],lo=p<q?p:q,hi=p>q?p:q; if(r<lo)lo=r;if(s<lo)lo=s;if(r>hi)hi=r;if(s>hi)hi=s;return[floor(lo,Q),ceil(hi,Q)]};
 const int=(a,n)=>n>=0n?[a[0]*n,a[1]*n]:[a[1]*n,a[0]*n],divi=(a,n)=>[floor(a[0],n),ceil(a[1],n)];
 const inv=a=>{if(a[0]<=0n)throw Error("nonpositive inverse");return[floor(Q*Q,a[1]),ceil(Q*Q,a[0])]},div=(a,b)=>mul(a,inv(b));
 const sq=a=>{let p=a[0]*a[0],r=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:floor(p<r?p:r,Q),ceil(p>r?p:r,Q)]};
 const show=a=>a.map(x=>x.toString()), num=a=>Number(a[0]+a[1])/(2*Number(Q));
 function sqrtint(x){if(x<0n)throw Error("negative sqrt");if(!x)return 0n;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let b=(a+x/a)/2n;if(b>=a)return a;a=b}}
 const sqrt=a=>[sqrtint(a[0]*Q),sqrtint(a[1]*Q)+1n];
 function atan(q){let s=Z;for(let j=0;j<60;j++)s=add(s,rat(j%2?-1n:1n,BigInt(2*j+1)*q**BigInt(2*j+1)));return [s[0],s[1]+rat(1n,121n*q**121n)[1]]}
 const pi=sub(int(atan(5n),16n),int(atan(239n),4n)), nu=divi(sqrt(pi),2n), irt=inv(sqrt(TWO));
 const pool={radial_step:g.step,theta_cells:g.nt};
 const step=parse(pool.radial_step),nt=Number(pool.theta_cells),nr=Math.round(8/num(step)),rad=[];
 function tails(i){let r=int(step,BigInt(i)),u=sq(r),N=4*(Math.floor(num(u))+1)+80;N+=N%2;let term=ONE,e=ONE,et=r,es=r;
  for(let j=1;j<=N;j++){term=divi(neg(mul(term,u)),BigInt(j));e=add(e,term);et=divi(neg(mul(et,u)),BigInt(j));es=add(es,divi(et,BigInt(2*j+1)))}
  let next=divi(neg(mul(term,u)),BigInt(N+1)),en=[e[0]+next[0],e[1]];
  if(en[0]<0n)en[0]=0n;
  let n2=divi(neg(mul(et,u)),BigInt((N+1)*(2*N+3))),it=sub(nu,[es[0]+n2[0],es[1]]);if(it[0]<0n)it[0]=0n;
  const out=[en,add(mul(r,en),it)];let pow=r;
  for(let k=2;k<=6;k++){pow=mul(pow,r);out.push(add(mul(pow,en),divi(int(out[k-2],BigInt(k)),2n)))}
  return out;
 }
 let prev=tails(0);for(let i=1;i<=nr;i++){let now=tails(i);rad.push(prev.map((x,k)=>{let y=sub(x,now[k]);if(y[1]<0n)throw Error("negative radial interval");return[y[0]<0n?0n:y[0],y[1]]}));prev=now}rad.push(prev);
 // Cosine argument is pi * numerator / nt; exact modular symmetry.
 const trigCache=new Map();
 function cosine(n){n=((n%(2*nt))+2*nt)%(2*nt);if(n>nt)n=2*nt-n;let sign=1;if(n>nt/2){n=nt-n;sign=-1}if(n===0)return sign===1?ONE:neg(ONE);if(n===nt/2)return Z;if(!trigCache.has(n)){let x=mul(pi,rat(BigInt(n),BigInt(nt))),u=sq(x),t=ONE,s=ONE;for(let j=1;j<=40;j++){t=divi(neg(mul(t,u)),BigInt((2*j-1)*2*j));s=add(s,t)}let next=divi(neg(mul(t,u)),81n*82n);trigCache.set(n,[s[0]+next[0],s[1]])}const v=trigCache.get(n);return sign===1?v:neg(v)}
 const sine=n=>cosine(nt/2-n);
 const ang=Array.from({length:nt},(_,j)=>{let a=[rat(1n,BigInt(nt)),Z];for(let m=1;m<=4;m++){let den=int(pi,BigInt(2*m));a.push(div(sub(sine(2*m*(j+1)),sine(2*m*j)),den),div(sub(cosine(2*m*j),cosine(2*m*(j+1))),den))}return a});
 function sum(arr){return arr.reduce(add,Z)}
 const contains=(a,b)=>a[0]<=b[0]&&a[1]>=b[1];
 const targets=[ONE,nu,ONE,int(nu,3n),TWO,divi(int(nu,15n),4n),int(ONE,6n)]; targets[1]=nu;targets[3]=divi(int(nu,3n),2n);
 // E R = sqrt(pi)/2 = nu; E R^3 = 3 sqrt(pi)/4 = 3 nu/2.
 for(let k=0;k<7;k++)if(!contains(sum(rad.map(x=>x[k])),targets[k]))throw Error("radial normalization "+k);
 for(let k=0;k<10;k++)if(!contains(sum(ang.map(x=>x[k])),k===0?ONE:Z))throw Error("angular normalization "+k);
 const B=[[[0,0,ONE,Z]],[[2,0,ONE,Z],[0,0,neg(ONE),Z]],[[2,2,irt,Z]],[[0,0,Z,ONE]],[[2,0,Z,ONE],[0,0,Z,neg(ONE)]],[[2,2,Z,neg(irt)]],[[1,1,ONE,Z]],[[3,1,irt,Z],[1,1,int(irt,-2n),Z]],[[1,1,Z,ONE]],[[3,1,Z,irt],[1,1,Z,int(irt,-2n)]],[[1,-1,ONE,Z]],[[1,-1,Z,ONE]]];
 function inner(a,b,M){let s=Z;for(const [k,m,x,y] of a)for(const [l,n,v,w] of b){const r=add(mul(x,v),mul(y,w)),im=sub(mul(x,w),mul(y,v)),freq=n-m,cc=M[k+l][2*Math.abs(freq)],ss=M[k+l][2*Math.abs(freq)+1];s=add(s,sub(mul(r,cc),mul(im,freq<0?neg(ss):ss)))}return s}
 function ldl(A){const n=A.length,L=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?ONE:Z)),D=[];for(let i=0;i<n;i++){let v=A[i][i];for(let k=0;k<i;k++)v=sub(v,mul(sq(L[i][k]),D[k]));if(v[0]<=0n)throw Error("LDL pivot "+i+" "+show(v));D.push(v);for(let j=i+1;j<n;j++){let x=A[j][i];for(let k=0;k<i;k++)x=sub(x,mul(mul(L[j][k],L[i][k]),D[k]));L[j][i]=div(x,v)}}return{L,D}}
 function solve(A,b){let {L,D}=A,z=[],x=Array(b.length);for(let i=0;i<b.length;i++){let v=b[i];for(let j=0;j<i;j++)v=sub(v,mul(L[i][j],z[j]));z.push(v)}for(let i=b.length-1;i>=0;i--){let v=div(z[i],D[i]);for(let j=i+1;j<b.length;j++)v=sub(v,mul(L[j][i],x[j]));x[i]=v}return x}

 const BGRID=1n<<24n, WG=1n<<22n, tail=rat(1000000n);
 const den=BigInt(Math.round(1/num(step)));
 if(!contains(step,rat(1n,den)) || nr!==Number(8n*den))throw Error("bad grid");
 const md=Array.from({length:nt},(_,j)=>{let a=[BGRID];for(let m=1;m<=4;m++){for(let x of [cosine(m*(2*j+1)),sine(m*(2*j+1))])a.push(floor((x[0]+x[1])*BGRID,2n*Q))}return a});
 const isrc=(row,i)=>Array.from({length:9},(_,h)=>{let x=0n;for(let k=6;k>=0;k--)x=x*BigInt(2*i+1)/(2n*den)+BigInt(row[9*k+h]);return x});
 const weights=(sp,m)=>{let v=sp.reduce((a,x,h)=>a+x*m[h],0n)/BGRID;return v<=16384n?128n:sqrtint(v)};
 function raw(idx){
  const recipe=g.nodes[idx][2]; if(recipe.length!==2||recipe.some(a=>a.length!==63||a.some(v=>!Number.isSafeInteger(v))))throw Error("recipe");
  const P=Array.from({length:7},()=>Array(10).fill(Z)),M=Array.from({length:7},()=>Array(10).fill(Z));let mass=Z,ws=0n,wis=0n,cnt=0;
  // Angular accumulators use exact products before a single outward rescale.
  for(let i=0;i<nr;i++){
   const sp=isrc(recipe[0],i),sm=isrc(recipe[1],i);
   let ap=Array.from({length:10},()=>[0n,0n]),am=Array.from({length:10},()=>[0n,0n]),aw=0n;
   for(let j=0;j<nt;j++){
    const wp=weights(sp,md[j]),wm=weights(sm,md[j]);cnt++;ws+=wp+wm;wis+=BigInt(2*cnt-1)*wp+BigInt(2*cnt)*wm;
    const ip=rat(WG,wp),im=rat(WG,wm),ss=divi(add(ip,im),2n),dd=divi(sub(ip,im),2n);
    // mean weight integrated against the exact uniform angular mass.
    aw+=wp+wm;
    for(let k=0;k<10;k++){
     if(k===1)continue;
     const a=ang[j][k];
     for(const [v,t] of [[ss,ap],[dd,am]]){
      const vv=[v[0]*a[0],v[0]*a[1],v[1]*a[0],v[1]*a[1]];
      let l=vv[0],h=vv[0];for(let z of vv){if(z<l)l=z;if(z>h)h=z}
      t[k][0]+=l;t[k][1]+=h;
     }
    }
   }
   const A=ap.map(x=>[floor(x[0],Q),ceil(x[1],Q)]),D=am.map(x=>[floor(x[0],Q),ceil(x[1],Q)]);
   mass=add(mass,mul(rad[i][0],rat(aw,2n*WG*BigInt(nt))));
   for(let k=0;k<7;k++)for(let h=0;h<10;h++){P[k][h]=add(P[k][h],mul(rad[i][k],A[h]));M[k][h]=add(M[k][h],mul(rad[i][k],D[h]));}
  }
  mass=add(mass,mul(rad[nr][0],tail));for(let k=0;k<7;k++)P[k][0]=add(P[k][0],div(rad[nr][k],tail));
  return {mass,P,M,ws,wis,cnt};
 }
 function check(pr,idx,R){
  const eps=parse(pr.penalty||"0.7414"),delta=parse(pr.delta),ell=parse(pr.ell),beta=parse(pr.beta),point=pr.nodes[idx],r=parse(point[0]),cap=add(parse(point[1]),parse("0.0000001")),lam=parse(point[2]);
  if(delta[0]<=0n||delta[1]>=eps[0]||lam[0]<Q/4n||lam[1]>4n*Q)throw Error("profile");
  const E=pr.E.map(a=>a.map(parse)),RR=pr.R.map(a=>a.map(parse)),dom=[];
  for(const [A,diag] of [[E,[neg(ONE),eps,eps]],[E,[sub(eps,delta),Z,Z]],[RR,[neg(ONE),eps]],[RR,[eps,Z]]]){
    dom.push(...ldl(A.map((row,i)=>row.map((a,j)=>i===j?sub(a,diag[i]):a))).D);
  }
  const mat=Array.from({length:12},()=>Array(12).fill(Z));
  for(const [start,A] of [[0,E],[3,E],[6,RR],[8,RR],[10,[[eps,Z],[Z,eps]]]])for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)mat[start+i][start+j]=A[i][j];
  const fact=ldl(mat),Mi=Array.from({length:12},(_,i)=>solve(fact,Array.from({length:12},(_,j)=>i===j?ONE:Z)));
  const P=R.P.map(row=>row.map(x=>div(x,lam))),M=R.M.map(row=>row.map(x=>div(x,lam))),mass=mul(R.mass,lam);
  const L=[[1,1,sub(ell,int(beta,2n)),Z],[3,1,beta,Z]];
  const G=Array.from({length:12},()=>Array(12));for(let i=0;i<12;i++)for(let j=i;j<12;j++)G[i][j]=G[j][i]=inner(B[i],B[j],P);
  const bv=B.map(x=>inner(x,L,M)),h=bv.map((v,i)=>add(v,mul(r,G[i][0])));
  // Symmetrize by interval hull before direct interval LDL.
  const D=Mi.map((row,i)=>row.map((v,j)=>sub(v,G[i][j])));
  for(let i=0;i<12;i++)for(let j=i+1;j<12;j++){let a=D[i][j],b=D[j][i];D[i][j]=D[j][i]=[a[0]<b[0]?a[0]:b[0],a[1]>b[1]?a[1]:b[1]];}
  const factor=ldl(D),x=solve(factor,h);
  let upper=add(add(mass,inner(L,L,P)),add(int(mul(r,bv[0]),2n),mul(sq(r),G[0][0])));upper=add(upper,div(int(sq(beta),2n),eps));for(let i=0;i<12;i++)upper=add(upper,mul(x[i],h[i]));
  let margin=sub(cap,upper);
  return {profile:pr.id,index:idx,node:point[0],cap:point[1],lambda:point[2],upper:show(upper),margin:show(margin),pass:margin[0]>0n,red:sub(margin,parse("0.001"))[1]<0n,pivots:factor.D.map(show),dominance:dom.map(show)};
 }
 const out=[];
 for(const i of indices){let R=raw(i),checks=profiles.map(p=>check(p,i,R));out.push({index:i,recipe:g.nodes[i],grid:[g.step,g.nt],weight_count:R.cnt,weight_sum:String(R.ws),weighted_index_sum:String(R.wis),mass:show(R.mass),symmetric:R.P.map(a=>a.map(show)),antisymmetric:R.M.map(a=>a.map(show)),checks});}
 return {scale:String(Q),normalization:{radial:7,angular:10},results:out};
}
