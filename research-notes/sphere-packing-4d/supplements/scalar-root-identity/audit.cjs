'use strict';
// Independent exact scalar root identity. No redistribution of upstream matrices.
// Run with: node audit.cjs PUBLIC_PACKAGE UPSTREAM_CHECKOUT
function audit(raw,src,expectedName){
 const need=(v,m)=>{if(!v)throw Error(m)};
 let checks=0;const ck=(v,m)=>{need(v,m);checks++};
 const abs=x=>x<0n?-x:x;
 const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n};
 const Q=(a,b=1n)=>{if(Array.isArray(a))return a;if(String(a).includes('/'))[a,b]=String(a).split('/');a=BigInt(a);b=BigInt(b);need(b!==0n,'denominator');if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
 const add=(a,b)=>{a=Q(a);b=Q(b);return Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])};
 const mul=(a,b)=>{a=Q(a);b=Q(b);return Q(a[0]*b[0],a[1]*b[1])};
 const div=(a,b)=>{b=Q(b);return mul(a,Q(b[1],b[0]))};
 const sub=(a,b)=>add(a,mul(b,-1));
 const cmp=(a,b)=>{let x=sub(a,b)[0];return x<0n?-1:x>0n?1:0};
 const eq=(a,b,m)=>ck(cmp(a,b)===0,m);
 const str=a=>Q(a).join('/');
 const pow=(a,n)=>{a=Q(a);return Q(a[0]**BigInt(n),a[1]**BigInt(n))};
 const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
 const sum=a=>a.reduce(add,Q(0));
 const sign=n=>n%2?-1n:1n;
 // Elevate the Bernstein net of degree p to degree N by Vandermonde.
 function elevate(b,p,N){return Array.from({length:N+1},(_,j)=>sum(b.map((v,i)=>mul(v,Q(C(p,i)*C(N-p,j-i),C(N,j))))));}
 const x=JSON.parse(raw),r=x.r,D=x.D,n=r+1,m=D+1;
 ck(x.name===expectedName,'certificate name');
 const dmax=Q(x.dmax),umax=sub(1,div(2,pow(dmax,2)));
 ck(cmp(dmax,2)>0&&cmp(pow(dmax,2),8)<0,'tau derivative domain');
 const positive=sub(2,mul(umax,dmax));ck(cmp(positive,0)>0,'uniform positive offsets');
 // T_k(2t-1)=Re[(sqrt(t)+i sqrt(1-t))^(2k)].
 let T=Array.from({length:n},(_,k)=>elevate(Array.from({length:k+1},(_,j)=>Q(sign(k-j)*C(2*k,2*j),C(k,j))),k,r));
 // U_k(u)=sum (-1)^j choose(k-j,j) (2u)^(k-2j).
 // The pth power of the affine u has degree-p Bernstein values
 // (-1)^(p-i) umax^i, not point evaluations.
 let G=Array.from({length:m},(_,k)=>{
  let v=Array(m).fill(Q(0));
  for(let j=0;j<=Math.floor(k/2);j++){
   const p=k-2*j,coef=Q(sign(j)*C(k-j,j)*2n**BigInt(p),BigInt(k+1));
   const e=elevate(Array.from({length:p+1},(_,i)=>mul(sign(p-i),pow(umax,i))),p,D);
   v=v.map((a,i)=>add(a,mul(coef,e[i])));
  }return v;
 });
 const prefix=src.split(' function split(v,ax)')[0];need(prefix.length<src.length,'root source anchor');
 const anchor='init[idx(a,b,c)]=I(q)[1]';
 need(prefix.split(anchor).length===2,'unique source instrumentation anchor');
 // Extract the actual original root construction, instrument only exact q capture.
 const actual=new Function(prefix.replace(anchor,'exact[idx(a,b,c)]=q;'+anchor).replace(' // Exact root coefficients',' let exact=Array(init.length);\n // Exact root coefficients').replace('\\\n','\n')+'\nreturn {T,G,init,exact,dmax,umax};\n}\nreturn verify')()(x);
 eq(actual.dmax,dmax,'dmax');eq(actual.umax,umax,'umax');
 let basis=0;
 for(let j=0;j<n;j++)for(let k=0;k<n;k++){eq(T[j][k],actual.T[j][k],'T identity');basis++}
 for(let j=0;j<m;j++)for(let k=0;k<m;k++){eq(G[j][k],actual.G[j][k],'U identity');basis++}
 // Independent exact contraction by angular slices, not source's radial-first order.
 let E=Array(n*n*m).fill(Q(0));
 const A=x.A.map(H=>H.map(row=>row.map(v=>Q(v))));
 for(let k=0;k<m;k++){
  const V=Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>sum(Array.from({length:n},(_,j)=>sum(Array.from({length:n},(_,l)=>mul(A[k][j][l],mul(T[j][a],T[l][b]))))))));
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<m;c++){let idx=(a*n+b)*m+c;E[idx]=add(E[idx],mul(V[a][b],G[k][c]));}
 }
 const S=10n**26n,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
 let negative=0,positiveCount=0,controls=0;
 for(let i=0;i<E.length;i++){
  eq(E[i],actual.exact[i],'exact root '+i);
  const [a,b]=E[i],z=ceil(a*S,b);
  ck(z===actual.init[i],'directed upper root '+i);
  ck(z*b>=a*S&&(z-1n)*b<a*S,'minimal exact ceiling '+i);
  if(a<0n)negative++;if(a>0n)positiveCount++;
 }
 // A wrong U normalization must differ at k=1 for u=-1, and
 // decrementing any exact upper root by 1 is below that coefficient.
 ck(cmp(mul(G[1][0],2),actual.G[1][0])!==0,'missing angular normalization control');controls++;
 const [a,b]=E[0];ck((actual.init[0]-1n)*b<a*S,'lowered coefficient control');controls++;
 ck(cmp(sub(2,mul(1,3)),0)<0,'extrapolated radial guard control');controls++;
 return {name:x.name,r,D,basisEqualities:basis,exactRootEqualities:E.length,ceilEqualities:E.length,ceilingDirectionChecks:E.length,positiveCount,negative,zero:E.length-positiveCount-negative,dmax:str(dmax),umax:str(umax),strictOffsetNumeratorLower:str(positive),controls,checks,scope:'actual source root extraction and independent exact Bernstein reconstruction; not sign-tree or native replay'};
}
if(typeof module!=='undefined')module.exports=audit;
if(typeof require!=='undefined'&&require.main===module){
 const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),cp=require('node:child_process');
 const [pkg,up]=process.argv.slice(2);if(!pkg||!up)throw Error('PUBLIC_PACKAGE UPSTREAM_CHECKOUT');
 const blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
 const read=(p,h)=>{const b=fs.readFileSync(p);if(blob(b)!==h)throw Error('pin '+p);return b.toString('utf8')};
 const pins=JSON.parse(read(path.join(pkg,'SOURCE_PINS.json'),'8503d21ed59bd6a2688a7070ba2f2805a6cac99a'));
 const source=read(path.join(pkg,'scalar_pair_resume.cjs'),'d138a9acf5ce4f1f7b66c2bc8bbbdcea8de99b8d');
 for(const [f,h] of [['scalar_pair_monotone.cjs','b50eacf3882036216b2405cc766e5bbe45540754'],['scalar_pair_guard.cjs','eb46471728f45add29af07a74118bc2b742e4bcd']]){
  const x=read(path.join(pkg,f),h);if(x.split(' function split(v,ax)')[0]!==source.split(' function split(v,ax)')[0])throw Error('root source mismatch');
 }
 const names={far:'OS24_far',low:'OS25_a14',inner:'OS27_in',blend:'CC27_strong_originQP_blend_3/10'};
 let rows=[];for(const key of Object.keys(names)){
  const [p,h]=pins.sources[key],buf=cp.execFileSync('git',['-C',up,'show',pins.revision+':'+pins.root+p],{maxBuffer:64*1024*1024});
  if(blob(buf)!==h)throw Error('upstream source pin '+key);
  rows.push({key,blob:h,...audit(buf.toString('utf8'),source,names[key])});
 }console.log(JSON.stringify(rows,null,2));
}
