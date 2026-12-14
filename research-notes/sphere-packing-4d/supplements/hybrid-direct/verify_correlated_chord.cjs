function makePairBounds(j,input,band=['-1','1']){
 if(j.qexp!==44||j.deg!==8||j.M!==25||j.lam.some(x=>BigInt(x.split('/')[0])<0n)||j.L.flat(3).some(x=>!Number.isSafeInteger(x))||j.LR.flat(2).some(x=>!Number.isSafeInteger(x)))throw Error('input scope');
 const S=1n<<112n,G=1n<<512n,D=1n<<88n,L=360360n,ND=D*L,n=16,N=17;
 const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b, floor=(a,b)=>-ceil(-a,b), mx=(a,b)=>a>b?a:b,mn=(a,b)=>a<b?a:b;
 const choose=(n,k)=>{let p=1n;for(let i=1;i<=k;i++)p=p*BigInt(n-i+1)/BigInt(i);return p};
 function sqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
 // Fixed-point interval arithmetic. All interval endpoints integers in units 1/S.
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),rat=(n,d=1n)=>[floor(n*S,d),ceil(n*S,d)];
 const mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(v.reduce(mn),S),ceil(v.reduce(mx),S)]};
 const div=(a,b)=>{if(b[0]<=0n)throw Error("division interval crosses zero");return mul(a,[floor(S*S,b[1]),ceil(S*S,b[0])])};
 const sq=a=>a[0]>=0n?mul(a,a):a[1]<=0n?mul(neg(a),neg(a)):[0n,ceil(mx(a[0]*a[0],a[1]*a[1]),S)];
 const root=a=>{if(a[0]<0n)throw Error("negative root");return [sqrt(a[0]*S),sqrt(a[1]*S)+1n]};
 const one=rat(1n),two=rat(2n),half=rat(1n,2n),R2=rat(3n,2n);
 function atanpoint(x){if(x<0n||x>=S)throw Error("atan domain");let xx=mul([x,x],[x,x]),p=[x,x],sum=[0n,0n];for(let i=0;i<128;i++){let z=div(p,rat(BigInt(2*i+1)));sum=add(sum,i%2?neg(z):z);p=mul(p,xx)}return [sum[0],sum[1]+ceil(p[1],257n)]}
 const atan=a=>[atanpoint(a[0])[0],atanpoint(a[1])[1]];
 const pi=sub(mul(rat(16n),atan(rat(1n,5n))),mul(rat(4n),atan(rat(1n,239n))));
 const capCache=new Map();
 function cap(h){let key=h.join(",");if(capCache.has(key))return capCache.get(key);
 let q=root(sub(R2,sq(h))),t=div(q,h);
 let val=mul(div(mul(rat(4n),pi),rat(3n)),sub(mul(rat(27n,32n),atan(t)),mul(mul(div(h,rat(8n)),sub(rat(15n,2n),mul(two,sq(h)))),q)));
 capCache.set(key,val);return val}
 function GF(h,t){let t3=mul(sq(t),t),h2=sq(h);return add(sub(mul(rat(9n,4n),atan(t)),mul(mul(rat(3n),h2),t)),mul(sq(h2),add(t,div(t3,rat(3n)))))}
 function lens(h,e,u){if(u[1]<=0n)return 0n;let w=root(sub(one,sq(u))),A=div(sub(e,mul(h,u)),mul(h,w)),B=div(sub(h,mul(e,u)),mul(e,w)),T=div(root(sub(R2,sq(h))),h),V=div(root(sub(R2,sq(e))),e);
 if(A[1]>=T[0]||B[1]>=V[0]||A[0]<0n||B[0]<0n)return 0n;
 let z=mul(div(pi,rat(4n)),add(sub(GF(h,T),GF(h,A)),sub(GF(e,V),GF(e,B))));
 return mx(0n,z[0])}
 const cheb=[[1n],[0n,1n]];for(let k=2;k<=8;k++){let p=Array(k+1).fill(0n);cheb[k-1].forEach((x,i)=>p[i+1]+=2n*x);cheb[k-2].forEach((x,i)=>p[i]-=x);cheb.push(p)}
 const U=[[1n],[0n,2n]];for(let k=2;k<=14;k++){let p=Array(k+1).fill(0n);U[k-1].forEach((x,i)=>p[i+1]+=2n*x);U[k-2].forEach((x,i)=>p[i]-=x);U.push(p)}
 const grams=j.L.map(c=>c.map(L=>L.map(row=>L.map(row2=>row.reduce((a,x,i)=>a+BigInt(x)*BigInt(row2[i]),0n)))));
 const AR=j.LR.map(L=>L.map(row=>L.map(row2=>row.reduce((a,x,i)=>a+BigInt(x)*BigInt(row2[i]),0n))));
 const z=()=>Array(N).fill(0n);
 function gpoly(c,a){let p=z(),F=grams[c][0];for(let i=0;i<9;i++)for(let l=0;l<9;l++)for(let y=0;y<cheb[l].length;y++)p[y]+=2n*F[c*9+i][a*9+l]*cheb[l][y];
 for(let k=0;k<=8;k++){let m=9-k,F=grams[c][k];for(let i=0;i<m;i++)for(let l=0;l<m;l++)for(let x=0;x<cheb[i].length;x++)for(let y=0;y<cheb[l].length;y++)for(let q=0;q<=k;q++)p[x+y+2*q]+=F[a*m+i][a*m+l]*cheb[i][x]*cheb[l][y]*choose(k,q)*(q%2?-1n:1n)}
 return p}
 const lo=j.lo.map(x=>BigInt(Math.round(Number(x)*10000))),hi=j.hi.map(x=>BigInt(Math.round(Number(x)*10000)));
 function h(s,t){return rat((hi[s]+lo[s])*G+(hi[s]-lo[s])*t,40000n*G)}
 const tau=(s,t,d,e)=>{let a=(hi[s]+lo[s])*G+(hi[s]-lo[s])*d,b=(hi[t]+lo[t])*G+(hi[t]-lo[t])*e,K=20000n*G;return [a*a+b*b-4n*K*K,2n*a*b]};
 function initial(s,t){let H=gpoly(s,t),J=gpoly(t,s),C=Array.from({length:N},(_,k)=>[L*(H[k]+J[k]),0n,0n,0n]);for(let k=0;k<=14;k++)for(let a=0;a<U[k].length;a++)for(let i=0;i<2;i++)for(let l=0;l<2;l++)C[a][2*i+l]+=2n*AR[k][2*s+i][2*t+l]*U[k][a]*(L/BigInt(k+1));
 if(s===t&&C.some(v=>v[1]!==v[2]))throw Error('symmetry mismatch');let [tn,td]=tau(s,t,G,G),Hend=ceil((1n<<24n)*tn,td)*(G/(1n<<24n)),l=BigInt(band[0].split('/')[0])*G/BigInt(band[0].split('/')[1]||1),w=BigInt(band[1].split('/')[0])*G/BigInt(band[1].split('/')[1]||1)-l; for(let a of band){let [n,d='1']=a.split('/');if(BigInt(n)*G%BigInt(d))throw Error('non-dyadic root')} Hend=l+w;
 // exact univariate Bernstein transformation with shared denominator n! G^n
 let fact=1n;for(let i=1;i<=n;i++)fact*=BigInt(i);
 let rootB=[];for(let m=0;m<N;m++)for(let i=0;i<2;i++)for(let l2=0;l2<2;l2++){let v=0n,si=i?1n:-1n,sj=l2?1n:-1n;for(let k=0;k<N;k++){let c=C[k][0]+C[k][1]*sj+C[k][2]*si+C[k][3]*si*sj;let sum=0n;for(let a=0;a<=Math.min(k,m);a++)sum+=choose(k,a)*l**BigInt(k-a)*w**BigInt(a)*G**BigInt(n-k)*choose(m,a)*(fact/choose(n,a));v+=c*sum}rootB.push(ceil(v*S,ND*fact*G**BigInt(n)))}
 return [rootB,Hend,l,C]}
 function clip(p,m){let out=p.slice();for(let i=0;i<4;i++){let row=Array.from({length:N},(_,k)=>p[k*4+i]);out[i]=row[0];for(let k=1;k<=n;k++){row=row.slice(0,-1).map((v,l)=>ceil((16n-m)*v+m*row[l+1],16n));out[4*k+i]=row[0]}}return out}
function split(p,ax){let a=p.slice(),b=p.slice(),idx=(k,i,j)=>4*k+2*i+j;if(ax===0){for(let i=0;i<2;i++)for(let j=0;j<2;j++){let row=Array.from({length:N},(_,k)=>p[idx(k,i,j)]);a[idx(0,i,j)]=row[0];b[idx(n,i,j)]=row[n];for(let k=1;k<=n;k++){row=row.slice(0,-1).map((v,l)=>ceil(v+row[l+1],2n));a[idx(k,i,j)]=row[0];b[idx(n-k,i,j)]=row.at(-1)}}}else for(let k=0;k<N;k++)for(let i=0;i<2;i++){let l=ax===1?idx(k,0,i):idx(k,i,0),r=ax===1?idx(k,1,i):idx(k,i,1),m=ceil(p[l]+p[r],2n);a[r]=m;b[l]=m}return [a,b]}
 const frac=x=>{let [a,b='1']=String(x).split('/');return [BigInt(a),BigInt(b)]};
 const rf=x=>rat(...frac(x));
 const table={};
 for(let [s,t] of [[0,0],[0,1],[1,1]]){let k=s+","+t,C=initial(s,t)[3],uniform=input.claims.find(c=>c.kind==='pair'&&c.key.join()===k);if(!uniform)throw Error('missing uniform floor');table[k]=[];
 for(let i=0;i<2;i++)for(let l=0;l<2;l++){let x=i?1n:-1n,y=l?1n:-1n,coef=C.map(q=>rat(q[0]+q[1]*y+q[2]*x+q[3]*x*y,ND));
 let a=add(rf(j.constants.beta[k]),rf(uniform.lower));
 for(let [type,flag] of [[s,i],[t,l]]){let rad=sub(cap(h(type,flag?G:-G)),cap(h(type,G)));a=add(a,mul(div(rf(j.lam[type]),rat(24n)),rad))}
 coef[0]=add(coef[0],a);table[k].push(coef);
 }}
 function bound(key,which,angle){let p=table[key][which],v=rat(0n);for(let k=16;k>=0;k--)v=add(mul(v,angle),p[k]);return v[1]}
 // All selected low edges are jointly bounded at shared radial corners, not independently minimized there.
 function refine(types,l,h,base,weights){let Gt=1n<<100n,edges=[[0,1],[0,2],[1,2]],vals=[],low=0;
 for(let e=0;e<3;e++){if(h[e]*16n>5n*Gt||weights[e][0]===0n){vals.push(null);continue}low|=1<<e;let k=edges[e].map(i=>types[i]).join(),a=[floor(l[e]*S,Gt),ceil(h[e]*S,Gt)],[wn,wd]=weights[e];vals.push([0,1,2,3].map(i=>ceil(bound(k,i,a)*wn,wd)))}
 let best=base.reduce((a,b)=>a+b,0n);
 for(let subset=1;subset<8;subset++){if(subset&~low)continue;let high=null;for(let c=0;c<8;c++){let v=0n;for(let e=0;e<3;e++){let [i,j]=edges[e];v+=(subset>>e)&1?vals[e][2*((c>>i)&1)+((c>>j)&1)]:-base[e]}if(high===null||v>high)high=v}best=mx(best,-high)}
 return best;
 }
 function chord(types,l,h,base,weights,q,limit,multiplier){
  let Gt=1n<<100n,edges=[[0,1],[0,2],[1,2]],vals=[],low=0;
  for(let e=0;e<3;e++){
   if(h[e]*16n>5n*Gt||weights[e][0]===0n){vals.push(null);continue}
   low|=1<<e;
   let key=edges[e].map(i=>types[i]).join(),[wn,wd]=weights[e],aa=[floor(l[e]*S,Gt),ceil(h[e]*S,Gt)],A=[aa[0],aa[0]],B=[aa[1],aa[1]],width=h[e]-l[e];
   if(l[e]*S%Gt||h[e]*S%Gt)throw Error("angle not exact");
   vals.push([0,1,2,3].map(c=>{
    let p=table[key][c],v=rat(0n);
    for(let k=16;k>=2;k--)v=add(mul(v,aa),mul(rat(BigInt(k*(k-1))),p[k]));
    let M=mx(v[1],-v[0]),err=ceil(M*width*width,8n*Gt*Gt),left=bound(key,c,A),right=bound(key,c,B);
    return Array.from({length:9},(_,i)=>ceil(wn*(ceil(BigInt(8-i)*left+BigInt(i)*right,8n)+err),wd));
   }));
  }
  if(!low)return false;
  let subsets=[];for(let s=1;s<8;s++)if(!(s&~low))subsets.push(s);
  subsets.sort((a,b)=>b.toString(2).replace(/0/g,"").length-a.toString(2).replace(/0/g,"").length);
  for(let subset of subsets){
   let ok=true,seen=new Set();
   for(let c=0;c<8;c++){
    let flags=edges.map(([i,j])=>2*((c>>i)&1)+((c>>j)&1)),key=flags.map((f,e)=>(subset>>e)&1?f:"-").join();
    if(seen.has(key))continue;seen.add(key);
    let C=edges.map((_,e)=>(subset>>e)&1?vals[e][flags[e]]:Array(9).fill(-base[e]));
    let b=q.map((v,k)=>v+C[0][Math.floor(k/81)]+C[1][Math.floor(k/9)%9]+C[2][k%9]);
    if(b.reduce(mx)>limit&&!multiplier(b,l,h,limit)){ok=false;break}
   }
   if(ok)return true;
  }
  return false;
 }
 refine.chord=chord;
 return refine;
}
function audit(j,tiles,target,maxboxes,pairBound){
const n=8,N=9,S=1n<<112n,D=1n<<20n,den=1n<<96n,zero=()=>Array(729).fill(0n),ix=(a,b,c)=>81*a+9*b+c,choose=(n,k)=>{let p=1n;for(let i=1;i<=k;i++)p=p*BigInt(n-i+1)/BigInt(i);return p};
const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
const comb=Array.from({length:9},(_,i)=>choose(8,i));
const cheb=[[1n],[0n,1n]];for(let k=2;k<=8;k++){let p=Array(k+1).fill(0n);cheb[k-1].forEach((x,i)=>p[i+1]+=2n*x);cheb[k-2].forEach((x,i)=>p[i]-=x);cheb.push(p)}
const mul=(a,b)=>{let c=new Map();for(let [x,u] of a)for(let[y,v]of b)c.set(x+y,(c.get(x+y)||0n)+u*v);return c};const pow=(p,k)=>{let a=new Map([[0,1n]]);for(let i=0;i<k;i++)a=mul(a,p);return a};
const A=new Map([[1,1n],[90,-1n]]),B=new Map([[0,1n],[162,-1n],[18,-1n],[180,1n]]);
// Legendre coefficient of z^(k-2m): (-1)^m (2k-2m)!/(m!(k-m)!(k-2m)! 2^k).
const Q=[];for(let k=0;k<=8;k++){let p=new Map();for(let m=0;m<=Math.floor(k/2);m++){let c=choose(k,m)*choose(2*k-2*m,k)*(m%2?-1n:1n)*(1n<<BigInt(8-k));for(let [x,v] of mul(pow(A,k-2*m),pow(B,m)))p.set(x,(p.get(x)||0n)+c*v)}Q.push(p)}
const grams=j.L.map(c=>c.map(L=>L.map(row=>L.map(row2=>row.reduce((a,x,i)=>a+BigInt(x)*BigInt(row2[i]),0n)))));
function rpoly(c,a,b){let out=zero();for(let k=0;k<=8;k++){let m=9-k,F=grams[c][k],p=new Map();for(let i=0;i<m;i++)for(let l=0;l<m;l++)for(let x=0;x<cheb[i].length;x++)for(let y=0;y<cheb[l].length;y++){let z=ix(x,y,0),v=F[a*m+i][b*m+l]*cheb[i][x]*cheb[l][y];p.set(z,(p.get(z)||0n)+v)}for(let[z,v]of mul(p,Q[k]))out[z]+=v}return out}
function cyc(a,b,c){let p=rpoly(a,b,c),q=rpoly(b,a,c),r=rpoly(c,a,b),out=zero();for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let z=0;z<N;z++)out[ix(x,y,z)]=2n*(p[ix(x,y,z)]+q[ix(x,z,y)]+r[ix(y,z,x)]);return out}
const hi=j.hi.map(x=>BigInt(Math.round(Number(x)*10000)));const endpoint=(a,b)=>ceil(D*(hi[a]**2n+hi[b]**2n-400000000n),2n*hi[a]*hi[b]);
function transform(p,h,ax,l=-D){const w=h-l,T=Array.from({length:N},(_,i)=>Array.from({length:N},(_,k)=>{let v=0n;for(let a=0;a<=Math.min(i,k);a++)v+=choose(k,a)*l**BigInt(k-a)*w**BigInt(a)*D**BigInt(8-k)*choose(i,a)*(280n/comb[a]);return v}));let out=zero();for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let i=0;i<N;i++){let v=0n;for(let k=0;k<N;k++){let ids=ax===0?[k,a,b]:ax===1?[a,k,b]:[a,b,k];v+=p[ix(...ids)]*T[i][k]}let ids=ax===0?[i,a,b]:ax===1?[a,i,b]:[a,b,i];out[ix(...ids)]=v}return out}
const Tden=280n*D**8n,rootden=den*Tden**3n;
const max=a=>a.reduce((x,y)=>x>y?x:y),min=a=>a.reduce((x,y)=>x<y?x:y);
const G=1n<<100n;
function detUpper(l,h){ // degree-two Bernstein upper bound, scaled by 8 G^3
let nodes=l.map((v,i)=>[2n*v,v+h[i],2n*h[i]]),sq=l.map((v,i)=>[v*v,v*h[i],h[i]*h[i]]);let m=null;for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){let v=8n*G**3n+2n*nodes[0][i]*nodes[1][j]*nodes[2][k]-8n*G*(sq[0][i]+sq[1][j]+sq[2][k]);if(m===null||v>m)m=v}return m}
function multiplier(q,l,h,limit){ // exact feasibility of one nonnegative determinant multiplier
let X=l.map((v,a)=>Array.from({length:N},(_,i)=>56n*v+7n*(h[a]-v)*BigInt(i)));
let Y=l.map((v,a)=>Array.from({length:N},(_,i)=>{let w=h[a]-v,k=BigInt(i);return 56n*v*v+14n*v*w*k+w*w*k*(k-1n)}));
let M=56n*G, M3=M**3n, scale=56n**2n*G;
let ln=0n,ld=1n,un=null,ud=1n;
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++){let d=M3+2n*X[0][i]*X[1][j]*X[2][k]-scale*(Y[0][i]+Y[1][j]+Y[2][k]),v=limit-q[ix(i,j,k)];
if(d===0n){if(v<0n)return false;continue}
if(d>0n){if(v<0n)return false;if(un===null||v*ud<un*d){un=v;ud=d}}
else if(v<0n&&(-v)*ld>ln*(-d)){ln=-v;ld=-d}
if(un!==null&&ln*ud>un*ld)return false;
}return true}
function split(p,ax){let L=zero(),R=zero();for(let a=0;a<N;a++)for(let b=0;b<N;b++){let idx=k=>ix(...(ax===0?[k,a,b]:ax===1?[a,k,b]:[a,b,k]));let row=Array.from({length:N},(_,k)=>p[idx(k)]);L[idx(0)]=row[0];R[idx(8)]=row[8];for(let k=1;k<N;k++){row=row.slice(0,-1).map((v,i)=>ceil(v+row[i+1],2n));L[idx(k)]=row[0];R[idx(8-k)]=row[row.length-1]}}return [L,R]}

const F=s=>{let [a,b='1']=String(s).split('/');return [BigInt(a),BigInt(b)]};
const af=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]],nf=a=>[-a[0],a[1]],fl=(a,b)=>-ceil(-a,b);
const [a,b,c]=target.types,k=target.types.join(","),pairs=[[a,b],[a,c],[b,c]],hs=pairs.map(([i,j])=>endpoint(i,j)),ls=[target.marked?0n:-D,-D,-D],weights=k==="0,0,0"?[[1n,20n],[1n,20n],[1n,20n]]:[[0n,1n],[1n,23n],[1n,23n]];
const wf=tiles.map((v,i)=>v.map(z=>{let [l,h]=z.band.map(F),[n,d]=F(z.extra),[wn,wd]=weights[i];if(l[0]*G%l[1]||h[0]*G%h[1])throw Error('non-dyadic tile');return {l:l[0]*G/l[1],h:h[0]*G/h[1],v:fl(n*wn*S,d*wd)}}));
function credit(l,h){let total=[];for(let i=0;i<3;i++){let ms=null;for(let z of wf[i]){if(z.h<l[i]||z.l>h[i])continue;if(ms===null||z.v<ms)ms=z.v}if(ms===null)throw Error('missing angular cover');total.push(ms)}return total}
let p=cyc(a,b,c);for(let i=0;i<3;i++)p=transform(p,hs[i],i,ls[i]);p=p.map(x=>ceil(x*S,rootden));
let [u,v]=af(F(j.constants.kappa[k]),nf(F(target.gain))),limit=fl(u*S,v);
let refined=0,chordClosed=0;let stack=[[p,ls.map(x=>x*(G/D)),hs.map(x=>x*(G/D)),0]],boxes=0,pass=0,exclude=0,mpass=0,maxDepth=0,failed=null,minCredit=null;
while(stack.length&&boxes<maxboxes){let [q,l,h,d]=stack.pop();boxes++;maxDepth=Math.max(maxDepth,d);let base=credit(l,h),lim=limit+base.reduce((a,b)=>a+b,0n);if(max(q)<=lim){pass++;continue}if(detUpper(l,h)<0n){exclude++;continue}if(multiplier(q,l,h,lim)){mpass++;continue}if(d>=5){let better=limit+pairBound(target.types,l,h,base,weights);if(better>lim&&(max(q)<=better||multiplier(q,l,h,better))){refined++;continue}}if(d>=5&&pairBound.chord(target.types,l,h,base,weights,q,limit,multiplier)){chordClosed++;continue}if(d>=120){failed={reason:'depth',l:l.map(String),h:h.map(String),upper:String(max(q)),lim:String(lim)};break}let ax=d%3,mid=(l[ax]+h[ax])/2n;if((l[ax]+h[ax])%2n||mid===l[ax]||mid===h[ax]){failed={reason:'grid',depth:d};break}let [L,R]=split(q,ax),lh=h.slice(),rl=l.slice();lh[ax]=mid;rl[ax]=mid;stack.push([R,rl,h,d+1],[L,l,lh,d+1])}
return {target,boxes,pass,exclude,mpass,refined,chordClosed,maxDepth,unresolved:stack.length,failed,certified:!stack.length&&!failed,scope:"joint low-angle zero-overlap corner refinement; high edges conservative angular floors"}
}

const F=s=>{let [a,b='1']=String(s).split('/');return [BigInt(a),BigInt(b)]},cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=a=>a.join('/');
function buildTiles(input,seam,key){let rows=input.panels.flat().concat(seam.slabs).filter(p=>p.key.join()===key);let base=input.panels[0].filter(p=>p.key.join()===key);let lo=F(base[0].band[0]),hi=F(base.at(-1).band[1]);let ends=rows.flatMap(p=>p.band.map(F)).concat([lo,hi]).sort((a,b)=>cmp(a,b)<0n?-1:cmp(a,b)>0n?1:0).filter((v,i,a)=>i===0||cmp(v,a[i-1]));let tiles=[];for(let i=0;i+1<ends.length;i++){let l=ends[i],h=ends[i+1];if(cmp(l,lo)<0n||cmp(h,hi)>0n)throw Error('out of range');let covering=rows.filter(p=>cmp(F(p.band[0]),l)<=0n&&cmp(F(p.band[1]),h)>=0n&&p.status==='PASS');let best=[0n,1n];for(let p of covering){let a=F(p.extra);if(cmp(a,best)>0n)best=a}tiles.push({band:[fmt(l),fmt(h)],extra:fmt(best)})}return tiles}
function run(j,input,seam,target,maxboxes){let a=JSON.parse(JSON.stringify(j));for(let c of input.claims.filter(c=>c.kind==='triple')){let k=c.key.join(),[u,v]=F(a.constants.kappa[k]),[p,q]=F(c.lower);a.constants.kappa[k]=fmt([u*q-p*v,v*q])}let [u,v,w]=target.types,tiles=[[u,v],[u,w],[v,w]].map(z=>buildTiles(input,seam,z.join()));return {result:audit(a,tiles,target,maxboxes,makePairBounds(j,input)),tileCounts:tiles.map(t=>t.length)}}

if(require.main===module){const fs=require('fs');const [j,x,s,t]=process.argv.slice(2,6).map(f=>JSON.parse(fs.readFileSync(f)));console.log(JSON.stringify(run(j,x,s,t,+process.argv[6]),null,2));}module.exports={run,buildTiles,makePairBounds};