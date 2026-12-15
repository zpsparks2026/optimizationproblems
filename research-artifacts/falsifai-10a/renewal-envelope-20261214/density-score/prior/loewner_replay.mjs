function loewner(phys,tail,from=0,to=10){
const fb=new Float64Array(1), ub=new Uint32Array(fb.buffer);fb[0]=1;if(ub[1]!==0x3ff00000||ub[0]!==0)throw Error("IEEE little endian required");
function next(x,up){if(!Number.isFinite(x))throw Error("nonfinite");if(x===0)return up?Number.MIN_VALUE:-Number.MIN_VALUE;fb[0]=x;let inc=(x>0)===up;if(inc){ub[0]++;if(ub[0]===0)ub[1]++;}else{if(ub[0]===0)ub[1]--;ub[0]--;}return fb[0]}
const dn=x=>next(x,false),up=x=>next(x,true),v=x=>[x,x],zero=v(0),one=v(1),pi=[3.141592653589793,3.1415926535897936];
const add=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){let w=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [dn(Math.min(...w)),up(Math.max(...w))]}
function div(a,b){if(b[0]<=0&&b[1]>=0)throw Error("division zero");return mul(a,[dn(1/b[1]),up(1/b[0])])}
function sq(a){let l=a[0],h=a[1],m=Math.max(Math.abs(l),Math.abs(h));return [l<=0&&h>=0?0:Math.max(0,dn(Math.min(l*l,h*h))),up(m*m)]}
function sqrt(a){if(a[0]<0)throw Error("negative sqrt");let l=Math.sqrt(a[0]),h=Math.sqrt(a[1]);while(l>0&&up(l*l)>a[0])l=dn(l);while(dn(h*h)<a[1])h=up(h);return [l,h]}
function rat(s){let q=String(s).split("/");if(q.length===2){let n=Number(BigInt(q[0])),d=Number(BigInt(q[1]));return div([dn(n),up(n)],[dn(d),up(d)])}if(!/^-?\d+$/.test(q[0]))throw Error("noninteger rational "+s);let n=Number(BigInt(q[0]));return [dn(n),up(n)]}
const abs=a=>[a[0]<=0&&a[1]>=0?0:Math.min(Math.abs(a[0]),Math.abs(a[1])),Math.max(Math.abs(a[0]),Math.abs(a[1]))];
const pow=(a,n)=>{let r=one;for(let i=0;i<n;i++)r=mul(r,a);return r};
const fac=[1,1,2,6,24,120,720];
function expneg(a){a=[Math.max(0,a[0]),a[1]];if(a[1]<0)throw Error("exp domain");let m=0;while(a[1]>0.5){a=mul(a,v(0.5));m++}let s=one,t=one;for(let k=1;k<=22;k++){t=div(mul(t,a),v(k));s=add(s,t)}s=[s[0],up(s[1]+1e-21)];let e=div(one,s);for(let i=0;i<m;i++)e=sq(e);return e}
const points=new Map();
function sincosPi(n,d){while(d>1&&n%2===0){n/=2;d/=2}n=((n%(2*d))+2*d)%(2*d);const key=n+"/"+d;if(points.has(key))return points.get(key);const q=Math.floor(2*n/d+0.5),z=mul(pi,v((2*n-q*d)/(2*d))),z2=sq(z);let s=z,c=one,st=z,ct=one;for(let k=1;k<=12;k++){st=div(mul(st,neg(z2)),v((2*k)*(2*k+1)));ct=div(mul(ct,neg(z2)),v((2*k-1)*(2*k)));s=add(s,st);c=add(c,ct)}s=add(s,[-1e-24,1e-24]);c=add(c,[-1e-24,1e-24]);let a=[[s,c],[c,neg(s)],[neg(s),neg(c)],[neg(c),s]][q%4].map(t=>[Math.max(-1,t[0]),Math.min(1,t[1])]);points.set(key,a);return a}
function sinRange(n0,n1,d){let a=sincosPi(n0,d)[0],b=sincosPi(n1,d)[0];let l=Math.min(a[0],b[0]),h=Math.max(a[1],b[1]);if(Math.ceil((2*n0-d)/(4*d))<=Math.floor((2*n1-d)/(4*d)))h=1;if(Math.ceil((2*n0-3*d)/(4*d))<=Math.floor((2*n1-3*d)/(4*d)))l=-1;return [l,h]}
function cosRange(n0,n1,d){return sinRange(2*n0+d,2*n1+d,2*d)}
const outer=phys.outer_profile.map(x=>[rat(x.amplitude),Number(x.frequency)]);if(outer.some(x=>!Number.isSafeInteger(x[1])||x[1]%2))throw Error("outer frequency");const A=outer.reduce((a,[c])=>add(a,abs(c)),zero);
const gcache=new Map();
function geo(N,k){let key=N+":"+k;if(gcache.has(key))return gcache.get(key);let b=[mul(pi,v(4*k/N))[0],mul(pi,v(4*(k+1)/N))[1]],u=b;for(const [c,f] of outer)u=add(u,mul(c,sinRange(4*f*k,4*f*(k+1),N)));let g={u,c2:cosRange(8*k,8*(k+1),N),c4:cosRange(16*k,16*(k+1),N)};gcache.set(key,g);return g}
const kernels=new Map();
function kernel(ri){if(kernels.has(ri))return kernels.get(ri);const r=div(v(ri),v(tail.radial_denominator)),den=sub(one,sq(r)),inv=div(one,den),ar=div(one,add(one,r)),pref=div(v(2),mul(pi,sqrt(den))),lin=neg(ar),quad=mul(v(-0.5),inv),cross=mul(r,inv),polys={};for(let a=0;a<=3;a++)for(let b=a;b<=3;b++){let P=Array(7).fill(zero);for(let i=0;i<=Math.floor(a/2);i++)for(let j=0;j<=Math.floor(b/2);j++)for(let l=0;l<=Math.min(a-2*i,b-2*j);l++){let x=a-2*i-l,y=b-2*j-l,coef=div(mul(mul(pow(lin,x+y),pow(quad,i+j)),pow(cross,l)),v(fac[x]*fac[y]*fac[i]*fac[j]*fac[l]));P[x+y]=add(P[x+y],mul(v(fac[a]*fac[b]),coef));}polys[a+","+b]=P;}let K={ar,pref,polys,cache:new Map()};kernels.set(ri,K);return K}
function poly(P,x){let a=zero;for(let i=6;i>=0;i--)a=add(mul(a,x),P[i]);return a}
function E(c,g){return add(add(c[0],mul(c[1],g.c2)),mul(c[2],g.c4))}
function pos(M){let q=M.length;for(let k=0;k<q;k++){if(!(M[k][k][0]>0))return false;for(let i=k+1;i<q;i++)for(let j=i;j<q;j++){let t=i===j?sq(M[k][i]):mul(M[k][i],M[k][j]);M[i][j]=sub(M[i][j],div(t,M[k][k]));}}return true}
function check(key,row){const [ri,p,q]=key.split("_").map(Number),K=kernel(ri),d=row.d.map(rat),c=row.c.map(rat);if(d.length!==q||c.length!==3||d.some(x=>x[0]<=0))throw Error("weight "+key);const u0=sub(mul(v(4),pi),A)[0];if(!(u0>12&&sq(v(u0))[0]>mul(v(6),div(one,K.ar))[1]))throw Error("tail cutoff");let f=mul(K.pref,expneg(mul(sq(v(u0)),K.ar))),F=zero;for(let i=0;i<q;i++)for(let j=0;j<q;j++){let P=K.polys[(p+Math.min(i,j))+","+(p+Math.max(i,j))],w=zero;for(let a=0;a<=6;a++)w=add(w,mul(abs(P[a]),pow(v(u0),a)));F=add(F,sq(mul(f,w)))}let req=div(sqrt([Math.max(0,F[0]),F[1]]),v(Math.min(...d.map(x=>x[0]))))[1];for(let k=0;k<64;k++)if(!(E(c,{c2:cosRange(k,k+1,64),c4:cosRange(2*k,2*k+2,64)})[0]>req))throw Error("tail E "+key+" "+k);
let leaves=0,tests=0,maxdepth=0;const stack=Array.from({length:128},(_,k)=>[128,k,0]);while(stack.length){let [N,k,depth]=stack.pop();tests++;let g=geo(N,k),keyg=N+":"+k;let ef=K.cache.get(keyg);if(!ef){ef=mul(K.pref,expneg(mul(sq(g.u),K.ar)));K.cache.set(keyg,ef)}let e=E(c,g),M=Array.from({length:q},()=>Array(q));for(let i=0;i<q;i++)for(let j=i;j<q;j++){let t=neg(mul(ef,poly(K.polys[(p+i)+","+(p+j)],g.u)));M[i][j]=i===j?add(t,mul(e,d[i])):t;}if(pos(M)){leaves++;maxdepth=Math.max(maxdepth,depth)}else{if(depth===14)throw Error("unclosed "+key+" "+N+":"+k);stack.push([2*N,2*k,depth+1],[2*N,2*k+1,depth+1])}}return {key,leaves,tests,maxdepth}}
const entries=Object.entries(tail.loewner_envelopes),out=[];for(const [key,row] of entries.slice(from,to)){try{out.push(check(key,row))}catch(e){out.push({key,error:String(e)});break}}return {from,to,results:out,geometry:gcache.size,pointCount:points.size}
}

export {loewner};
