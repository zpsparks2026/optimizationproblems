// Run: node verify.cjs ../COMMUTING_FRONTIER/EXACT_RESULT.json
const fs=require('node:fs');
function verify(original){
 const D=1n<<256n,N=128, one=[D,D],zero=[0n,0n];
 const assert=(b,s)=>{if(!b)throw Error(s)};
 const floor=(a,b)=>{assert(b>0n,"denominator");return a>=0n?a/b:-((-a+b-1n)/b)},ceil=(a,b)=>-floor(-a,b);
 const rat=(a,b=1n)=>[floor(BigInt(a)*D,BigInt(b)),ceil(BigInt(a)*D,BigInt(b))];
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
 const scale=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k];
 const div=(a,k)=>[floor(a[0],k),ceil(a[1],k)];
 const mul=(a,b)=>{const v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(v[0],D),ceil(v[3],D)]};
 const sq=a=>{let l=a[0]*a[0],h=a[1]*a[1];if(l>h)[l,h]=[h,l];return [a[0]<=0n&&a[1]>=0n?0n:floor(l,D),ceil(h,D)]};
 const recip=a=>{assert(a[0]>0n,"reciprocal");return [floor(D*D,a[1]),ceil(D*D,a[0])]};
 const sqrtInt=a=>{assert(a>=0n,"sqrt");if(a<2n)return a;let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));while(true){let y=(x+a/x)/2n;if(y>=x)return x;x=y}};
 const sqrt=a=>{assert(a[1]>=0n,"sqrt upper");let l=sqrtInt((a[0]>0n?a[0]:0n)*D),u=sqrtInt(a[1]*D);return [l,u*u===a[1]*D?u:u+1n]};
 const power=(a,n)=>{let r=one;for(let k=0;k<n;k++)r=mul(r,a);return r};
 const fac=n=>{let r=1n;for(let k=2;k<=n;k++)r*=BigInt(k);return r};
 const df=n=>{let r=1n;for(let k=n;k>0;k-=2)r*=BigInt(k);return r};
 // Machin identity with independently rounded alternating brackets.
 function at(q,m){let s=zero;for(let j=0;j<m;j++){const z=rat(1n,BigInt(2*j+1)*BigInt(q)**BigInt(2*j+1));s=add(s,j%2?neg(z):z)}let e=rat(1n,BigInt(2*m+1)*BigInt(q)**BigInt(2*m+1));return m%2?[s[0]-e[1],s[1]+e[1]]:[s[0],s[1]+e[1]]}
 const pi=sub(scale(at(5,64),16n),scale(at(239,32),4n));assert(pi[0]>rat(314159,100000)[1]&&pi[1]<rat(314160,100000)[0],"pi");
 const eta=rat(51,100),kap=rat(7,10),lam=rat(31,500);
 const tail=mul(power(eta,N),rat(100,49));
 const weights=[one];for(let j=1;j<N;j++)weights.push(mul(weights[j-1],mul(eta,rat(2*j-1,2*j))));
 const zcache=new Map(),acache=new Map();
 // beta-integral recurrence, with pi removed for odd h.
 function z0(c,h){const k=c+","+h;if(zcache.has(k))return zcache.get(k);let v;if(c>0)v=mul(z0(c-1,h),rat(2*c-1,2*c+h+1));else if(h===0)v=one;else if(h===1)v=rat(1,4);else v=mul(z0(0,h-2),rat(h,h+1));zcache.set(k,v);return v}
 function angular(c,h,oblate){const k=c+","+h+","+oblate;if(acache.has(k))return acache.get(k);let v;if(!oblate)v=z0(c,h);else{v=zero;for(let j=0;j<N;j++)v=add(v,mul(weights[j],z0(c+j,h)));v=[v[0],v[1]+tail[1]]}acache.set(k,v);return v}
 const H=[[1n],[0n,1n]];for(let n=2;n<=21;n++){let a=[0n,...H[n-1]];for(let i=0;i<H[n-2].length;i++)a[i]-=BigInt(n-1)*H[n-2][i];H.push(a)}
 const entries={u:[[1,0,0,1,one,true],[0,1,0,1,one,true],[0,0,1,0,kap,true]],t:[[1,0,1,0,kap,true],[0,1,1,0,kap,true],[0,0,0,1,neg(one),true]],p:[[0,1,0,0,neg(one),false],[1,0,0,0,one,false]]};
 const cache=new Map();
 function moment(f,i,p,q,r){let key=[f,i,p,q,r].join(",");if(cache.has(key))return cache.get(key);const [ap,aq,ar,hh,k,b]=entries[f][i];let a=p+ap,c=q+aq,z=r+ar,h=p+q+hh,n=p+q+r;if(a%2||c%2||z%2)return zero;assert(h%2===(f==="u"?0:1)&&n%2===(f==="t"?0:1),"parity");
 let az=rat(df(a-1)*df(c-1),df(a+c));let v=scale(mul(mul(k,az),angular(z/2,h,b)),df(n+1));cache.set(key,v);return v}
 const factor={u:scale(recip(pi),2n),t:sq(pi),p:scale(pi,2n)};
 function coeff(f,n){let total=zero;for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++){let c=n-a-b;for(let i=0;i<entries[f].length;i++){let [ap,aq,ar]=entries[f][i];if((a+ap)%2||(b+aq)%2||(c+ar)%2)continue;let m=zero;for(let p=0;p<=a;p++)if(H[a][p])for(let q=0;q<=b;q++)if(H[b][q])for(let r=0;r<=c;r++)if(H[c][r])m=add(m,scale(moment(f,i,p,q,r),H[a][p]*H[b][q]*H[c][r]));total=add(total,div(sq(m),fac(a)*fac(b)*fac(c)))}}return mul(total,factor[f])}
 const cs={u:{},t:{},p:{}},originalD=BigInt(original.scale);let enclosed=0;
 for(const f of ["u","t","p"]){let sum=0n;for(let n=f==="t"?0:1;n<=21;n+=2){let c=coeff(f,n);let [l,h]=original.coefficients[f][n].map(BigInt);assert(c[0]>=0n&&c[0]*originalD>=l*D&&c[1]*originalD<=h*D,"original interval "+f+n);enclosed++;let low=floor(c[0]*10n**15n,D);cs[f][n]=rat(low,10n**15n);sum+=cs[f][n][1]}assert(sum<D,"Parseval diagnostic")}
 // Reconstruct the scalar guarantee directly from independently derived coefficients.
 function exp(a){let term=one,s=one;for(let k=1;k<=17;k++){term=div(mul(term,a),BigInt(k));s=add(s,k%2?neg(term):term)}let e=div(mul(term,a),18n);return [s[0],s[1]+e[1]]}
 function poly(f,x){let s=zero;for(let [n,v] of Object.entries(cs[f]))s=add(s,mul(v,power(x,+n)));return s}
 const alpha=rat(6257,10000);
 function numerator(x){let z=div(sub(scale(x,3n),one),2n);z=[z[0]<0n?0n:z[0],z[1]>D?D:z[1]];let C=exp(mul(lam,sub(one,z)));let sine=sqrt(sub(one,exp(scale(mul(lam,z),2n))));return add(one,add(mul(sq(C),poly("u",x)),mul(mul(C,sine),add(poly("t",x),poly("p",x)))))}
 // x=(1+2i/2^k)/3. All lower factors are mathematically increasing on x>=1/3.
 const stack=[[0n,1n,1n]];let cells=0,min=null;
 while(stack.length){const [a,b,q]=stack.pop();let x=rat(q+2n*a,3n*q),y=rat(q+2n*b,3n*q);let g=sub(numerator(x),mul(alpha,add(one,scale(y,3n))))[0];if(g>=0n){cells++;min=min===null||g<min?g:min;continue}assert(q<1n<<26n,"subdivision limit");stack.push([2n*a,a+b,2n*q],[a+b,2n*b,2n*q])}
 let c2=exp(scale(lam,2n)),middle=sub(add(one,mul(c2,poly("u",rat(1,3)))),scale(alpha,2n));
 let base=div(add(one,c2),2n),low0=sub(base,alpha),low1=sub(add(base,mul(mul(c2,cs.u[1]),rat(1,5))),mul(alpha,rat(8,5)));
 let pos0=sub(c2,alpha),pos1=sub(c2,rat(1,3));
 assert([middle,low0,low1,pos0,pos1].every(x=>x[0]>0n),"scalar endpoints");
 assert(sub(add(one,mul(lam,rat(3,2))),scale(alpha,3n))[1]<0n,"middle slope");
 // Reject a false higher bound at the exact boundary via original upper and remaining Parseval mass.
 let up=zero,known=zero;for(const [n,pair] of Object.entries(original.coefficients.u)){const [l,h]=pair.map(BigInt);up=add(up,mul(rat(h,originalD),power(rat(1,3),+n)));known=add(known,rat(l,originalD))}
 up=add(up,mul(sub(one,known),power(rat(1,3),23)));let boundary=div(add(one,mul(c2,up)),2n);assert(boundary[1]<rat(62571,100000)[0],"overshoot control");
 return {scale:D.toString(),binomialTerms:N,coefficientsEnclosed:enclosed,uniqueMoments:cache.size,uniqueBeta:zcache.size,cells,minMarginFloor1e15:floor(min*10n**15n,D).toString(),middleMarginFloor1e15:floor(middle[0]*10n**15n,D).toString(),overshootRejected:true,coefficientLower:Object.fromEntries(Object.entries(cs).map(([f,v])=>[f,Object.fromEntries(Object.entries(v).map(([n,p])=>[n,ceil(p[0]*10n**15n,D).toString()]))])),scope:"Independent outward BigInt Hermite recurrence and complete conditional scalar replay. No native/kernel execution."};
}
console.log(JSON.stringify(verify(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));
