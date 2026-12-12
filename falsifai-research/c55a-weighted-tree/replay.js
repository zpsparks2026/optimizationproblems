function run55(){
const S=10n**45n, N=101,J=90;
const ceil=(a,b)=>(a+b-1n)/b;
const I=(a,b=1n)=>[a*S/b,ceil(a*S,b)];
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]], sub=(x,y)=>[x[0]-y[1],x[1]-y[0]];
const mul=(x,y)=>{if(x[0]<0n||y[0]<0n)throw Error("negative product");return [x[0]*y[0]/S,ceil(x[1]*y[1],S)]};
const div=(x,y)=>{if(x[0]<0n||y[0]<=0n)throw Error("division");return [x[0]*S/y[1],ceil(x[1]*S,y[0])]};
const sc=(x,k)=>[x[0]*k,x[1]*k];
const pow=(x,k)=>{let a=I(1n);while(k){if(k%2)a=mul(a,x);k=Math.floor(k/2);if(k)x=mul(x,x)}return a};
const exp=(x)=>{if(x[0]<0n||x[1]>4n*S)throw Error("exp domain");let a=I(1n),t=a;for(let k=1;k<=100;k++){t=div(mul(t,x),I(BigInt(k)));a=add(a,t)}let tail=div(mul(t,x),I(101n));return [a[0],a[1]+2n*tail[1]]};
const dec=(str)=>{let [a,b=""]=str.split(".");return I(BigInt(a+b),10n**BigInt(b.length))};
const fmt=x=>{let neg=x<0n;if(neg)x=-x;return (neg?"-":"")+x/S+"."+String(x%S).padStart(45,"0")};
const fp=x=>x.map(fmt);
const poly=()=>Array(Math.floor(N/4)+1).fill(0n);
let T=Array.from({length:N+1},poly),M=Array.from({length:N},poly),D=Array.from({length:N},poly);
T[1][0]=1n;M[0][0]=1n;
const con=(out,a,b,k=1n)=>{for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j+i<out.length;j++)if(b[j])out[i+j]+=k*a[i]*b[j]};
for(let n=1;n<N;n++){
  for(let d=1;d<=n;d+=2)if(n%d===0){let k=n/d;for(let i=0;i*k<D[n].length;i++)D[n][i*k]+=BigInt(d)*T[d][i]}
  for(let k=1;k<=n;k++)con(M[n],D[k],M[n-k]);
  M[n]=M[n].map(v=>{if(v%BigInt(n))throw Error("nonintegral multiset");return v/BigInt(n)});
  if(n>=4&&n%2===0){let pair=poly();for(let k=1;k<n;k+=2)con(pair,T[k],T[n-k]);for(let i=0;i*2<pair.length;i++)pair[2*i]+=T[n/2][i];for(let i=0;i+1<pair.length;i++){if(pair[i]%2n)throw Error("nonintegral pair");let a=M[n][i]-pair[i]/2n;if(a<0n)throw Error("negative count");T[n+1][i+1]=a}}
}
if(T[1][0]!==1n||T[5][1]!==1n||T[7][1]!==1n||T[9][1]!==1n||T[9][2]!==1n)throw Error("small controls");
const sum=(a)=>a.reduce(add,I(0n));
const evalT=(z,A)=>{let v=I(0n);for(let n=N;n>=1;n--){let row=I(0n);for(let i=T[n].length-1;i>=0;i--)row=add(mul(row,A),I(T[n][i]));v=mul(z,add(v,row))}return v};
const r=dec("0.69"),one=I(1n),two=I(2n);
function verify(g,ys,mode="tight"){
let gamma=dec(g),q=sub(one,div(one,exp(div(one,gamma)))),a=div(one,mul(gamma,q));
let round=x=>ceil(x[1],10n**15n)*10n**15n+10n**15n;
let z0=round(q),a0=round(a),z=[z0,z0],A=[a0,a0],y=dec(ys);
if(z[0]<=q[1]||A[0]<=a[1]||mul(pow(z,4),A)[1]>=pow(r,4)[0])throw Error("premise");
let terms={},low={};for(let j=2;j<=J;j++){let v=evalT(pow(z,j),pow(A,j));low[j]=v;terms[j]=add(v,[0n,mul(y,pow(r,(j-1)*(N+2)))[1]])}
let even=[],odd=[];for(let j=2;j<=J;j++)(j%2?odd:even).push(div(terms[j],I(BigInt(j))));
let tail=(k)=>div(mul(terms[2],pow(r,k-2)),mul(I(BigInt(k)),sub(one,pow(r,2))));
let E=add(sum(even),[0n,tail(J+2)[1]]),O=add(sum(odd),[0n,tail(J+1)[1]]);
let cosh=(x)=>div(add(exp(x),div(one,exp(x))),two);
let phi=mul(z,add(one,mul(A,sub(sub(mul(exp(E),cosh(add(y,O))),one),div(add(pow(y,2),terms[2]),two)))));
let m=sub(y,phi);
return {gamma:g,y:ys,z:fmt(z0),A:fmt(a0),margin:fp(m),pass:m[0]>0n,q:fp(q),requiredA:fp(a),r:"0.69"};
}
let results=[];for(let g of ["1.047766084","1.0477660839","1.0477660838","1.0477660837","1.0477660836","1.0477660835","1.0477660834","1.0477660833","1.0477660832","1.0477660831","1.047766083"]){results.push(verify(g,"1.2390251"))}
return {N,J,scale:S.toString(),counts:T.map(a=>a.map(String)),results};
}
console.log(JSON.stringify(run55(),null,2));
