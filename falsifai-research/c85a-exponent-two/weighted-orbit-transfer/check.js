function checker(){
const p=1009,mod=x=>((x%p)+p)%p,inv=x=>{let y=1;for(let i=0;i<p-2;i++)y=mod(y*x);return y;},key=(j,w)=>j+":"+w.join(","),parse=x=>{let [j,w]=x.split(":");return [+j,w?w.split(",").map(Number):[]]},grade=x=>{let [j,w]=parse(x);return j-1+w.reduce((a,b)=>a+b,0)},out={graphCases:0,markerPairs:0,commutatorEntries:0,gramEntries:0,gradeSeparation:0,survivalChecks:0,weightedChecks:0,negativeControls:0};
function assert(x,m){if(!x)throw Error(m)}
function graph(n,m,l,graded,seed){
let levels=[[key(1,[])]],a=[0],s=[0];for(let j=1;j<n;j++){let z=2*4**j%p,den=inv(mod(z*z+1));a[j]=mod(2*z*den);s[j]=mod((z*z-1)*den);assert(mod(a[j]*a[j]+s[j]*s[j])===1,"weight")}
function kids(x){let[j,w]=parse(x);return j<n?[[key(1,[j,...w]),a[j]],[key(j+1,w),s[j]]]:[]}
function parent(x){let[j,w]=parse(x);return j>1?[key(j-1,w),s[j-1]]:w.length?[key(w[0],w.slice(1)),a[w[0]]]:null}
for(let k=0;k<=m;k++)levels.push(levels[k].flatMap(x=>kids(x).map(y=>y[0])));
let fs=levels.flat(),support=levels.slice(0,m+1).flat(),N=fs.length,k=l===1?2:1,marker=[l,...Array(m+2).fill(k)],emb=x=>{let[j,w]=parse(x);return key(j,[...w,...marker])},rootIn=key(l,marker.slice(1)),es=fs.map(emb).concat(rootIn),idx=new Map(es.map((x,i)=>[x,i])),fidx=new Map(fs.map((x,i)=>[x,i]));
assert(new Set(es).size===es.length,"marker collision");for(let i=0;i<es.length;i++)for(let j=0;j<i;j++){let [u,w]=parse(es[i]),[v,z]=parse(es[j]);if(u===v){let h=0;while(h<Math.min(w.length,z.length)&&w[h]===z[h])h++;assert(h<Math.min(w.length,z.length),"prefix overlap")}out.markerPairs++}
const mat=n=>Array.from({length:n},()=>Array(n).fill(0)),mul=(A,B)=>{let C=mat(A.length);for(let i=0;i<A.length;i++)for(let k=0;k<A.length;k++)if(A[i][k])for(let j=0;j<A.length;j++)if(B[k][j])C[i][j]=mod(C[i][j]+A[i][k]*B[k][j]);return C},tr=A=>A[0].map((_,i)=>A.map(r=>r[i])),sub=(A,B)=>A.map((r,i)=>r.map((x,j)=>mod(x-B[i][j])));
let F=mat(N),V=mat(N+1),A=mat(N),B=mat(N+1);
for(let x of fs)for(let[y,v] of kids(x))if(fidx.has(y))F[fidx.get(y)][fidx.get(x)]=v;
for(let x of es)for(let[y,v] of kids(x))if(idx.has(y))V[idx.get(y)][idx.get(x)]=v;
for(let x of support)for(let y of support)if(!graded||grade(x)===grade(y)){let i=fidx.get(x),j=fidx.get(y);A[i][j]=B[i][j]=mod((i+1)*(j+2)*17+seed*13+i-j)}
assert(parent(emb(fs[0]))[0]===rootIn,"root parent");
let C=sub(mul(F,A),mul(A,F)),D=sub(mul(V,B),mul(B,V)),G=mul(D,tr(D)),H=mul(C,tr(C)),wrong=false;
for(let i=0;i<=N;i++)for(let j=0;j<=N;j++){let expected=i<N&&j<N?C[i][j]:i<N&&j===N?mod(-a[l]*A[i][0]):0;assert(D[i][j]===expected,"commutator");if(i<N&&j===N&&D[i][j]!==0)wrong=true;out.commutatorEntries++;let ge=i<N&&j<N?mod(H[i][j]+a[l]*a[l]*A[i][0]*A[j][0]):0;assert(G[i][j]===ge,"Gram");out.gramEntries++}
assert(wrong,"missing boundary negative");out.negativeControls++;
if(graded){for(let i=0;i<N;i++){assert(C[0][i]===0,"root range");if(i>0)assert(A[i][0]===0,"grade root");out.gradeSeparation++}}
out.graphCases++;
}
for(let n=3;n<=5;n++)for(let m=0;m<=4;m++)for(let l=1;l<n;l++)for(let g of [true,false])graph(n,m,l,g,n+m+l);
for(let n=3;n<=9;n++){
let ds=Array.from({length:n},(_,j)=>2n*4n**BigInt(j)),den=ds.map(d=>(d*d+1n)**2n),Q=den.slice(1).reduce((a,b)=>a*b,1n),aa=ds.map((d,j)=>4n*d*d*(j?Q/den[j]:0n)),ss=ds.map((d,j)=>(d*d-1n)**2n*(j?Q/den[j]:0n));
let T=4*n+1, S=Array.from({length:T+1},()=>Array(n+1).fill(0n)),pow=[1n];for(let j=1;j<=n;j++)S[0][j]=1n;for(let k=1;k<=T;k++){pow.push(pow[k-1]*Q);for(let j=1;j<n;j++)S[k][j]=aa[j]*S[k-1][1]+ss[j]*S[k-1][j+1]}
let b=S[n][1];
assert(b*225n<16n*pow[n],"b upper");assert(b*4225n>=256n*pow[n],"b lower");
for(let j=1;j<n;j++){let ell=n-j+1;for(let k=0;k<ell;k++){assert(S[k][j]===pow[k],"flat");out.survivalChecks++}for(let k=ell;k<T;k++){assert(S[k+1][j]*pow[n]>=Q*S[k][j]*b,"renewal ratio");out.survivalChecks++}for(let k=0;k+n<=T;k++){assert(S[k+n][j]<=S[k][j]*b,"block power");out.survivalChecks++}}
assert(S[n][1]<pow[n],"negative flat");out.negativeControls++;
}
for(let q=1;q<=16;q++)for(let w=0;w<=q;w++)for(let a=0;a<=12;a++)for(let b=0;b<=12;b++){let d=w*w*(a-b)**2+(q*q-w*w)*b*b;assert(d-(w*a-q*b)**2===2*w*(q-w)*a*b,"weighted recurrence");assert(d>=w*w*(a-b)**2,"variation");out.weightedChecks+=2;}
assert(1*1*(1-1)**2+(4-1)*1>0,"omitted leakage");out.negativeControls++;
assert(1215<7*176,"constant");out.weightedChecks++;
return out
}
console.log(JSON.stringify(checker(),null,2));
