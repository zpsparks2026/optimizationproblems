function checker(){
const assert=(v,m)=>{if(!v)throw Error(m)};
let counts={profile:0,tail:0,radial:0,grade_edges:0,flow:0,row_norm:0,negative:0,dual:0,extension:0};
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let z=a%b;a=b;b=z}return a||1n};
const R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return [a/d,b/d]};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>R(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),le=(a,b)=>a[0]*b[1]<=b[0]*a[1],eq=(a,b)=>le(a,b)&&le(b,a);
const one=R(1),zero=R(0);const w=j=>{let t=R(1,2n*4n**BigInt(j)),d=add(one,sq(t));return [div(mul(R(2),t),d),div(sub(one,sq(t)),d)]};
for(let n=4;n<=50;n++){
 let prod=one, bs=Array(n+1).fill(zero);
 for(let j=n-1;j>=1;j--){let [a,s]=w(j);assert(eq(add(sq(a),sq(s)),one),"pythagorean");assert(le(a,R(1,4n**BigInt(j)))&&le(R(63,65),s),"profile");counts.profile+=3;prod=mul(prod,sq(s));bs[j]=sub(one,prod)}
 let eps=R(1,2n**BigInt(n));for(let j=1;j<n;j++){let [a]=w(j);let d=sub(a,eps);if(!le(d,zero))assert(le(sq(d),mul(sq(R(4*n,n-j)),bs[j+1])),"tail");counts.tail++}
 assert(le(sq(R(n)),mul(sq(R(8*n)),bs[1])),"power");counts.tail++;
 let tp=one,sum=zero;
 for(let j=1;j<n;j++){let[a,s]=w(j);sum=add(sum,mul(mul(sq(a),tp),R(64n**BigInt(j),9n**BigInt(j))));tp=mul(tp,sq(s))}
 assert(le(sum,R(4,5))&&le(R(3n**BigInt(n-1),8n**BigInt(n-1)),eps),"radial");counts.radial+=2;
}
const mod=1009;const f=x=>((x%mod)+mod)%mod;const pow=(x,k)=>{let r=1;for(;k;k>>=1,x=f(x*x))if(k&1)r=f(r*x);return r};const fp=a=>{let v=Number(a[1]%1009n);assert(v!==0,"bad denominator");return f(Number(a[0]%1009n)*pow(v,mod-2))};
function graph(n,h){
 let grades=[[{j:1,word:[],x:zero,inc:zero}]], edges=[];
 for(let k=0;k<h;k++){
 let next=[],es=[];
 for(let p=0;p<grades[k].length;p++){let v=grades[k][p],j=v.j;if(j===n){assert(eq(v.inc,R(-1)),"leaf");counts.flow++;continue}
 let [a,s]=w(j),x=v.x;
 let reset=j<=2?div(add(R(n),x),R(2)):zero;
 let forward=j===1?sub(add(one,x),reset):R(j-n);
 assert(eq(sub(add(reset,forward),v.inc),one),"divergence");counts.flow++;
 assert(le(sq(div(reset,a)),sq(R(17*n)))&&le(sq(div(forward,s)),sq(R(2*n)))&&le(add(sq(div(reset,a)),sq(div(forward,s))),sq(R(18*n))),"norm");counts.row_norm++;
 let kids=[{j:1,word:[j,...v.word],x:reset,inc:reset},{j:j+1,word:v.word,x,inc:forward}];
 for(let z=0;z<2;z++){let u=kids[z],q=next.length;assert(u.j-1+u.word.reduce((x,y)=>x+y,0)===k+1,"grade");counts.grade_edges++;next.push(u);es.push({p,q,w:z===0?a:s,d:div(z===0?reset:forward,z===0?a:s)})}
 }
 assert(new Set(next.map(v=>`${v.j}:${v.word.join(",")}`)).size===next.length,"collision");grades.push(next);edges.push(es);
 }
 return {grades,edges}
}
for(let n=3;n<=9;n++)graph(n,10);
let [a,s]=w(1);assert(eq(div(one,add(one,add(div(a,s),div(s,a)))),R(1008,5233)),"reverse-edge lower bound");counts.negative++;
// Independent full-matrix dual pairing and extension identity over a prime field. No norm claims in finite field.
let seed=1729;const rand=()=>{seed=(seed*48271)%2147483647;return seed%mod};
const mat=(r,c,fn=()=>0)=>Array.from({length:r},(_,i)=>Array.from({length:c},(_,j)=>fn(i,j)));
const tr=A=>A.reduce((v,r,i)=>f(v+r[i]),0);
const T=A=>mat(A[0].length,A.length,(i,j)=>A[j][i]);
const MM=(A,B)=>mat(A.length,B[0].length,(i,j)=>A[i].reduce((v,x,k)=>f(v+x*B[k][j]),0));
const minus=(A,B)=>mat(A.length,A[0].length,(i,j)=>f(A[i][j]-B[i][j]));
const plus=(A,B)=>mat(A.length,A[0].length,(i,j)=>f(A[i][j]+B[i][j]));
const eqm=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j]));
for(let n=3;n<=6;n++)for(let m=1;m<=5;m++){
 let {grades,edges}=graph(n,m+1),V=edges.map((es,k)=>{let A=mat(grades[k+1].length,grades[k].length);for(let e of es)A[e.q][e.p]=fp(e.w);return A});
 let D=V.map(A=>mat(A[0].length,A.length,rand)),Y=grades.slice(0,m+1).map(G=>mat(G.length,G.length,rand));
 let lhs=0,rhs=0,bad=0;
 for(let k=0;k<=m;k++){
 let A=MM(D[k],V[k]);if(k>0)A=minus(A,MM(V[k-1],D[k-1]));lhs=f(lhs+tr(MM(T(Y[k]),A)));
 let B=MM(V[k],T(Y[k]));if(k<m)B=minus(B,MM(T(Y[k+1]),V[k]));rhs=f(rhs+tr(MM(B,D[k])));
 let Bbad=MM(V[k],T(Y[k]));bad=f(bad+tr(MM(Bbad,D[k])));
 let F=MM(D[k],V[k]),P=MM(T(V[k]),V[k]),Q=minus(mat(V[k].length,V[k].length,(i,j)=>i===j?1:0),MM(V[k],T(V[k]))),Z=MM(D[k],Q),G=plus(MM(F,T(V[k])),Z);
 assert(eqm(F,MM(F,P))&&eqm(G,D[k]),"extension reconstruction");
 assert(eqm(MM(G,T(G)),plus(MM(F,T(F)),MM(Z,T(Z)))),"orthogonal extension");
 counts.extension+=2;
 }
 assert(lhs===rhs,"dual pairing");counts.dual++;if(m>=1){assert(lhs!==bad,"missing adjacent dual term");counts.negative++}
}
return counts;
}
console.log(JSON.stringify(checker(),null,2));
