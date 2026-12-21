// Exact field checks for actual C030 terminal insertion, n=3. No external dependencies.
const result=(function run(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
const Q=(a,b=0n,d=1n)=>{a=BigInt(a);b=BigInt(b);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){a=-a;b=-b;d=-d}let g=gcd(gcd(a,b),d);return [a/g,b/g,d/g]};
const add=(x,y)=>Q(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]);
const neg=x=>Q(-x[0],-x[1],x[2]),sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>Q(x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1],x[2]*y[2]);
const inv=x=>Q(x[2]*(x[0]-x[1]),-x[2]*x[1],x[0]*(x[0]-x[1])-x[1]*x[1]),div=(x,y)=>mul(x,inv(y));
const pow=(x,k)=>{let y=Q(1);for(let i=0;i<k;i++)y=mul(y,x);return y};
const sign=x=>{let a=2n*x[0]-x[1],b=x[1];if(a===0n)return b>0n?1:b<0n?-1:0;if(b===0n||a*b>0n)return a>0n?1:-1;let d=a*a-5n*b*b;return d>0n?(a>0n?1:-1):(b>0n?1:-1)};
const eq=(x,y)=>sign(sub(x,y))===0, sum=xs=>xs.reduce(add,Q(0)),prod=(...xs)=>xs.reduce(mul,Q(1));
let checks=0,negative=0,pivots=0;const check=(x,label)=>{if(!x)throw Error(label);checks++};const reject=(x,label)=>{if(x)throw Error("negative control passed "+label);negative++};
const t=Q(0,1),n=Q(3),a=Q(2,0,3),b=Q(3,0,4),c=Q(1,0,3),d=Q(1,0,4),one=Q(1),zero=Q(0);
const choose=(n,k)=>{let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return Q(z)};
check(eq(add(t,pow(t,2)),one),"golden identity");
let M=[one];
const coeff=(k,j)=>prod(choose(k,j),pow(n,k-j),add(mul(t,pow(b,j)),mul(pow(t,2),pow(d,j))));
for(let k=1;k<=3;k++){let r=coeff(k,k);check(sign(sub(one,r))>0,"terminal pivot");let m=div(sum(Array.from({length:k},(_,j)=>mul(coeff(k,j),M[j]))),sub(one,r));M.push(m);check(eq(m,sum(Array.from({length:k+1},(_,j)=>mul(coeff(k,j),M[j])))),"moment recurrence");}
const F=j=>sub(prod(Q(2),b,M[j+1]),prod(d,b,M[j+2]));
const F0=F(0),F1=F(1),A0=sub(one,mul(a,t)),H0=div(F0,A0),beta=div(mul(d,t),sub(one,mul(c,t))),B0=sub(one,prod(a,t,add(b,mul(a,beta))));
check(sign(A0)>0&&sign(B0)>0&&sign(beta)>0,"positive closed denominator");
const H1=div(add(prod(a,t,n,H0),F1),B0),G=mul(beta,H1),J=add(mul(d,H1),mul(c,G));
const A=[[sub(one,prod(a,t,b)),neg(prod(a,a,t)),zero],[neg(mul(d,t)),one,neg(prod(c,t,t))],[neg(d),neg(c),one]];
const rhs=[add(prod(a,t,n,H0),F1),zero,zero];let mat=A.map((r,i)=>[...r,rhs[i]]);
for(let i=0;i<3;i++){let j=i;while(j<3&&sign(mat[j][i])===0)j++;if(j===3)throw Error("singular");[mat[i],mat[j]]=[mat[j],mat[i]];let p=mat[i][i];pivots++;mat[i]=mat[i].map(z=>div(z,p));for(j=0;j<3;j++)if(j!==i){let f=mat[j][i];mat[j]=mat[j].map((z,k)=>sub(z,mul(f,mat[i][k])))}}
let sol=mat.map(r=>r[3]);for(let i=0;i<3;i++){check(eq(sol[i],[H1,G,J][i]),"independent elimination");check(eq(sum(A[i].map((z,k)=>mul(z,sol[k]))),rhs[i]),"original row");}
const H1f=div(F1,A0),K0=neg(add(prod(c,t,H0),mul(d,M[1]))),K1=neg(add(prod(div(c,a),sub(H1,F1)),mul(d,M[2]))),K1f=neg(add(prod(c,t,H1f),mul(d,M[2])));
const K1direct=neg(add(prod(c,t,sum([mul(n,H0),mul(b,H1),mul(a,G)])),mul(d,M[2])));
check(eq(K1,K1direct),"residual equation");
check(eq(F1,sub(mul(B0,H1),prod(a,t,n,H0))),"corrected affine probe");
check(sign(H1)>0&&sign(H1f)<0,"opposite signs");
const w=div(pow(t,2),sum([one,t,pow(t,2)])),K=mul(w,K0),actualZ=prod(w,div(sub(K1,mul(Q(4),K0)),Q(8))),formalZ=prod(w,div(sub(K1f,mul(Q(4),K0)),Q(8))),diff=sub(actualZ,formalZ);
check(eq(diff,Q(1716608700n,-5974811100n,68572502779n)),"closed difference");
check(sign(sub(diff,Q(-29,0,1000)))>0&&sign(sub(diff,Q(-28,0,1000)))<0,"exact rational bracket");
reject(eq(H1,H1f),"unchanged coordinate probe");reject(eq(actualZ,formalZ),"unchanged residual probe");reject(eq(mul(A[0][0],H1),rhs[0]),"omit mixed corner");
const val=x=>({exact:x.map(String),decimal:(Number(x[0])+Number(x[1])*(Math.sqrt(5)-1)/2)/Number(x[2])});
return {field:"(a+b*t)/d, t=(sqrt(5)-1)/2, t^2=1-t",checks,pivots,negative,values:Object.fromEntries(Object.entries({M1:M[1],M2:M[2],M3:M[3],F0,F1,H0,beta,A0,B0,H1,H1f,G,J,K,K1,K1f,actualZ,formalZ,diff}).map(([k,v])=>[k,val(v)]))};
})();
console.log(JSON.stringify(result,null,2));
