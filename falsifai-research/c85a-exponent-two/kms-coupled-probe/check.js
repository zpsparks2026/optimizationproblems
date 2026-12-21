// Exact same-agent controls, no external dependencies.
console.log(JSON.stringify((function run(){
const ab=x=>x<0n?-x:x, gcd=(a,b)=>{a=ab(a);b=ab(b);while(b)[a,b]=[b,a%b];return a};
const Q=(a,b=0,d=1)=>{a=BigInt(a);b=BigInt(b);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){a=-a;b=-b;d=-d}let g=gcd(gcd(a,b),d);return [a/g,b/g,d/g]};
const add=(x,y)=>Q(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]),neg=x=>Q(-x[0],-x[1],x[2]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1],x[2]*y[2]),inv=x=>Q(x[2]*(x[0]-x[1]),-x[2]*x[1],x[0]*(x[0]-x[1])-x[1]*x[1]),div=(x,y)=>mul(x,inv(y));
const sg=x=>{let a=2n*x[0]-x[1],b=x[1];if(a===0n)return b>0n?1:b<0n?-1:0;if(!b||a*b>0n)return a>0n?1:-1;return a*a>5n*b*b?(a>0n?1:-1):(b>0n?1:-1)};
const z=Q(0),one=Q(1),t=Q(0,1),a=Q(2,0,3),b=Q(3,0,4),c=Q(1,0,3),d=Q(1,0,4),s=Q(1,0,32),sum=x=>x.reduce(add,z),prod=(...x)=>x.reduce(mul,one),le=(x,y)=>sg(sub(y,x))>=0,eq=(x,y)=>sg(sub(x,y))===0,norm=x=>sum(x.map(y=>sg(y)<0?neg(y):y));
let checks=0,negative=0,pivots=0;const check=(x,m)=>{if(!x)throw Error(m);checks++},reject=(x,m)=>{if(x)throw Error(m);negative++};
const at=mul(a,t),dt=mul(d,t),ct=mul(c,t),a2t=prod(a,a,t),dta=prod(d,t,a);
const U=[s,b],V=[s,d],pmul=(p,q)=>{let r=Array(p.length+q.length-1).fill(z);p.forEach((x,i)=>q.forEach((y,j)=>r[i+j]=add(r[i+j],mul(x,y))));return r},pow=(p,k)=>{let r=[one];while(k--)r=pmul(r,p);return r},shift=(p,k)=>Array(k).fill(z).concat(p),mono=k=>shift([one],k);
const B=Q(32,0,23),Tbound=mul(Q(13,0,23),t),Jbound=add(at,div(prod(a2t,dt,B),sub(one,Tbound))),A0=sub(one,at);
check(sg(sub(Q(2,0,3),t))>0,"golden upper");check(le(add(dta?mul(dta,B):z,ct),Tbound),"tensor norm");check(sg(sub(Q(5,0,9),Jbound))>0,"J contraction");check(le(div(add(one,Jbound),A0),Q(14,0,5)),"probe norm");check(le(div(add(at,Jbound),A0),Q(232,0,129)),"difference bound");
reject(le(Q(1),Tbound),"noncontractive control");reject(eq(b,d),"equal slope control");
let results=[];
for(let m=0;m<=6;m++){
 let pairs=[];for(let i=0;i<m;i++)for(let j=0;j<m-i;j++)pairs.push([i,j]);const L=pairs.length,idx=new Map(pairs.map((p,k)=>[p.join(","),k])),tensor=()=>Array(L).fill(z),poly=()=>Array(m+1).fill(z);
 const set=(v,p,q,coef)=>{p.forEach((x,i)=>q.forEach((y,j)=>{let val=prod(coef,x,y);if(!sg(val))return;let k=idx.get([i,j].join(","));if(k===undefined)throw Error("degree overflow");v[k]=add(v[k],val)}))};
 const S=j=>{let v=tensor();for(let i=0;i<j;i++)set(v,pow(V,i),pow(U,j-1-i),one);return v};
 const T=(p,q)=>{let v=tensor();for(let i=0;i<q;i++)set(v,pow(V,i),shift(pow(U,q-1-i),p+1),dta);set(v,pow(V,q),mono(p),ct);return v};
 const K=(p,q)=>shift(pow(U,q),p+1);
 let cols=pairs.map(([p,q])=>T(p,q));for(let v of cols)check(le(norm(v),Tbound),"tensor column norm");
 let rhs=S(m);check(le(norm(rhs),B),"S norm");
 let mat=pairs.map((_,i)=>[...cols.map((v,j)=>sub(i===j?one:z,v[i])),rhs[i]]);
 for(let i=0;i<L;i++){let j=i;while(j<L&&!sg(mat[j][i]))j++;if(j===L)throw Error("singular");[mat[i],mat[j]]=[mat[j],mat[i]];let pivot=mat[i][i];pivots++;mat[i]=mat[i].map(v=>div(v,pivot));for(j=0;j<L;j++)if(j!==i&&sg(mat[j][i])){let f=mat[j][i];mat[j]=mat[j].map((v,k)=>sub(v,mul(f,mat[i][k])))}}
 let w=mat.map(row=>row[L]);for(let i=0;i<L;i++)check(eq(sub(w[i],sum(cols.map((v,j)=>mul(v[i],w[j])))),rhs[i]),"exact resolvent row");
 let jpoly=poly();jpoly[m]=one;pow(U,m).forEach((v,i)=>jpoly[i]=sub(jpoly[i],mul(at,v)));pairs.forEach(([p,q],k)=>K(p,q).forEach((v,i)=>jpoly[i]=sub(jpoly[i],prod(a2t,dt,w[k],v))));
 let corr=jpoly.map(v=>div(v,A0)),diff=corr.map((v,i)=>sub(i===m?one:z,v));check(le(norm(corr),Q(14,0,5)),"corrected polynomial norm");check(le(norm(diff),Q(232,0,129)),"correction difference norm");
 if(m===0)check(eq(corr[0],one),"constant preserved");
 if(m===1){let beta=div(dt,sub(one,ct));check(eq(jpoly[0],neg(mul(at,s))),"affine constant");check(eq(jpoly[1],sub(one,add(mul(at,b),mul(a2t,beta)))),"previous affine coefficient");reject(eq(corr[0],z)&&eq(corr[1],one),"raw insertion");}
 results.push({degree:m,tensorDimension:L,correction:corr.map(v=>v.map(String)),normBound:le(norm(corr),Q(14,0,5))})
}
return {field:"(a+b*t)/d, t^2=1-t",checks,pivots,negative,results};
})(),null,2));
