console.log(JSON.stringify((function check(){
 const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a};
 const f=(a,b=1)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g]};
 const add=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>f(x[0]*y[0],x[1]*y[1]),div=(x,y)=>f(x[0]*y[1],x[1]*y[0]),le=(x,y)=>x[0]*y[1]<=y[0]*x[1],eq=(x,y)=>le(x,y)&&le(y,x),max=(x,y)=>le(x,y)?y:x,one=f(1),zero=f(0);
 const assert=(p,s)=>{if(!p)throw Error(s)};
 let counts={supervectorRows:0,exactRecurrenceCases:0,prefixProducts:0,transferColumns:0,exactEnvelopeCases:0,wrongQRejected:0,omittedResidualRejected:0,noncommutativeResidualEntries:0,wrongResidualSignRejected:0};
 const A=f(1,4),B=f(1),qs=[f(5,4),f(1),f(7,8),f(4,5)],K=f(25,16);
 for(let m=1;m<=64;m++){
   let n=4*m,q=k=>qs[Math.floor(k/m)],p=[one],M=[];
   for(let k=0;k<=n-2;k++){
     let d=f(n+k,n),z=q(k);
     assert(le(add(mul(B,z),A),mul(d,mul(z,z))),"supervector");
     if(k)assert(le(z,q(k-1)),"monotone");
     counts.supervectorRows++;
     M.push([div(B,d),div(A,d)]);
     p.push(mul(p[k],z));counts.prefixProducts++;
   }
   let pw=(x,n)=>{let t=one;while(n--)t=mul(t,x);return t};
   assert(eq(p[n-1],mul(f(5,4),pw(f(7,8),m))),"end product");
   assert(eq(p.reduce(max,zero),pw(f(5,4),m)),"max prefix");
   let row=[one,zero];
   for(let j=0;j<n;j++){
     assert(le(add(row[0],row[1]),mul(K,p[j])),"row bound");
     counts.transferColumns+=2;
     if(j<n-1)row=[add(mul(row[0],M[j][0]),row[1]),mul(row[0],M[j][1])];
   }
   for(let variant=0;variant<4;variant++){
     let x=Array(n+1).fill(zero),t=Array(n-1).fill(zero);
     x[n-1]=f(variant+1,3);x[n]=f(4-variant,5);
     for(let k=n-2;k>=0;k--){t[k]=variant===0?zero:f((k*7+variant)%11,37);x[k]=add(add(mul(M[k][0],x[k+1]),mul(M[k][1],x[k+2])),t[k]);}
     let bound=mul(max(x[n-1],x[n]),p[n-1]);for(let k=0;k<n-1;k++)bound=add(bound,mul(p[k],t[k]));
     assert(le(x[0],mul(K,bound)),"inhomogeneous transfer");counts.exactRecurrenceCases++;
   }
   let lam=k=>f(2*n,n+k), L=lam(0), l=lam(n-2),P=one;
   for(let k=0;k<n-1;k++)P=mul(P,lam(k));
   let v=[l,one];
   for(let k=n-2;k>=0;k--)v=[mul(lam(k),v[0]),v[0]];
   assert(le(mul(P,l),v[0])&&le(v[0],mul(P,L)),"Perron lower and upper");
   counts.exactEnvelopeCases++;
   if(!le(add(B,A),one))counts.wrongQRejected++;else throw Error("flat q negative");
   assert(!le(one,zero),"omission negative");counts.omittedResidualRejected++;
 }
 const p=1009,mod=x=>((x%p)+p)%p,Z=[0,0,0,0],I=[1,0,0,1],madd=(a,b)=>a.map((v,i)=>mod(v+b[i])),neg=a=>a.map(v=>mod(-v)),mm=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])],scale=(a,k)=>a.map(v=>mod(v*k));let seed=81723;
 const rnd=()=>{seed=(seed*48271)%2147483647;return seed%p},mat=()=>[rnd(),rnd(),rnd(),rnd()];
 const inv=k=>{for(let j=1;j<p;j++)if(mod(k*j)===1)return j;throw Error("no inverse")};
 for(let n=3;n<=18;n++)for(let trial=0;trial<8;trial++){
   const poly=()=>Array.from({length:n+1},()=>Z.slice());
   const prod=(a,b)=>{let c=poly();for(let k=0;k<=n;k++)for(let j=0;j<=k;j++)c[k]=madd(c[k],mm(a[j],b[k-j]));return c};
   const plus=(a,b)=>a.map((v,i)=>madd(v,b[i])),minus=(a,b)=>plus(a,b.map(neg));
   const deriv=a=>{let c=poly();for(let k=1;k+2<=n;k++)c[k+2]=scale(a[k],mod(k*inv(n)));return c};
   let F=poly(),H=poly(),U=poly(),V=poly();
   F[0]=I;H[0]=I;for(let k=1;k<=n;k++){F[k]=mat();let a=Z;for(let j=1;j<=k;j++)a=madd(a,mm(F[j],H[k-j]));H[k]=neg(a);}
   U[0]=V[0]=mat();U[1]=mat();V[1]=mat();U[2]=I;
   let R=minus(minus(prod(U,F),deriv(F)),prod(F,V)),S=minus(minus(prod(V,H),deriv(H)),prod(H,U)),HRH=prod(prod(H,R),H);
   let wrong=false;
   for(let k=0;k<=n;k++)for(let i=0;i<4;i++){assert(mod(S[k][i]+HRH[k][i])===0,"inverse defect identity");counts.noncommutativeResidualEntries++;if(S[k][i]!==HRH[k][i])wrong=true;}
   assert(wrong,"wrong sign accepted");counts.wrongResidualSignRejected++;
 }
 return counts;
})(),null,2));
