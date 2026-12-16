function check(){
 const p=1009,f=x=>((x%p)+p)%p,inv=x=>{if(!f(x))throw Error("zero denominator");let v=1;for(let k=p-2;k;k>>=1,x=f(x*x))if(k&1)v=f(v*x);return v},pow=(a,k)=>{let v=1;while(k--)v=f(v*a);return v},eq=(a,b)=>{if(f(a-b))throw Error("identity")};
 let counts={eigen:0,source:0,telescope:0,row:0,orthogonality:0,negative:0};
 for(let n=3;n<=12;n++){
 let a=[0],s=[0],u=[0,1],B=[0],la=[0];for(let j=1;j<n;j++){let t=inv(f(2*pow(4,j))),d=inv(f(1+t*t));a[j]=f(2*t*d);s[j]=f((1-t*t)*d);u[j+1]=f(u[j]*s[j]);}
 for(let j=1;j<=n;j++){B[j]=f(u.slice(j).reduce((v,x)=>f(v+x*x),0)*inv(f(u[j]*u[j])));if(j>1)la[j-1]=f(s[j-1]*B[j])}
 let gam=Array.from({length:n+1},(_,j)=>f(17*j*j+3));gam[1]=1;
 let beta=[0],sum=0;for(let j=1;j<n;j++){beta[j]=f((gam[j]-s[j]*gam[j+1])*inv(a[j]));sum=f(sum+u[j]*a[j]*beta[j])}eq(sum,1-u[n]*gam[n]);counts.telescope++;
 for(let z of [2,3,5,7]){
 let w=[0],q=0,b=[0],T=Array(n+1).fill(0),h=[0];
 for(let j=1;j<n;j++){w[j]=f(u[j]*a[j]*inv(pow(z,j)));q=f(q+w[j]*w[j])}
 if(!q)continue;
 for(let j=n-1;j>=1;j--){T[j]=f(T[j+1]+w[j]*w[j]*inv(q));b[j]=f(w[j]*inv(q))}
 for(let j=1;j<=n;j++)h[j]=f(pow(z,j-1)*T[j]*inv(u[j]));
 let lhs=0,rhs=0;for(let j=1;j<n;j++){eq(a[j]*b[j]+s[j]*h[j+1],z*h[j]);counts.eigen++;let c=f(B[j]*inv(a[j])*(h[j]-(j===1?0:s[j-1]*z*h[j-1])));lhs=f(lhs+b[j]*c);rhs=f(rhs+(j<n-1?T[j]:B[j]*T[j]))}
 eq(lhs,rhs*inv(f(z*q)));counts.source++;if(f(lhs-(rhs-1)*inv(f(z*q)))===0)throw Error("negative");counts.negative++;
 }
 if(n>4)continue;
 const e=(j,w)=>new Map([[j+":"+w.join(","),1]]),add=(x,y,c=1)=>{let v=new Map(x);for(let[k,z]of y){let t=f((v.get(k)||0)+c*z);if(t)v.set(k,t);else v.delete(k)}return v},scale=(x,c)=>add(new Map(),x,c),parse=k=>{let[j,w]=k.split(":");return[+j,w?w.split(",").map(Number):[]]},same=(x,y)=>x.size===y.size&&[...x].every(([k,v])=>y.get(k)===v);
 let V=x=>{let v=new Map;for(let[k,z]of x){let[j,w]=parse(k);if(j<n){v=add(v,e(1,[j,...w]),f(z*a[j]));v=add(v,e(j+1,w),f(z*s[j]))}}return v};
 let vp=(x,k)=>{while(k--)x=V(x);return x},W=(j,w)=>j===1?e(1,w):add(e(j,w),V(e(j-1,w)),-s[j-1]);
 const cache=new Map;function av(w){if(!w.length)return new Map;let key=w.join(",");if(cache.has(key))return cache.get(key);let[j,...rest]=w,v=add(scale(W(j,rest),f(B[j]*inv(a[j]))),vp(av(rest),j),beta[j]);cache.set(key,v);return v}
 function dv(j,w){return j===1?av(w):add(scale(e(j-1,w),-la[j-1]),vp(av(w),j-1),gam[j])}
 function D(x){let v=new Map;for(let[k,z]of x){let[j,w]=parse(k);v=add(v,dv(j,w),z)}return v}
 for(let w of [[],...Array.from({length:n-1},(_,j)=>[j+1])])for(let j=1;j<=n;j++){let x=e(j,w),actual=add(add(D(V(x)),V(D(x)),-1),x,-1),expected=j<n?new Map:add(scale(W(n,w),-1),vp(av(w),n),-gam[n]);if(!same(actual,expected))throw Error("row");counts.row++;if(j===n){eq([...W(n,w)].reduce((v,[k,z])=>f(v+z*(vp(av(w),n).get(k)||0)),0),0);counts.orthogonality++}}
 }
 if(55**3<=384**2)throw Error("constant");return counts
}
console.log(JSON.stringify(check(),null,2));
