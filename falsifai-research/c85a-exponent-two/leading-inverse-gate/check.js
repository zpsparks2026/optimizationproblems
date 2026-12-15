const result=(function(){
 const p=1009,mod=x=>((x%p)+p)%p,zero=()=>[0,0,0,0],eye=[1,0,0,1],add=(a,b)=>a.map((x,i)=>mod(x+b[i])),sub=(a,b)=>a.map((x,i)=>mod(x-b[i])),mul=(a,b)=>[mod(a[0]*b[0]+a[1]*b[2]),mod(a[0]*b[1]+a[1]*b[3]),mod(a[2]*b[0]+a[3]*b[2]),mod(a[2]*b[1]+a[3]*b[3])],eq=(a,b)=>a.every((v,i)=>v===b[i]),sc=(k,a)=>a.map(x=>mod(k*x));
 let seed=20261215,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%p},mat=()=>[rand(),rand(),rand(),rand()];
 const pow=(x,n)=>{let a=1;for(;n;n>>=1,x=mod(x*x))if(n&1)a=mod(a*x);return a},inv=a=>{const d=mod(a[0]*a[3]-a[1]*a[2]);return d?sc(pow(d,p-2),[a[3],-a[1],-a[2],a[0]]):null};
 const at=(a,k)=>a[k]||zero(),conv=(a,b,k)=>{let z=zero();for(let i=0;i<a.length;i++)if(k-i>=0&&k-i<b.length)z=add(z,mul(a[i],b[k-i]));return z};
 const ck=(v,msg)=>{if(!v)throw Error(msg)};
 let result={matrix_cases:0,quotient_projection_entries:0,reconstruction_entries:0,hankel_entries:0,wrong_order_rejected:0,wrong_hankel_index_rejected:0,scalar_majorants:0};
 for(let n=4;n<=16;n++)for(let k=0;k<30;k++){
   const F=[eye,...Array.from({length:n},mat)];let B=F[n],I=inv(B);while(!I){B=F[n]=mat();I=inv(B)}
   const P=Array.from({length:2*n+1},mat),R=P.map(a=>a.slice()),Q=Array.from({length:n+1},zero);
   for(let j=n;j>=0;j--){Q[j]=mul(I,R[n+j]);for(let i=0;i<=n;i++)R[i+j]=sub(R[i+j],mul(F[i],Q[j]));}
   let wrong=false;const Flo=F.slice(0,n);
   for(let j=0;j<=n;j++){
     const rhs=sub(P[n+j],conv(Flo,Q,n+j));
     ck(eq(Q[j],mul(I,rhs)),"ordered weighted projection identity");result.quotient_projection_entries+=4;
     wrong ||= !eq(Q[j],mul(rhs,I));
   }
   ck(wrong,"wrong order not rejected");result.wrong_order_rejected++;
   for(let j=0;j<=2*n;j++){
     ck(eq(P[j],add(conv(F,Q,j),R[j])),"reconstruction");
     if(j>=n)ck(eq(R[j],zero()),"degree");
     result.reconstruction_entries+=4;
   }
   const H=Array.from({length:n-2},mat);let wrongIdx=false;
   for(let l=1;l<=n-2;l++){
     let old=zero(),rev=zero(),bad=zero();
     for(let i=1;i<=n-1-l;i++)old=add(old,mul(F[n+1-i],at(H,l+i-2)));
     for(let r=2;r<=n-l;r++){
       rev=add(rev,mul(F[l+r],at(H,n-r-1)));
       bad=add(bad,mul(F[l+r],at(H,n-r)));
     }
     ck(eq(old,rev)&&eq(rev,conv(F,H,n+l-1)),"reversed row Hankel");result.hankel_entries+=4;wrongIdx ||= !eq(rev,bad);
   }
   ck(wrongIdx,"index control");result.wrong_hankel_index_rejected++;result.matrix_cases++;
 }
 for(let n=4;n<=160;n++){
   const z=1n<<BigInt(n);
   for(let j=0;j<Math.min(n,22);j++){
     const b=1n<<BigInt(j);
     if(6n*b>z)continue;
     // exact inequalities under a=3b/2^n<=1/2: multiplier <=2,
     // scalar b|lambda|<=3/2, so coefficient 5603+480 b|lambda|<=6323.
     ck(2n*(z-3n*b)>=z,"division denominator");
     ck(5603n*2n*z+960n*(z+3n*b)<=12646n*z,"scalar majorant");
     result.scalar_majorants+=2;
   }
 }
 return result;
})();
console.log(JSON.stringify(result,null,2));
