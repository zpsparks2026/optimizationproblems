"use strict";
function run(){
 let checks={normal_form_identities:0,projection_matching_identities:0,inverse_identities:0,coefficient_comparisons:0,rational_radius_checks:0,negative_controls_rejected:0};
 for(let n=4;n<=20;n++){
  let N=BigInt(n),m=n+2,arm=j=>j+m+1,dim=2*m+2;
  const M=()=>new Map();
  function put(X,d,i,j,a,b,c){if(d>n||!c)return;let k=[d,i,j,a,b].join(","),v=(X.get(k)||0n)+c;if(v)X.set(k,v);else X.delete(k)}
  function terms(X){return [...X].map(([k,c])=>[...k.split(",").map(Number),c])}
  function atom(d,i,j,a=0,b=0,c=1n){let X=M();put(X,d,i,j,a,b,c);return X}
  function add(...Xs){let X=M();for(let Y of Xs)for(let e of terms(Y))put(X,...e);return X}
  function scale(X,c){let Y=M();for(let [d,i,j,a,b,v]of terms(X))put(Y,d,i,j,a,b,c*v);return Y}
  function mv(X,dd,rr,cc,c=1n){let Y=M();for(let [d,i,j,a,b,v]of terms(X))put(Y,d+dd,rr===null?i:rr,cc===null?j:cc,a,b,c*v);return Y}
  function mul(X,Y){let Z=M(),by=new Map();for(let e of terms(Y)){let i=e[1];if(!by.has(i))by.set(i,[]);by.get(i).push(e)}for(let [d,i,j,a,b,c]of terms(X))for(let [e,k,l,f,g,h]of by.get(j)||[]){let q=Math.min(b,f);put(Z,d+e,i,l,a+f-q,b+g-q,c*h)}return Z}
  function delta(X){let Y=M();for(let[d,i,j,a,b,c]of terms(X))put(Y,d+2,i,j,a,b,N*BigInt(d)*c);return Y}
  function equal(X,Y,cat){let keys=new Set([...X.keys(),...Y.keys()]);for(let k of keys){if((X.get(k)||0n)!==(Y.get(k)||0n))throw Error("mismatch n="+n+" "+cat+" "+k)}checks[cat]++;checks.coefficient_comparisons+=keys.size}
  function reject(X,Y){if(!add(X,scale(Y,-1n)).size)throw Error("negative accepted");checks.negative_controls_rejected++}
  let I=M(),U=M(),Ic=atom(0,0,0);for(let i=0;i<dim;i++)put(I,0,i,i,0,0,1n);for(let j=-m;j<m;j++)put(U,0,arm(j+1),arm(j),0,0,1n);
  function make(l,r,alpha){
   let L=atom(0,0,0,...l),R=atom(0,0,0,...r),P=mul(L,R),Pa=add(P,scale(Ic,alpha));
   let zL=mv(L,1,0,arm(-1),-N),zR=mv(R,1,arm(0),0,N);
   let A=add(U,zL,zR,mv(Ic,2,0,0,alpha*N*N));
   let a=M(),b=M(),aj=mv(R,1,arm(-1),0,-N),bk=mv(L,1,0,arm(0),N);
   for(let j=1;2*j-1<=n;j++){
    a=add(a,aj);aj=add(mv(mul(aj,Pa),2,arm(-j-1),0,N*N),mv(delta(aj),0,arm(-j-1),0));
   }
   for(let k=0;2*k+1<=n;k++){
    b=add(b,bk);bk=add(mv(mul(Pa,bk),2,0,arm(k+1),N*N),mv(delta(bk),0,0,arm(k+1),-1n));
   }
   let H=add(a,scale(b,-1n)),G=add(I,H),inv=add(I,scale(H,-1n),mul(H,H)),T=add(U,scale(mul(zR,b),-1n)),normal=add(T,mv(Pa,2,0,0,N*N));
   equal(add(mul(A,G),scale(delta(G),-1n)),mul(G,normal),"normal_form_identities");
   equal(mul(G,inv),I,"inverse_identities");equal(mul(inv,G),I,"inverse_identities");
   return {A,G,inv,T,P,a,b};
  }
  let v=make([1,0],[0,1],0n),w=make([0,0],[0,0],0n);
  make([2,0],[0,1],1n);make([0,2],[1,0],-2n);
  equal(v.T,w.T,"projection_matching_identities");
  let Q=add(Ic,scale(v.P,-1n)),zQ=mv(Q,2,0,0,N*N),F=mul(v.G,w.inv),Finv=mul(w.G,v.inv);
  equal(mul(F,Finv),I,"inverse_identities");equal(mul(Finv,F),I,"inverse_identities");
  let target=mul(F,w.A),left=add(mul(add(v.A,zQ),F),scale(delta(F),-1n));equal(left,target,"projection_matching_identities");
  reject(add(mul(add(v.A,mv(Ic,2,0,0,N*N)),F),scale(delta(F),-1n)),target);
  reject(mul(add(v.A,zQ),F),target);
  reject(add(mul(v.A,F),scale(delta(F),-1n)),target);
  let den=4n*N,denN=den**N;
  for(let [X,num,dn]of [[v.a,2n,7n],[v.b,4n,15n],[w.a,2n,7n],[w.b,4n,15n]]){
   let sum=0n;for(let [d,i,j,a,b,c]of terms(X))sum+=(c<0n?-c:c)*den**BigInt(n-d);
   if(sum*dn>num*denN)throw Error("radius");checks.rational_radius_checks++;
  }
 }
 return checks;
}
console.log(JSON.stringify(run(),null,2));
