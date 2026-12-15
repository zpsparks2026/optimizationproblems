"use strict";
function checks(){
 const p=1009, mod=x=>((x%p)+p)%p;let seed=13579;const rnd=()=>{seed=(seed*48271)%2147483647;return seed%p};
 const Z=(n,m=n)=>Array.from({length:n},()=>Array(m).fill(0)), I=n=>Z(n).map((r,i)=>r.map((_,j)=>+(i===j))), R=(n,m=n)=>Z(n,m).map(r=>r.map(rnd)), add=(a,b)=>a.map((r,i)=>r.map((v,j)=>mod(v+b[i][j]))), sc=(a,s)=>a.map(r=>r.map(v=>mod(v*s))), sub=(a,b)=>add(a,sc(b,-1)), mul=(a,b)=>a.map(r=>b[0].map((_,j)=>mod(r.reduce((s,v,k)=>s+v*b[k][j],0)))), tr=a=>a[0].map((_,i)=>a.map(r=>r[i])), comm=(a,b)=>sub(mul(a,b),mul(b,a)), eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b), pow=(a,k)=>{let r=I(a.length);while(k--)r=mul(r,a);return r}, invnum=x=>{let z=1;for(let k=0;k<p-2;k++)z=mod(z*x);return z}, inv=a=>{let n=a.length,t=a.map((r,i)=>r.concat(I(n)[i]));for(let i=0;i<n;i++){let j=i;while(j<n&&!t[j][i])j++;if(j===n)return null;[t[i],t[j]]=[t[j],t[i]];t[i]=t[i].map(x=>mod(x*invnum(t[i][i])));for(j=0;j<n;j++)if(j!==i){let v=t[j][i];t[j]=t[j].map((x,k)=>mod(x-v*t[i][k]));}}return t.map(r=>r.slice(n))}, block=(a,i,j,m)=>a.slice(i*m,(i+1)*m).map(r=>r.slice(j*m,(j+1)*m));
 let out={cases:0,compression_entries:0,gram_entries:0,mobius_entries:0,polynomial_entries:0,negative_missing_leakage:0,negative_mobius_order:0,negative_polynomial_order:0};
 const ok=(a,b)=>{if(!eq(a,b))throw Error("identity failed")};
 for(let t=0;t<600;t++){
  let m=2+t%3,n=2*m,A=R(n),D=R(n),a=block(A,0,0,m),d=block(D,0,0,m),A01=block(A,0,1,m),A10=block(A,1,0,m),D01=block(D,0,1,m),D10=block(D,1,0,m);
  const e=block(comm(D,A),0,0,m),c=comm(d,a),u=mul(D01,A10),v=mul(A01,D10);
  ok(e,add(c,sub(u,v)));out.compression_entries+=m*m;
  ok(sub(block(mul(tr(A),A),0,0,m),mul(tr(a),a)),mul(tr(A10),A10));ok(sub(block(mul(A,tr(A)),0,0,m),mul(a,tr(a))),mul(A01,tr(A01)));out.gram_entries+=2*m*m;
  if(!eq(e,add(c,u)))out.negative_missing_leakage++;
  let B=R(m),E=R(m),aa=1+t%7,bb=2+t%5,cc=1+t%3,dd=11+t%13,Q=add(sc(B,cc),sc(I(m),dd)),qi=inv(Q);
  if(qi&&mod(aa*dd-bb*cc)!==0){let T=mul(add(sc(B,aa),sc(I(m),bb)),qi),P=sub(sc(I(m),aa),sc(T,cc)),F=mul(mul(P,E),qi);ok(mul(P,Q),sc(I(m),aa*dd-bb*cc));ok(comm(F,B),comm(E,T));out.mobius_entries+=2*m*m;if(!eq(comm(mul(mul(P,qi),E),B),comm(E,T)))out.negative_mobius_order++;}
  let g=Z(m),gp=Z(m),sum=Z(m),err=sub(comm(E,B),I(m)),wrong=Z(m);
  for(let k=0;k<=5;k++){let w=rnd();g=add(g,sc(pow(B,k),w));if(k){gp=add(gp,sc(pow(B,k-1),w*k));wrong=add(wrong,sc(mul(pow(B,k-1),err),w*k));for(let j=0;j<k;j++)sum=add(sum,sc(mul(mul(pow(B,j),err),pow(B,k-1-j)),w));}}
  ok(sub(comm(E,g),gp),sum);out.polynomial_entries+=m*m;
  let gpi=inv(gp);if(gpi){ok(sub(comm(mul(gpi,E),g),I(m)),mul(gpi,sum));out.polynomial_entries+=m*m;}
  if(!eq(sum,wrong))out.negative_polynomial_order++;
  out.cases++;
 }
 return out;
}
console.log(JSON.stringify(checks(),null,2));
