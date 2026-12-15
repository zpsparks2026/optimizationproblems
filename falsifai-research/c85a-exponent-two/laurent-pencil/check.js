'use strict';
function check(){
 const p=1009, mod=x=>((x%p)+p)%p; let seed=20261215;
 const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%p};
 const Z=(m,n=m)=>Array.from({length:m},()=>Array(n).fill(0));
 const I=n=>Z(n).map((r,i)=>r.map((_,j)=>+(i===j)));
 const add=(a,b)=>a.map((r,i)=>r.map((x,j)=>mod(x+b[i][j])));
 const sc=(a,s)=>a.map(r=>r.map(x=>mod(x*s)));
 const sub=(a,b)=>add(a,sc(b,-1));
 const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>mod(r.reduce((s,x,k)=>s+x*b[k][j],0))));
 const eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j]));
 const zero=a=>a.every(r=>r.every(x=>x===0));
 const invs=x=>{if(!x)throw Error("singular scalar");let a=1,t=x,k=p-2;while(k){if(k&1)a=mod(a*t);t=mod(t*t);k>>=1;}return a};
 const inv=a=>{const n=a.length,b=a.map((r,i)=>[...r,...I(n)[i]]);for(let j=0;j<n;j++){let i=j;while(i<n&&!b[i][j])i++;if(i===n)throw Error("singular");[b[i],b[j]]=[b[j],b[i]];b[j]=b[j].map(x=>mod(x*invs(b[j][j])));for(let k=0;k<n;k++)if(k!==j){let c=b[k][j];b[k]=b[k].map((x,l)=>mod(x-c*b[j][l]));}}return b.map(r=>r.slice(n))};
 const R=()=>Z(2).map(r=>r.map(rand)), put=(a,i,j,b)=>{for(let k=0;k<2;k++)for(let l=0;l<2;l++)a[2*i+k][2*j+l]=b[k][l]}, get=(a,i,j)=>a.slice(2*i,2*i+2).map(r=>r.slice(2*j,2*j+2));
 const diag=(a,n)=>{let b=Z(2*n);for(let i=0;i<n;i++)put(b,i,i,a);return b};
 const assert=(v,msg)=>{if(!v)throw Error(msg)};
 let cases=0,columns=0,entries=0,terminal=0,tail=0,forced=0,badOrder=0,badDerivative=0,badTruncation=0, rowReconstruction=0;
 for(let n=4;n<=10;n++)for(let d=2;d<n;d++)for(let trial=0;trial<12;trial++){
  let b=Array.from({length:n},R);for(;;){try{inv(b[0]);break}catch(e){b[0]=R()}}
  let A=Array.from({length:d+1},R), W=Array.from({length:d+1},R);
  let X=Z(2*n),U=Z(2*n);for(let i=0;i<n-1;i++){put(X,i+1,i,I(2));put(U,i,i+1,sc(I(2),i+1))}for(let i=0;i<n;i++)put(X,i,n-1,b[i]);
  let Xi=inv(X), powers=[I(2*n)];for(let i=1;i<d;i++)powers.push(mul(powers[i-1],Xi));
  const xp=k=>k===0?X:powers[k-1];
  let D=U,N=Z(2*n);for(let k=0;k<=d;k++){let q=mul(xp(k),diag(A[k],n));D=add(D,sc(q,n));if(k>=2)N=add(N,q)}
  let C=sub(sub(mul(D,X),mul(X,D)),I(2*n));
  for(let j=0;j<n-1;j++){for(let i=0;i<n;i++)assert(zero(get(C,i,j)),"nonlast");columns++}
  const F=[I(2),...b.slice().reverse().map(x=>sc(x,-1))];
  const pad=(a,m)=>Array.from({length:m},(_,i)=>a[i]||Z(2));
  const pmul=(a,b)=>{let c=pad([],a.length+b.length-1);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c};
  const E=pad(pmul(A,F),n+d+3), fw=pmul(F,W), wf=pmul(W,F), ED=E.map(r=>r.map(x=>x.slice?x.slice():x)); // E without correction, cloned below
  for(let i=0;i<fw.length;i++)E[i]=sub(E[i],fw[i]);
  for(let m=0;m<=n;m++)E[m+2]=add(E[m+2],sc(F[m],1-mod(m*invs(n))));
  const red=a=>{let c=pad(a,a.length).map(x=>x.map(r=>r.slice())),fi=inv(F[n]);for(let k=c.length-1;k>=n;k--){const h=mul(fi,c[k]);for(let j=0;j<=n;j++)c[k-n+j]=sub(c[k-n+j],mul(F[j],h));assert(zero(c[k]),"division")}return pad(c.slice(0,n),n)};
  const zin=a=>{let q=pad(a,n+1),h=q[0];for(let j=0;j<=n;j++)q[j]=sub(q[j],mul(F[j],h));assert(zero(q[0]),"constant");return q.slice(1)};
  const remainder=e=>zin(zin(red(e))).map(x=>sc(x,-n));
  let er=remainder(E);for(let i=0;i<n;i++){assert(eq(get(C,i,n-1),er[n-1-i]),"remainder");entries+=4}
  // Last-row, column d-1 receives just the highest inverse-power term.
  assert(eq(get(D,n-1,d-2),sc(mul(inv(b[0]),A[d]),n)),"forced highest");forced++;
  // Toeplitz tail condition C_l=sum_{i=1}^{d-l} b_i h_{l+i-1}.
  for(let l=1;l<d;l++){let s=Z(2);for(let i=1;i<=d-l;i++)s=add(s,mul(b[i-1],get(N,n-1,l+i-2)));assert(eq(s,A[l+1]),"tail convolution");tail++}
  // Independent reconstruction from the last row h_j and the companion recurrence.
  for(let i=1;i<=n;i++)for(let j=1;j<=n;j++){
    let t=Z(2);
    if(j>i){for(let k=1;k<=i;k++)t=add(t,mul(b[k-1],get(N,n-1,j-i+k-2)))}
    else{t=get(N,n-1,j+n-i-1);for(let k=i+1;k<=n;k++)t=sub(t,mul(b[k-1],get(N,n-1,j+k-i-2)))}
    assert(eq(t,get(N,i-1,j-1)),"row reconstruction");rowReconstruction++;
  }
  // Forward recurrence uniquely reconstructs the last column of D.
  let v=D.map(r=>r.slice(0,2));for(let j=1;j<n;j++){v=mul(X,v);let e=Z(2*n,2);put(e,j-1,0,I(2));v=add(v,e)}assert(eq(v,D.map(r=>r.slice(2*n-2))),"last column");terminal++;
  let wrong=E.map(x=>x.map(r=>r.slice()));for(let i=0;i<fw.length;i++)wrong[i]=add(wrong[i],sub(fw[i],wf[i]));if(remainder(wrong).some((x,i)=>!eq(x,er[i])))badOrder++;
  wrong=E.map(x=>x.map(r=>r.slice()));for(let i=0;i<=n;i++)wrong[i+2]=add(wrong[i+2],sc(F[i],mod(i*invs(n))));if(remainder(wrong).some((x,i)=>!eq(x,er[i])))badDerivative++;
  wrong=E.map(x=>x.map(r=>r.slice()));let high=pmul(Array.from({length:d},()=>Z(2)).concat([A[d]]),F);for(let i=0;i<high.length;i++)wrong[i]=sub(wrong[i],high[i]);if(remainder(wrong).some((x,i)=>!eq(x,er[i])))badTruncation++;
  cases++;
 }
 // Independent integer verification of the two-color cubic lower bound:
 let scalar=0;for(let n=4;n<=500;n++){assert(3*(n-1)*20>=9*5*n,"cubic 9/20");scalar++}
 return {prime:p,cases,nonlast_columns:columns,remainder_scalar_entries:entries,terminal_recurrences:terminal,tail_convolution_identities:tail,forced_highest_blocks:forced,wrong_order_rejected:badOrder,derivative_omission_rejected:badDerivative,highest_coefficient_omission_rejected:badTruncation,scalar,row_reconstruction:rowReconstruction};
}
console.log(JSON.stringify(check(),null,2));
