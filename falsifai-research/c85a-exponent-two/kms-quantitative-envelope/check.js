function checks(){
  const Q=(a,b=1n)=>[BigInt(a),BigInt(b)];
  const add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]];
  const neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>[a[0]*b[0],a[1]*b[1]], sq=a=>mul(a,a), le=(a,b)=>a[0]*b[1]<=b[0]*a[1], lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
  const div=(a,b)=>[a[0]*b[1],a[1]*b[0]];
  const out={row_frobenius:0,terminal_psd:0,consumption:0,uniform_cap:0,recurrences:0,negative_controls:0};
  const ck=(x,k)=>{if(!x)throw Error(k);out[k]++};
  ck(lt(add(sq(Q(39,64)),Q(39,64)),Q(1)),"uniform_cap");
  ck(le(Q(4905,256),Q(81,4)),"uniform_cap"); // consumption vector upper squared
  ck(le(Q(63,64),sq(Q(127,128))),"uniform_cap");
  for(let n=3n;n<=512n;n++){
    const den=4n*n,h=Q(1,den),one=Q(1),a=i=>Q(2n*n+i,den),c=i=>i===n?Q(0):Q(2n*n-i-1n,den);
    const H=8n*n>128n?8n*n:128n,q=Q(H-1n,H);
    ck(le(sub(one,h),sq(q)),"uniform_cap");
    ck(le(Q(63,64),sq(q)),"uniform_cap");
    ck(lt(Q(18n*n*H),Q(4096n*n*n)),"uniform_cap");
    for(let i=2n;i<n;i++){
      const p=i>2n?mul(a(i-1n),c(i-1n)):Q(0);
      const sum=add(add(sq(a(i)),sq(c(i-1n))),add(mul(a(i),c(i)),p));
      ck(le(sum,sub(one,h)),"row_frobenius");
      const ratio=div(a(i),c(i));
      ck(le(ratio,Q(3)),"consumption");
      const vlin=mul(sq(mul(Q(i),a(i+1n))),ratio);
      ck(le(vlin,sq(Q(21n*n,16))),"consumption");
      const quad=mul(sq(Q(6n*n)),mul(a(i),c(i)));
      ck(le(quad,sq(Q(3n*n))),"consumption");
      if(i+2n<=n){
        const ulin=mul(sq(Q(i)),div(mul(mul(a(i),a(i+1n)),c(i+1n)),c(i)));
        ck(le(ulin,sq(Q(3n*n,4))),"consumption");
      }
    }
    const g2=mul(a(n-1n),c(n-1n));
    const L=Q(63,64),p=Q(7,8),s=Q(3,8);
    const d1=sub(L,add(sq(p),g2)),d2=sub(L,sq(s));
    ck(le(Q(0),d1)&&le(Q(0),d2)&&le(mul(g2,sq(s)),mul(d1,d2)),"terminal_psd");
    if(n===512n){
      const p7=add(Q(3,4),Q(1,7)),s7=add(Q(1,4),Q(1,7));
      const d17=sub(Q(1),add(sq(p7),g2)),d27=sub(Q(1),sq(s7));
      ck(lt(mul(d17,d27),mul(g2,sq(s7))),"negative_controls");
      const i=n-1n;ck(lt(sq(Q(n)),mul(sq(mul(Q(i),a(i+1n))),div(a(i),c(i)))),"negative_controls");
    }
  }
  ck(lt(Q(1),add(sq(Q(23,36)),Q(23,36))),"negative_controls"); // t<23/36 => KMS norm squared >4/9
  // Exact factorial/capped recurrence identity and adjoint prefactor induction.
  const B=(n,r,k)=>{let z=1n,H=8n*n>128n?8n*n:128n;for(let s=0n;s<k;s++)z*=18n*n*(r+s<H?r+s:H);return z};
  for(const n of [3n,16n,17n,512n])for(const r of [0n,1n,2n,127n,128n,129n,4096n,4097n])for(let k=1n;k<=12n;k++){
    const H=8n*n>128n?8n*n:128n,R=r<H?r:H,base=B(n,r,k);
    ck(base===18n*n*R*B(n,r+1n,k-1n),"recurrences");
    for(let j=1n;j<=8n;j++){
      const L=Q(base*4n**j,3n**j);
      const first=Q(base*4n**(j-1n),3n**(j-1n));
      const second=mul(Q(9n*n*R,2),Q(B(n,r+1n,k-1n)*4n**j,3n**j));
      ck(le(add(first,second),L)&&le(L,add(first,second)),"recurrences");
    }
  }
  return out;
}
console.log(JSON.stringify(checks(),null,2));
