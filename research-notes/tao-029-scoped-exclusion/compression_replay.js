function replay(){
  const S=10n**12n, N=9649499849332599n,D=800000000000000n, m=43n*S/5n;
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  const pow=(a,k)=>a**BigInt(k);
  function isqrt(n){if(n<0n)throw Error("negative");if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
  function root(n,d){let a=isqrt(n*S*S/d);assert(a*a*d<=n*S*S&&(a+1n)*(a+1n)*d>n*S*S,"sqrt bracket");return [a,a+1n]}
  function choose(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z}
  function combos(arr,k){let out=[];function rec(i,a){if(a.length===k){out.push(a.slice());return}for(let j=i;j<=arr.length-(k-a.length);j++){a.push(arr[j]);rec(j+1,a);a.pop()}}rec(0,[]);return out}
  const fmt=(n,d)=>String(n)+"/"+String(d);
  assert(N<13n*D && 4n*N*25n<5n*D*18n**2n && 5n*N<100n*D,"global positivity and log comparison");
  let C={},F={},bounds={};
  for(let r=1;r<5;r++){let [a,b]=root(N*BigInt(5-r),D*BigInt(5*r)); C[r]={};bounds[r]={};for(let k=1;k<=r;k++){let den=pow(S,k),lo=choose(r,k)*pow(m-b,k),hi=choose(r,k)*pow(m-a,k),up=choose(r,k)*pow(m+b,k);C[r][k]={min_lower:fmt(lo,den),min_upper:fmt(hi,den),max_upper:fmt(up,den),min_floor_hundredths:String(100n*lo/den),max_ceil_hundredths:String((100n*up+den-1n)/den)};bounds[r][k]=[lo,hi,up,den]}}
  let f={};for(let k=1;k<5;k++){let [a,b]=root(N*BigInt(5-k),D*BigInt(5*k));let [c,d]=root(N*BigInt(k),D*BigInt(5*(5-k)));let lo=pow(m-b,k)*pow(m+c,5-k),hi=pow(m-a,k)*pow(m+d,5-k);F[k]={lower:fmt(lo,pow(S,5)),upper:fmt(hi,pow(S,5)),floor_hundredths:String(100n*lo/pow(S,5))};f[k]=[lo,hi]}
  for(let k=2;k<5;k++)assert(f[1][1]<f[k][0],"global minimum branch");
  assert(f[1][0]*100n>4246584n*pow(S,5)&&f[1][1]*100n<4246585n*pow(S,5),"global exact bracket");
  for(const [r,x] of [[1,549n],[2,4485n],[3,39412n],[4,374614n]]){let [lo,,,den]=bounds[r][r];assert(100n*lo>x*den,"rational lower bound")}
  assert(bounds[3][2][0]*100n>16126n*bounds[3][2][3]&&bounds[3][2][2]*100n<29215n*bounds[3][2][3],"4 point localizer");
  assert(f[1][1]<42466n*pow(S,5)&&bounds[3][3][1]<395n*bounds[3][3][3]&&bounds[3][2][1]<162n*bounds[3][2][3],"invalid round-up controls");
  function det(A){let n=A.length;if(!n)return 1n;let M=A.map(r=>r.slice()),last=1n,sg=1n;for(let i=0;i<n-1;i++){let p=i;while(p<n&&M[p][i]===0n)p++;if(p===n)return 0n;if(p!==i){[M[i],M[p]]=[M[p],M[i]];sg=-sg}let v=M[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++){let num=M[j][k]*v-M[j][i]*M[i][k];assert(num%last===0n,"Bareiss divisibility");M[j][k]=num/last}for(let j=i+1;j<n;j++)M[j][i]=0n;last=v}return sg*M[n-1][n-1]}
  let V=[];for(let j=0;j<5;j++)for(let sg of [-65n,65n])V.push(Array.from({length:5},(_,i)=>i===j?sg:0n));V.push([39n,52n,0n,0n,0n],[0n,0n,25n,60n,0n]);
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n);
  const inds=Array.from({length:V.length},(_,i)=>i),five=[0,1,2,3,4];
  const gram=A=>A.map(i=>A.map(j=>dot(V[i],V[j])));
  const trans=A=>A[0].map((_,i)=>A.map(r=>r[i]));
  const mul=(A,B)=>A.map(r=>trans(B).map(c=>dot(r,c)));
  const frame=five.map(i=>five.map(j=>V.reduce((a,v)=>a+v[i]*v[j],0n)));
  let regular=0,dependent=0,terms=0;
  for(let s=0;s<=4;s++)for(const A of combos(inds,s).slice(0,14)){
    let G=gram(A),g=det(G),rem=inds.filter(i=>!A.includes(i)),H;
    if(g!==0n){
      let P=five.map(i=>five.map(j=>i===j?g:0n));
      if(s){let ai=Array.from({length:s},(_,i)=>i),adj=ai.map(i=>ai.map(j=>((i+j)%2?-1n:1n)*det(G.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))));let X=five.map(i=>A.map(j=>V[j][i])),R=mul(mul(X,adj),trans(X));P=P.map((r,i)=>r.map((v,j)=>v-R[i][j]))}
      H=mul(mul(P,frame),P)
    }
    for(let k=1;k<=5-s;k++){let ts=combos(rem,k);terms+=ts.length;let lhs=ts.reduce((a,T)=>a+det(gram(A.concat(T))),0n);if(!g){assert(lhs===0n,"dependent anchor");dependent++}else{let e=combos(five,k).reduce((a,J)=>a+det(J.map(i=>J.map(j=>H[i][j]))),0n);assert(lhs*pow(g,2*k-1)===e,"extension identity");regular++}}
  }
  let D5=[];for(const [i,j] of combos(five,2))for(let a of [-1n,1n])for(let b of [-1n,1n])D5.push(five.map(k=>k===i?a:k===j?b:0n));
  let hist={};for(let [a,b] of combos(D5,2)){let v=dot(a,b);assert(v<=1n,"D5");hist[String(v)]=(hist[String(v)]||0)+1}
  assert(regular===98&&dependent===39&&terms===11509,"independent replay comparison");
  let spectra=0,compressionChecks=0;
  // Deterministic rational centered spectra: deviations are integer multiples of 1/2.
  for(let a=-6;a<=6;a++)for(let b=-6;b<=6;b++)for(let c=-6;c<=6;c++)for(let d=-6;d<=6;d++){
    let e=-a-b-c-d,q=[a,b,c,d,e];if(BigInt(q.reduce((s,t)=>s+t*t,0))*D>4n*N)continue;spectra++;
    let v=q.map(t=>86n+5n*BigInt(t)); // eigenvalues v/10
    assert(v.every(t=>t>0n),"positive spectrum");
    let full=v.reduce((p,t)=>p*t,1n);assert(full*pow(S,5)>=f[1][0]*10n**5n,"full determinant");
    for(let r=1;r<5;r++)for(const J of combos(five,r))for(let k=1;k<=r;k++){let ev=combos(J,k).reduce((s,K)=>s+K.reduce((p,i)=>p*v[i],1n),0n),[lo,,up,den]=bounds[r][k];assert(ev*den>=lo*pow(10n,k)&&ev*den<=up*pow(10n,k),"compression bounds");compressionChecks++}
  }
  return {variance_cap:fmt(N,D),compression:C,full_determinant:F,transfer:{independent_anchor_identities:regular,dependent_anchor_identities:dependent,gram_terms:terms,D5_histogram:hist,D5_pair_checks:780,invalid_round_up_controls:3},rational_spectra:spectra,compression_checks:compressionChecks};
}
console.log(JSON.stringify(replay(),null,2));
