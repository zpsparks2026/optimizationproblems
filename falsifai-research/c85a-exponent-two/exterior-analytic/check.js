// 85a exterior analytic obstruction: finite exact controls, not a continuation proof.
function run() {
  const p=1009, mod=x=>((x%p)+p)%p;
  const inv=x=>{x=mod(x);if(!x)throw Error("zero");let y=1;for(let j=0;j<p-2;j++)y=mod(y*x);return y};
  const assert=x=>{if(!x)throw Error("control failed")};
  const w=Array.from({length:p-2},(_,i)=>i+2).find(x=>mod(x*x+x+1)===0);
  const roots=[1,w,mod(w*w)];
  const mm=(A,B)=>A.map(row=>B[0].map((_,j)=>mod(row.reduce((s,v,k)=>s+v*B[k][j],0))));
  let eigen=0, left=0, leading=0, transitions=0, negative=0;
  for(const a of roots) {
    const [b,c]=roots.filter(x=>x!==a);
    for(let m=1;m<=40;m++)for(const sign of [-1,1])for(const large of [1,2]){
      const L=mod(sign*m), k1=mod((a-b)*inv(3*a)*L*L), k2=mod((a-c)*inv(3*a)*L*L);
      assert(mod(k1+k2-L*L)===0);
      const P=[[0,k1,k2],[1,0,0],[1,0,0]];
      const center=[1,inv(L),inv(L)], big=[mod(-L),1,1];
      const small=large===1?[0,mod((-a-c)*inv(-a-b)),1]:[0,1,mod((-a-b)*inv(-a-c))];
      const cols=large===1?[center,big,small]:[center,small,big];
      const G=Array.from({length:3},(_,i)=>cols.map(col=>col[i]));
      const ev=large===1?[L,mod(-L),0]:[L,0,mod(-L)];
      const PG=mm(P,G);
      for(let i=0;i<3;i++)for(let j=0;j<3;j++){assert(PG[i][j]===mod(G[i][j]*ev[j]));eigen++}
      const row=[[inv(2),mod(k1*inv(2*L)),mod(k2*inv(2*L))]];
      assert(mm(row,G)[0].join(",")==="1,0,0");left++;
      const bad=[[inv(2),mod(k1*inv(L)),mod(k2*inv(L))]];
      assert(mm(bad,G)[0].join(",")!=="1,0,0");negative++;
      for(const t of [1,2]){assert(mod(-L*row[0][t])!==0);leading++}
    }
  }
  for(let m=1;m<=500;m++)for(const sigma of [-1,1]){
    const L=-sigma*m, child=-sigma;
    assert(-L-child===-child*(m+1));assert(-child===-child*1);transitions+=2;
  }
  const add=(A,B)=>A.map((r,i)=>r.map((x,j)=>mod(x+B[i][j])));
  const neg=A=>A.map(r=>r.map(x=>mod(-x)));
  const zero=()=>[[0,0],[0,0]];
  const mul=(A,B)=>{let R={};for(const [i,a] of Object.entries(A))for(const [j,b] of Object.entries(B)){let k=+i + +j;R[k]=add(R[k]||zero(),mm(a,b))}return R};
  const proj=(A,pred)=>Object.fromEntries(Object.entries(A).filter(([k])=>pred(+k)));
  const pneg=A=>Object.fromEntries(Object.entries(A).map(([k,v])=>[k,neg(v)]));
  const sub=(A,B)=>Object.fromEntries([...new Set([...Object.keys(A),...Object.keys(B)])].map(k=>[k,add(A[k]||zero(),neg(B[k]||zero()))]));
  let seed=17;const rand=()=>{seed=mod(seed*73+31);return seed};
  const mat=()=>[[rand(),rand()],[rand(),rand()]];
  let laurent=0, wrong=0;
  for(let j=0;j<128;j++){
    const F={0:[[1,0],[0,1]],1:mat(),2:mat(),3:mat(),4:mat()},H={[-2]:mat(),[-3]:mat(),[-4]:mat()};
    const FH=mul(F,H),HF=mul(H,F),C=pneg(proj(FH,k=>k>0)),B=pneg(proj(HF,k=>k>0)),L=proj(FH,k=>k<=0),R=proj(HF,k=>k<=0);
    const a=sub(mul(C,F),mul(F,B)),b=sub(mul(L,F),mul(F,R)),delta=sub(a,b);
    for(const v of Object.values(delta))for(const row of v)for(const x of row){assert(x===0);laurent++}
    const bad=sub(a,sub(mul(F,R),mul(L,F)));
    if(Object.values(bad).some(v=>v.some(row=>row.some(x=>x!==0))))wrong++;
  }
  assert(wrong>0);
  let rows=0;
  for(let n=3;n<=500;n++){const d=4*n;for(let i=2;i<=n;i++){const a=2*n+i,c=d-a;const x=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);assert(x<=d*(d-1));rows++}}
  assert(16*4096+8*2112<32*4096);assert(8*130<4096);
  return {prime:p,omega:w,eigenvector_entries:eigen,inverse_row_cases:left,nonzero_leading_entries:leading,regular_child_transitions:transitions,wrong_inverse_rows_rejected:negative,laurent_identity_entries:laurent,wrong_laurent_sign_rejected:wrong,c030_weighted_rows:rows,scope:"finite exact arithmetic only; no native, Lean, independent verification, or algebraic continuation proof"};
}
if(typeof process!=="undefined")console.log(JSON.stringify(run(),null,2));
