function check(){
 const A=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
 const add=(a,b)=>a.map((r,i)=>r.map((v,j)=>v+b[i][j]));
 const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0n)));
 const tr=a=>a[0].map((_,j)=>a.map(r=>r[j]));
 const eq=(a,b)=>a.every((r,i)=>r.every((v,j)=>v===b[i][j]));
 const phi=(a,g)=>mul(mul(tr(a),g),a);
 let seed=1293n;const rand=()=>{seed=(seed*48271n)%2147483647n;return seed%7n-3n};
 let entries=0,neg=0,cases=0,swap=0;
 for(let n=1;n<=4;n++)for(let s=0;s<32;s++){
 const a=A(n,()=>rand()),b=A(n,()=>rand()),I=A(n,(i,j)=>i===j?1n:0n),Z=A(n,()=>0n);
 let ap=[I],bp=[I],g=I,h=I,g2=I,h2=I;
 for(let k=1;k<=12;k++){
 ap.push(mul(ap[k-1],a));bp.push(mul(bp[k-1],b));
 g=phi(a,g);h=add(phi(b,h),g);
 g2=phi(tr(b),g2);h2=add(phi(tr(a),h2),g2);
 let col=Z,row=Z,wrong=Z;
 for(let j=0;j<=k;j++){let c=mul(ap[j],bp[k-j]);col=add(col,mul(tr(c),c));row=add(row,mul(c,tr(c)));let w=mul(bp[k-j],ap[j]);wrong=add(wrong,mul(tr(w),w))}
 if(!eq(col,h)||!eq(row,h2))throw Error("ordered Gram recursion mismatch");
 entries+=2*n*n;cases++;
 if(!eq(col,wrong))neg++;
 if(!eq(row,col))swap++;
 }
 }
 return {cases,exact_gram_entry_checks:entries,reversed_coefficient_order_rejections:neg,row_column_nonidentity_controls:swap,scope:"exact finite integer matrix coefficient Gram recurrence; not a norm computation or native certification"}
}
console.log(JSON.stringify(check(),null,2));
