function check(){
 const L=40000n,R=[0n,43n,602n,12341n,493640n],roots=[36n,30n,20n,15n,9n,5n,0n],n=8;
 const idx=[0,1,2,3],basis=i=>Array.from({length:n},(_,j)=>i===j?1n:0n),c=basis(0),delta=i=>basis(i).map((x,j)=>x-c[j]),z=()=>Array.from({length:n},()=>Array(n).fill(0n)),add=(A,a,b,k)=>{for(let i=0;i<n;i++)for(let j=0;j<n;j++)A[i][j]+=k*a[i]*b[j]},size=(...v)=>new Set(v).size;
 function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n)}
 function gram(d,h,x){return [[L,d-L,x,x],[d-L,L,x,x],[x,x,L,h-L],[x,x,h-L,L]]}
 function cap(G,i,j,k){let d=G[i][j]+L,[a,b]=idx.filter(q=>q!==i&&q!==j),p=G[i][a]+G[j][a],q=G[i][b]+G[j][b],t=G[a][b];let V=100n*d**3n-1720n*d*d*L+(7396n-80n*k)*d*L*L+(2050n*d-16605n*L)*(p*p+q*q)+82000n*t*p*q;return -d*(2n*L-d)**2n*V}
 function price(d,h,k){return d*d*(2n*L-d)**2n*((80n*k-7396n)*L*L+1720n*d*L-100n*d*d+115210n*h*L-4100n*d*h-82000n*h*h)}
 const assert=(x)=>{if(!x)throw Error("check failed")};let minors=0,entries=0,caps=0,eq=0,combined=0;
 for(let a=1;a<=7;a++)for(let b=1;b<=7;b++){
 const r=roots[a-1],s=roots[b-1],d=4n*r*r,h=4n*s*s,ds=[delta(a),delta(a),delta(b),delta(b)],mate=[1,0,3,2],C=z(),K=z();
 add(C,c,c,4n*R[1]*L);
 for(const [i,t] of [[a,d-L],[b,h-L]]){let e=basis(i),v=delta(i);add(C,c,v,2n*R[2]*L);add(C,v,c,2n*R[2]*L);add(C,v,v,2n*R[2]*L);add(C,e,e,2n*R[2]*t)}
 add(K,c,c,R[2]);add(K,delta(a),c,R[3]);add(K,c,delta(b),R[3]);add(K,delta(a),delta(b),R[4]);
 let D=K.map((row,i)=>row.map((v,j)=>v+K[j][i])),Y=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt((i+j+a+b)%7-3))),inn=(A,B)=>A.reduce((s,row,i)=>s+row.reduce((q,x,j)=>q+x*B[i][j],0n),0n);
 for(const k of [-2n,-1n,0n,1n,2n]){
 const G=gram(d,h,k*r*s),S=4n*k*r*s,H=z();
 for(let mask=1;mask<16;mask++){let J=idx.filter(i=>mask&(1<<i));assert(det(J.map(i=>J.map(j=>G[i][j])))>=0n);minors++}
 for(let i of idx)for(let j of idx){let p=mate[i],q=mate[j],g=G[i][j];add(H,c,c,g*R[size(i,j)]);add(H,ds[i],c,g*R[size(i,j,p)]);add(H,c,ds[j],g*R[size(i,j,q)]);add(H,ds[i],ds[j],g*R[size(i,j,p,q)])}
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){assert(H[i][j]===C[i][j]+S*D[i][j]);entries++}
 for(let v of [0n,4n,9n])for(let [i,j,x,y]of [[0,1,d,h],[2,3,h,d]]){let f=cap(G,i,j,v),m=price(x,y,v);assert(f<=m);caps++;if(k===2n||k===-2n){assert(f===m);eq++}}
 let hd=inn(Y,D),best=inn(Y,C)+8n*r*s*(hd<0n?-hd:hd);assert(inn(Y,H)<=best);if(k===(hd<0n?-2n:2n))assert(inn(Y,H)===best);combined++;
 }}
 return {typePairs:49,principalMinorChecks:minors,typedEntryChecks:entries,capChecks:caps,capAttainmentChecks:eq,typedSupportChecks:combined};
}
console.log(JSON.stringify(check(),null,2));
