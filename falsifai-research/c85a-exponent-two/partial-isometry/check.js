function run(){
 let seed=314159;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};let counts={deflation_cases:0,deflation_entries:0,deflation_wrong_sign_rejected:0,angle_cases:0,angle_annihilator_checks:0,angle_negative_rejected:0,lift_cases:0,lift_entries:0,lift_noncommuting_cases:0,lift_wrong_bottom_rejected:0};
 for(const p of [101,103,1009]){
 const md=x=>((x%p)+p)%p,zero=(m,n)=>Array.from({length:m},()=>Array(n).fill(0)),I=n=>zero(n,n).map((r,i)=>r.map((_,j)=>+(i===j))),tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),add=(A,B)=>A.map((r,i)=>r.map((x,j)=>md(x+B[i][j]))),sc=(A,k)=>A.map(r=>r.map(x=>md(x*k))),sub=(A,B)=>add(A,sc(B,-1)),mul=(A,B)=>A.map(r=>B[0].map((_,j)=>md(r.reduce((s,x,k)=>md(s+x*B[k][j]),0)))),blk=(A,B,C,D)=>A.map((r,i)=>r.concat(B[i])).concat(C.map((r,i)=>r.concat(D[i]))),part=(A,i,j,m,n)=>A.slice(i,i+m).map(r=>r.slice(j,j+n)),random=(m,n)=>zero(m,n).map(r=>r.map(()=>rand()%p)),eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j])),com=(A,B)=>sub(mul(A,B),mul(B,A)),inv=x=>{for(let i=1;i<p;i++)if(md(i*x)===1)return i;throw Error("no inverse")},assert=x=>{if(!x)throw Error("failed")};
 for(let m=2;m<=9;m++)for(let k=1;k<m;k++)for(let iter=0;iter<5;iter++){
 let T=zero(m,m),S=zero(k,m),perm=Array.from({length:m},(_,i)=>i);for(let i=m-1;i>0;i--){let j=rand()%(i+1);[perm[i],perm[j]]=[perm[j],perm[i]]}
 for(let j=0;j<m-k;j++)T[perm[j]][j]=1;for(let j=0;j<k;j++)S[j][m-k+j]=1;
 let V=blk(T,zero(m,k),S,zero(k,k)), C=V.map(r=>r.slice(0,m)), D=random(m+k,m+k), A=part(D,0,0,m,m),B=part(D,0,m,m,k),j=rand()%11,source=blk(I(m),zero(m,k),zero(k,m),sc(I(k),j+1)),E=sub(com(D,V),source),ec=part(E,0,m,m+k,k),emm=part(E,0,0,m,m);
 assert(eq(mul(tr(C),C),I(m)));assert(eq(mul(S,tr(S)),I(k)));assert(eq(mul(T,tr(S)),zero(m,k)));assert(eq(sub(I(m),mul(tr(T),T)),mul(tr(S),S)));
 let bc=sub(B,sc(tr(S),-(j+1)));assert(eq(bc,sc(mul(tr(C),ec),-1)));
 let target=add(I(m),sc(mul(tr(S),S),j+1)),actual=sub(com(A,T),target),rhs=add(emm,mul(mul(tr(C),ec),S));assert(eq(actual,rhs));counts.deflation_cases++;counts.deflation_entries+=m*m+m*k;
 if(!eq(actual,sub(emm,mul(mul(tr(C),ec),S))))counts.deflation_wrong_sign_rejected++;
 }
 for(const [a,b,c] of [[3,4,5],[5,12,13],[8,15,17]])for(let iter=0;iter<20;iter++){
 let x=md(a*inv(c)),y=md(b*inv(c)),V=[[x,0],[y,0]],D=random(2,2),left=[[-y,x]].map(r=>r.map(md)),right=[[0],[1]],br=com(D,V);
 assert(eq(mul(mul(left,br),right),[[0]]));assert(eq(mul(left,right),[[x]]));counts.angle_cases++;counts.angle_annihilator_checks+=2;if(!eq(mul(mul(left,add(br,I(2))),right),[[0]]))counts.angle_negative_rejected++;
 }
 for(let iter=0;iter<120;iter++){
 let a=md(3*inv(5)),b=md(4*inv(5)),c=md(5*inv(13)),d=md(12*inv(13));let Q=[[a,md(-b)],[b,a]],R=[[c,md(-d)],[d,c]],Y=mul(mul(R,[[a,0],[0,c]]),tr(Q)),S=mul(mul(Q,[[b,0],[0,d]]),tr(Q)),Sinv=mul(mul(Q,[[inv(b),0],[0,inv(d)]]),tr(Q)),A=random(2,2);
 assert(eq(add(mul(tr(Y),Y),mul(S,S)),I(2)));assert(eq(mul(S,Sinv),I(2)));
 let V=blk(Y,zero(2,2),S,zero(2,2)),D=blk(A,sc(Sinv,-1),zero(2,2),mul(mul(S,A),Sinv)),E=sub(com(D,V),I(4)),top=sub(com(A,Y),sc(I(2),2)),expected=blk(top,mul(Y,Sinv),zero(2,2),zero(2,2));assert(eq(E,expected));counts.lift_cases++;counts.lift_entries+=16;if(!eq(mul(A,S),mul(S,A)))counts.lift_noncommuting_cases++;
 let badD=blk(A,sc(Sinv,-1),zero(2,2),A);if(!eq(sub(com(badD,V),I(4)),expected))counts.lift_wrong_bottom_rejected++;
 }
 }
 return counts;
}
console.log(JSON.stringify(run(),null,2));
