console.log(JSON.stringify((function checker(){
 const poly=(c=0n,w="")=>c===0n?new Map():new Map([[w,c]]);
 function plus(...ps){let r=new Map();for(const p of ps)for(const [w,c] of p){let v=(r.get(w)||0n)+c;if(v===0n)r.delete(w);else r.set(w,v)}return r}
 function times(a,b){let r=new Map();for(const [w,c] of a)for(const [z,d] of b){let s=[];let good=true;for(const q of (w+" "+z).trim().split(/\s+/).filter(Boolean)){let prev=s[s.length-1];if((prev==="V"||prev==="U")&&(q==="v"||q==="u")){if(prev.toLowerCase()!==q){good=false;break}s.pop()}else s.push(q)}if(good)r=plus(r,poly(c*d,s.join(" ")))}return r}
 const eq=(a,b)=>plus(a,times(poly(-1n),b)).size===0;
 let checks=0,negatives=0;function assert(x){if(!x)throw Error("check failed "+checks);checks++}
 for(let n=3;n<=512;n++){let N=BigInt(n),den=4n*N,inv=4096n*N*N,scale=den*den*inv;
 const a=i=>2n*N+BigInt(i),c=i=>i===n?0n:den-a(i+1),X=i=>i===1||i===n+1?new Map():poly(1n,"x"+i);
 const B=i=>plus(times(poly(-a(i)),times(X(i),poly(1n,"V"))),times(poly(-c(i)),times(X(i+1),poly(1n,"U"))));
 const xs=(i,j)=>plus(i===j+1?poly(den*inv):poly(),j===n?B(i):poly());
 const ds=(i,j)=>plus(i===j+1?poly(den*inv,"u"):poly(),i===j?poly(den*inv,"v"):poly(),j===i+1?poly(den*BigInt(i)):poly(),j===n?times(B(i),poly(1n,"u")):poly());
 const A=(i,j)=>plus(times(xs(i,i-1),ds(i-1,j)),times(xs(i,n),ds(n,j)));
 assert(eq(A(n-1,n-1),plus(poly(scale*BigInt(n-2)),times(poly(-scale/4n),X(n)))));
 assert(eq(A(n-1,n),times(poly(-scale),X(n-1))));
 assert(eq(A(n,n-1),poly(scale*inv,"v")));
 assert(eq(A(n,n),plus(poly(scale*BigInt(n-1)),times(poly(-scale),X(n)))));
 assert(eq(times(A(n-1,n),A(n,n-1)),poly(-scale*scale*inv,"x"+(n-1)+" v")));
 // normalized penultimate coordinate: multiply Z_E by 8n and A by scale.
 assert(eq(plus(poly(8n*(N-3n)*scale),times(poly(-12n),A(n-1,n-1))),plus(times(poly(3n*scale),X(n)),poly(-4n*N*scale))));
 }
 const mm=(a,b)=>a.map((r,i)=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0n)));
 const A=[[0n,1n,1n],[1n,0n,0n],[-1n,0n,0n]],E=[[1n,0n,0n],[0n,0n,0n],[0n,0n,0n]],F=[[0n,0n,0n],[0n,1n,0n],[0n,0n,0n]];
 assert(mm(mm(A,A),A).flat().every(x=>x===0n));assert(mm(mm(mm(mm(E,A),F),A),E)[0][0]===1n);negatives++;
 assert(mm(mm(E,mm(A,A)),E)[0][0]===0n);negatives++;
 for(let k=1n;k<=32n;k++){let S=[[1n,k,0n],[0n,1n,0n],[0n,0n,1n]],Si=[[1n,-k,0n],[0n,1n,0n],[0n,0n,1n]];assert(mm(mm(S,F),Si)[0][1]===k)}negatives++;
 return {exact_checks:checks,negative_controls:negatives,dimensions:[3,512],scope:"formal Cuntz block algebra and integer counterexamples, same-agent; no native/kernel/independent replay"};
})(),null,2));
