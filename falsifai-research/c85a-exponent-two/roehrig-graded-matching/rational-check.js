function run(){
 let count={parent_tail:0,parent_identity:0,iteration_error:0,rational_radius:0,negative:0};
 const abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a||1n},f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},add=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>f(x[0]*y[0],x[1]*y[1]),div=(x,y)=>f(x[0]*y[1],x[1]*y[0]),le=(x,y)=>x[0]*y[1]<=y[0]*x[1],ab=x=>[abs(x[0]),x[1]],eq=(x,y)=>le(x,y)&&le(y,x);
 const pow2=k=>1n<<BigInt(k),ok=(x,k)=>{if(!x)throw Error("failed "+k);count[k]++},one=f(1n),zero=f(0n);
 for(let N=1;N<=12;N++)for(let caseid=0;caseid<9;caseid++){
  const pa=Array.from({length:N},(_,i)=>(i+1+caseid*(i%3))%N),h=Array.from({length:N},(_,i)=>f(BigInt((i+caseid)%3-1),BigInt(2+(i+2*caseid)%2))),v=Array.from({length:N},(_,i)=>f(BigInt((11*i+3*caseid)%9-4))),P=a=>a.map((_,i)=>mul(h[i],a[pa[i]])),V=v.map(ab).reduce((a,b)=>le(a,b)?b:a,zero);
  // Exact path/cycle inverse: sum prefix then geometric cycle tail.
  const exact=v.map((_,i)=>{let seen=new Map(),x=i,ws=one,partial=zero;while(!seen.has(x)){seen.set(x,{weight:ws,sum:partial});partial=add(partial,mul(ws,v[x]));ws=mul(ws,h[x]);x=pa[x];if(ws[0]===0n)return partial}let old=seen.get(x);let ratio=div(ws,old.weight);return add(old.sum,div(sub(partial,old.sum),sub(one,ratio)))});
  let partial=v.map(()=>zero),tail=v;
  for(let J=1;J<=16;J++){
   partial=partial.map((x,i)=>add(x,tail[i]));tail=P(tail);const pp=P(partial);
   for(let i=0;i<N;i++){ok(eq(sub(partial[i],pp[i]),sub(v[i],tail[i])),"parent_identity");ok(le(ab(sub(exact[i],partial[i])),mul(V,f(2n,pow2(J)))),"parent_tail")}
  }
 }
 // Geometric iteration error bound with exact scalar adversarial forcing.
 for(let k=1;k<=50;k++)for(let J=1;J<=50;J++){const e=add(f(1n,pow2(k)),mul(f(1n,pow2(J)),sub(f(2n),f(2n,pow2(k)))));ok(le(e,add(f(1n,pow2(k)),f(2n,pow2(J)))),"iteration_error")}
 for(let K=1;K<=12;K++)for(let n=K+1;n<=K+200;n++){let p=1n;while(p**BigInt(K)<BigInt(n))p++;ok(p**BigInt(K)>=BigInt(n)&&p**BigInt(K)<=pow2(K)*BigInt(n),"rational_radius");}
 // h=1/2 and f=1 attain exact inverse tail 2^(1-J): false half-tail is rejected.
 for(let J=1;J<=20;J++)ok(!le(f(2n,pow2(J)),f(1n,pow2(J))),"negative");
 return {counts:count,total_positive:Object.entries(count).filter(([k])=>k!=="negative").reduce((a,[,v])=>a+v,0),negative:count.negative,scope:"Exact rational checks of finite parent-inverse identities and scalar error/radius estimates. Not an infinite-operator, Lean, or native execution."}
}
console.log(JSON.stringify(run(),null,2));
