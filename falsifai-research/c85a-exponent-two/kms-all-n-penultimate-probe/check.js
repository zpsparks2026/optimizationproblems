const run = ()=>{
 const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
 const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let d=g(a,b);return [a/d,b/d]};
 const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), neg=x=>[-x[0],x[1]], sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),div=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),le=(x,y)=>x[0]*y[1]<=y[0]*x[1],lt=(x,y)=>!le(y,x),eq=(x,y)=>le(x,y)&&le(y,x), abs=x=>x[0]<0n?neg(x):x;
 let exact=0,negative=0;
 const ck=b=>{if(!b)throw Error("failed "+exact);exact++},bad=b=>{if(b)throw Error("negative accepted");negative++};
 const one=Q(1),zero=Q(0),t=Q(5,8),t2=mul(t,t),d=Q(1,4),U=z=>add(d,mul(Q(3,4),z)),V=z=>mul(d,z);
 ck(lt(one,add(t,t2)));
 const cases=[];let jump4;
 for(let n=3;n<=512;n++){
  const a=Q(3*n-1,4*n),c=sub(one,a),ap=Q(3*n-2,4*n),cp=sub(one,ap);
  ck(le(Q(2,3),a)&&lt(a,Q(3,4)));ck(le(mul(t,sub(one,div(a,Q(2)))),Q(5,12)));
  ck(le(mul(t,sub(mul(Q(3),a),one)),Q(25,32)));
  const jl=add(mul(a,t),div(mul(mul(mul(Q(2),mul(a,a)),d),t2),sub(one,Q(5,12))));
  ck(lt(jl,Q(2,3)));
  const js=add(add(one,mul(a,t)),div(mul(mul(mul(Q(16),mul(a,a)),d),t2),sub(one,Q(25,32))));
  ck(lt(js,Q(11,2)));
  if(n>=4){
   const k=div(mul(t2,Q(1,4*n)),a),b=div(mul(mul(t2,ap),c),a);
   ck(eq(add(k,b),mul(t2,cp)));ck(eq(k,mul(t2,sub(cp,div(mul(c,ap),a)))));
   ck(lt(k,Q(1,24)));ck(lt(b,Q(1,6)));ck(le(add(k,b),Q(75,512)));
   ck(lt(add(add(jl,mul(add(one,jl),k)),b),Q(7,8)));
   ck(lt(add(mul(js,add(one,k)),b),Q(6)));
   const T=Q(4*n),F=mul(mul(Q(3,4),T),sub(Q(n-1),mul(d,T)));
   ck(eq(F,Q(-3*n)));
   const jump=sub(mul(mul(mul(ap,Q(n-2)),d),T),mul(cp,F));ck(lt(zero,jump));
   if(n===4)jump4=jump;
   if([4,5,8,32,512].includes(n))cases.push({n,jump:jump.map(String)});
  }
 }
 for(let i=0;i<=64;i++){
  const x=Q(i,64);const pts=[[x,U(x)],[U(x),V(x)]];
  for(let j=0;j<=64;j++)pts.push([Q(i,256),Q(j,256)]);
  for(const [y,z] of pts){
   const D=sub(U(z),V(y));ck(le(Q(3,16),D));ck(le(div(add(z,Q(1,2)),D),Q(4)));
   for(const a of [Q(2,3),Q(3,4)]){
    const c=sub(one,a),alpha=div(mul(mul(mul(d,t),a),add(z,Q(1,2))),D);
    ck(le(add(abs(alpha),abs(sub(mul(c,t),alpha))),Q(25,32)));
   }
  }
 }
 ck(eq(jump4,Q(19,2)));
 bad(le(Q(3,16),sub(U(zero),V(one))));
 bad(eq(jump4,zero));
 return {exact,negative,scope:"same-agent exact rational majorants at t=5/8 (strict upper bound), sampled n and invariant set; symbolic argument supplies universal claims",cases};
};
console.log(JSON.stringify(run(),null,2));
