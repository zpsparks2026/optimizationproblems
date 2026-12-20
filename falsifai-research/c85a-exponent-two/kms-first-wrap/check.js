function verify(){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a||1n};
 function Q(a,b=0n,d=1n){a=BigInt(a);b=BigInt(b);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){a=-a;b=-b;d=-d}let g=gcd(gcd(a,b),d);return [a/g,b/g,d/g]}
 const add=(x,y)=>Q(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]);
 const neg=x=>Q(-x[0],-x[1],x[2]), sub=(x,y)=>add(x,neg(y));
 const mul=(x,y)=>Q(x[0]*y[0]+5n*x[1]*y[1],x[0]*y[1]+x[1]*y[0],x[2]*y[2]);
 const div=(x,y)=>mul(x,Q(y[0]*y[2],-y[1]*y[2],y[0]*y[0]-5n*y[1]*y[1]));
 const pow=(x,n)=>{let z=Q(1);for(let j=0;j<n;j++)z=mul(z,x);return z};
 const eq=(x,y)=>x.every((a,i)=>a===y[i]);
 const sgn=x=>{let[a,b]=x;if(a===0n)return b===0n?0:b>0n?1:-1;if(b===0n)return a>0n?1:-1;if(a>0n&&b>0n)return 1;if(a<0n&&b<0n)return -1;let z=a*a-5n*b*b;return z===0n?0:(z>0n)===(a>0n)?1:-1};
 const ge=(x,y)=>sgn(sub(x,y))>=0,gt=(x,y)=>sgn(sub(x,y))>0;
 const choose=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r};
 let checks=0,negative=0;
 const ck=(z)=>{if(!z)throw Error("check "+checks);checks++};
 const reject=(z)=>{if(z)throw Error("negative "+negative);negative++};
 const one=Q(1),zero=Q(0),t=Q(-1,1,2),p=pow(t,2),a=Q(3,0,4),c=Q(1,0,4),a2=Q(2,0,3),c1=Q(1,0,3);
 ck(eq(add(t,p),one));ck(eq(add(a,c),one));
 function moments(n,limit,wt=t,wu=p){let M=[one];let N=Q(n);for(let k=1;k<=limit;k++){let total=zero;for(let j=0;j<k;j++){let g=add(mul(wt,pow(a,j)),mul(wu,pow(c,j)));total=add(total,mul(mul(mul(Q(choose(k,j)),pow(N,k-j)),g),M[j]))}let den=sub(one,add(mul(wt,pow(a,k)),mul(wu,pow(c,k))));ck(gt(den,zero));M.push(div(total,den))}return M}
 let normalized=moments(1,12);
 for(let n=3;n<=16;n++){let M=moments(n,12);for(let k=0;k<=12;k++){ck(eq(M[k],mul(pow(Q(n),k),normalized[k])));ck(ge(M[k],pow(Q(4*n,0,3),k)));ck(ge(pow(Q(4*n),k),M[k]));let rhs=zero;for(let j=0;j<=k;j++)rhs=add(rhs,mul(mul(mul(Q(choose(k,j)),pow(Q(n),k-j)),add(mul(t,pow(a,j)),mul(p,pow(c,j)))),M[j]));ck(eq(rhs,M[k]))}}
 // Direct finite-cylinder lower/upper sums, no use of the recurrence to obtain them.
 let I=[[Q(4,0,3),Q(4),one]];
 for(let d=0;d<=7;d++){for(let k=0;k<=5;k++){let lo=zero,hi=zero,mass=zero;for(let [l,h,w] of I){lo=add(lo,mul(w,pow(l,k)));hi=add(hi,mul(w,pow(h,k)));mass=add(mass,w)}ck(eq(mass,one));ck(ge(normalized[k],lo));ck(ge(hi,normalized[k]))}I=I.flatMap(([l,h,w])=>[[add(one,mul(a,l)),add(one,mul(a,h)),mul(w,t)],[add(one,mul(c,l)),add(one,mul(c,h)),mul(w,p)]])}
 ck(eq(add(one,mul(c,Q(4,0,3))),Q(4,0,3)));ck(eq(add(one,mul(c,Q(4))),Q(2)));ck(eq(add(one,mul(a,Q(4,0,3))),Q(2)));ck(eq(add(one,mul(a,Q(4))),Q(4)));
 let M=moments(3,2),m=M[1],s=M[2],f=sub(mul(mul(Q(2),a),m),mul(mul(c,a),s)),y=div(f,sub(one,mul(a2,t)));
 let r=neg(add(mul(mul(t,c1),y),mul(c,m))),w=div(p,add(add(one,t),p)),K=mul(w,r);
 ck(eq(m,Q(48,12,11)));ck(eq(s,Q(80496,33984,3091)));ck(eq(f,Q(5139,-1314,3091)));ck(eq(y,Q(41958,-351,34001)));ck(eq(r,Q(-59613,-32649,68002)));ck(eq(K,Q(-7797,-19167,136004)));ck(gt(zero,K));
 const G2=div(add(one,t),pow(sub(one,t),2)),moment=sub(G2,div(mul(Q(2),K),sub(one,t)));
 ck(eq(moment,Q(216812,101327,34001)));ck(gt(moment,pow(Q(3611,0,1000),2)));ck(gt(moment,G2));ck(gt(pow(Q(3612,0,1000),2),moment));
 reject(eq(K,mul(w,neg(add(mul(mul(t,c1),div(mul(mul(Q(2),a),m),sub(one,mul(a2,t)))),mul(c,m))))));reject(eq(K,neg(K)));reject(eq(m,moments(3,1,p,t)[1]));reject(ge(G2,moment));
 return {positive_checks:checks,negative_controls_rejected:negative,K_Qsqrt5:K.map(String),moment2_Qsqrt5:moment.map(String),field_order:"[a,b,d] means (a+b*sqrt(5))/d",scope:"same-agent exact scalar/cylinder controls; no operator-kernel or native validation"};
}
console.log(JSON.stringify(verify(),null,2));
