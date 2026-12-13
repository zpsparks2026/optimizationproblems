function audit(prior){
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a||1n};
 const Q=(a,b=1n)=>{if(Array.isArray(a))return a;let s=String(a);if(s.includes("/"))[a,b]=s.split("/");a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
 const add=(a,b)=>{a=Q(a);b=Q(b);return Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}, mul=(a,b)=>{a=Q(a);b=Q(b);return Q(a[0]*b[0],a[1]*b[1])},neg=a=>mul(a,-1),sub=(a,b)=>add(a,neg(b)),div=(a,b)=>{b=Q(b);return mul(a,Q(b[1],b[0]))},cmp=(a,b)=>{let v=sub(a,b)[0];return v<0n?-1:v>0n?1:0},s=a=>Q(a).join("/");
 let checks=0,terms=0,controls=0;const ck=(v,m)=>{if(!v)throw Error(m);checks++};const F=[1n];for(let i=1;i<=50;i++)F[i]=F[i-1]*BigInt(i);
 const choose=(n,k)=>F[n]/F[k]/F[n-k];
 function integral(T,N,mutate=false){
 T=Q(T);let d=sub(T,Q(3,2)),D=[0,1,2,3].map(i=>sub(T,Q(2*i,i+1))),b=D.map(x=>div(d,x)),c=b.map((x,i)=>i?sub(x,b[i-1]):x);
 let seq=Array.from({length:N+1},(_,n)=>Q(n===0?1:0));
 for(let j=3;j>=1;j--){let ex=[Q(1)];for(let n=1;n<=N;n++)ex.push(div(mul(ex[n-1],c[j]),n));let next=[];
 for(let n=0;n<=N;n++){let v=Q(0);for(let k=0;k<=n;k++){v=add(v,mul(ex[k],seq[n-k]));terms++}next.push(div(v,2*n+4-j+(mutate&&j===2?1:0)))}seq=next;}
 let ex=[Q(1)];for(let n=1;n<=N;n++)ex.push(div(mul(ex[n-1],b[0]),n));let sum=Q(0);
 for(let n=0;n<=N;n++){let v=Q(0);for(let k=0;k<=n;k++){v=add(v,mul(ex[k],seq[n-k]));terms++}let moment=mul(v,6n*F[n]);if(n===0&&!mutate)ck(cmp(moment,1)===0,"normalized moment");if(n===1&&!mutate){let expected=b[0];for(let j=1;j<=3;j++)expected=add(expected,mul(c[j],Q((4-j)*(5-j),20)));ck(cmp(moment,expected)===0,"independent first moment")}
 let coeff=Q(4n*choose(2*n+4,n),BigInt(2*n+4)*16n*4n**BigInt(n));sum=add(sum,mul(coeff,moment));}
 for(let x of D)sum=mul(sum,div(d,x));return sum;}
 const floor=x=>Q(x[0]*10000000000n/x[1],10000000000n);
 let base=integral("8/5",20);ck(cmp(floor(base),prior.base_floor)===0,"base matches");let last=floor(base),q=last,rows=[];
 for(let row of prior.rows){let exact=integral(row.T,20),f=floor(exact);ck(cmp(exact,row.F_exact)===0,"exact prior degree20 "+row.T);ck(cmp(f,row.F)===0,"rounded floor");ck(cmp(f,last)>0,"monotone");q=add(q,mul(row.eta,sub(f,last)));last=f;rows.push({T:row.T,F:s(f),eta:row.eta})}
 ck(cmp(q,prior.exterior_layer_floor)===0,"exact layered match");
 const fullTerms=terms;
 const bad=integral(prior.rows[0].T,20,true);ck(cmp(bad,prior.rows[0].F_exact)!==0,"wrong depth control");controls++;
 const L=Q("3655185507559476189842074227/1125899906842624000000000000"),pi=Q("314159265358979323846/100000000000000000000"),pi2=mul(pi,pi),C=Q("953508762529962502477561014205553/1518750000000000000000000000000000");
 const den=mul(2,sub(mul(Q(9,8),pi2),L));ck(cmp(den,0)>0,"den positive");const density=div(mul(pi2,sub(1,q)),den),upper=Q("627824214429/1000000000000");ck(cmp(density,upper)<0,"ceil");ck(cmp(sub(upper,Q(1,1000000000000)),density)<0,"tight ceil");ck(cmp(upper,C)<0,"competitive");ck(cmp(div(pi2,den),C)>0,"omit exterior fails");controls++;
 return {checks,controls,fullTerms,extraControlTerms:terms-fullTerms,base:s(floor(base)),rows,q:s(q),density:s(density),upper:s(upper),margin:s(sub(C,upper)),scope:"exact exterior recurrence and endpoint only; crop and geometric premises inherited, no new continuous typed replay"};}
const fs=require('node:fs');const raw=fs.readFileSync(process.argv[2]);const hash=require('node:crypto').createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');if(hash!=='0972e778ad9baf13becd4807c7a3a47658988a93')throw Error('source pin');console.log(JSON.stringify(audit(JSON.parse(raw)),null,2));
