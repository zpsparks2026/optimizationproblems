"use strict";
function audit(bundle){
 const S=new Function(bundle.split("// Independently authored adapter")[0]+"\nreturn SOURCE;")().pairSrc;
 function chunk(a,b){const i=S.indexOf(a),j=S.indexOf(b,i+1);if(i<0||j<0)throw Error("anchor "+a);return S.slice(i,j)}
 const v=new Function(chunk("const assert=","const lo=cert.lo")+chunk("const P=1n<<96n","const highCaps=")+chunk("const geometry=","const n=17")+ "\nreturn {P,down,up,F,plus,minus,times,over,sqr,sqrtI,cub,atanI,SC,piLower,grad};")();
 const P=v.P;const abs=x=>x<0n?-x:x;
 function gcd(x,y){x=abs(x);y=abs(y);while(y){const t=x%y;x=y;y=t}return x||1n}
 function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(d===0n)throw Error("oracle zero");const g=gcd(n,d);return [n/g,d/g]}
 const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)), div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]), cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
 let checks={},controls=0;function req(x,k){if(!x)throw Error("failed "+k);checks[k]=(checks[k]||0)+1}
 function contains(B,x){return B[0]*x[1]<=x[0]*P&&x[0]*P<=B[1]*x[1]}
 function encl(B,x,k){req(contains(B,x),k)}
 const vals=[-3n*P,-P-1n,-P,-P+1n,-P/3n,-1n,0n,1n,P/3n,P-1n,P,P+1n,3n*P];let seed=91377n;function rnd(){seed=(48271n*seed)%2147483647n;return seed}
 for(let i=0;i<80;i++)vals.push((rnd()%200000n-100000n)*P/7777n+1n);
 for(const n of vals)for(const m of [1n,2n,3n,7n,P-1n,P,P+1n]){const a=v.down(n,m),b=v.up(n,m);req(a*m<=n&&n<(a+1n)*m&& (b-1n)*m<n&&n<=b*m,"signed_floor_ceiling");encl(v.F(Q(n,m)),Q(n,m),"rational_to_fixed")}
 for(let i=0;i<300;i++){const a=[vals[Number(rnd()%BigInt(vals.length))],vals[Number(rnd()%BigInt(vals.length))]].sort((x,y)=>x<y?-1:x>y?1:0),b=[vals[Number(rnd()%BigInt(vals.length))],vals[Number(rnd()%BigInt(vals.length))]].sort((x,y)=>x<y?-1:x>y?1:0);const aQ=a.map(x=>Q(x,P)),bQ=b.map(x=>Q(x,P));
 for(const x of aQ)for(const y of bQ){encl(v.plus(a,b),add(x,y),"addition_corners");encl(v.minus(a,b),sub(x,y),"subtraction_corners");encl(v.times(a,b),mul(x,y),"multiplication_corners");if(b[0]>0n||b[1]<0n)encl(v.over(a,b),div(x,y),"division_corners")}
 for(const x of aQ){encl(v.sqr(a),pow(x,2),"square_endpoints");encl(v.cub(a),pow(x,3),"cube_endpoints")}if(a[0]<=0n&&a[1]>=0n)encl(v.sqr(a),Q(0),"square_zero");
 const c=a.map(abs).sort((x,y)=>x<y?-1:x>y?1:0),s=v.sqrtI(c);req(s[0]>=0n&&s[0]*s[0]<=c[0]*P&&(s[0]+1n)**2n>c[0]*P&&s[1]*s[1]>c[1]*P&&(s[1]-1n)**2n<=c[1]*P,"sqrt_integer_bracket");
 }
 function atanExact(x,N){let s=Q(0),power=x,x2=mul(x,x);for(let i=0;i<N;i++){const t=div(power,Q(2*i+1));s=add(s,i%2?neg(t):t);power=mul(power,x2)}const t=div(power,Q(2*N+1)),e=add(s,N%2?neg(t):t);return cmp(s,e)<0?[s,e]:[e,s]}
 const A=[0n,P/16n,P/8n,P/4n,P/2n,3n*P/4n,7n*P/8n,15n*P/16n,63n*P/64n];
 const oracle=A.map(x=>atanExact(Q(x,P),112));for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){const x=v.atanI([A[i],A[j]]);encl(x,oracle[i][0],"atan_monotone_lower");encl(x,oracle[j][1],"atan_monotone_upper")}
 // Independent cap integral: t=1-d^2/6, positive binomial series for (1-t)^-1/2.
 const a=atanExact(Q(1,5),80),b=atanExact(Q(1,239),80),pi=[sub(mul(Q(16),a[0]),mul(Q(4),b[1])),sub(mul(Q(16),a[1]),mul(Q(4),b[0]))];
 function rootOracle(x){const D=10n**42n,N=x[0]*D*D;let l=0n,u=D+1n;while(l+1n<u){let m=(l+u)/2n;if(m*m*x[1]<=N)l=m;else u=m}return [Q(l,D),Q(u,D)]}
 function capOracle(d){const z=sub(Q(1),div(pow(d,2),Q(6))),root=rootOracle(z);let c=Q(1),power=pow(z,2),sum=Q(0);for(let i=0;i<120;i++){sum=add(sum,div(mul(c,power),Q(2*i+5,2)));c=mul(c,Q(2*i+1,2*i+2));power=mul(power,z)}const tail=div(div(mul(c,power),Q(245,2)),sub(Q(1),z));return [mul(mul(Q(3,2),pi[0]),mul(root[0],sum)),mul(mul(Q(3,2),pi[1]),mul(root[1],add(sum,tail)))]}
 for(let n of [20000,20161,20333,20500,21000,21500,22000,22403,22500,23000,23004]){let x=Q(n,10000),a=v.SC(x),o=capOracle(x);encl(a,o[0],"cap_independent_lower");encl(a,o[1],"cap_independent_upper")}
 // Fail-closed domains and adversarial incorrect directed endpoints.
 for(let f of [()=>v.over([1n,2n],[-1n,1n]),()=>v.sqrtI([-1n,1n]),()=>v.atanI([0n,P]),()=>v.down(1n,-1n)]){let rejected=false;try{f()}catch{rejected=true}req(rejected,"invalid_domain");controls++}
 if(contains([0n,0n],Q(-1n,3n*P)))throw Error("negative rounding mutation survived");controls++;
 if(contains([1n,1n],Q(4n,3n*P)))throw Error("upper rounding mutation survived");controls++;
 return {checks,total:Object.values(checks).reduce((a,b)=>a+b,0),controls,scope:"actual pinned typed pair fixed-point functions; exact finite endpoint/oracle controls, independent algebraic proof needed for general rounding; not a continuous sign or standalone replay",sourceAnchors:["const assert= ... const lo=cert.lo","const P=1n<<96n ... const highCaps=","const geometry= ... const n=17"]};
}
if(typeof module!=="undefined") module.exports=audit;
if(typeof require!=="undefined"&&require.main===module){const fs=require('fs'),crypto=require('crypto'),x=fs.readFileSync(process.argv[2]);const h=crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex');if(h!=='c022c6829a35a586792737948198ed59fa2ff5f3')throw Error('source pin');console.log(JSON.stringify(audit(x.toString('utf8')),null,2));}
