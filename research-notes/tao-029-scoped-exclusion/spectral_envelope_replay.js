"use strict";
function spectralEnvelopeReplay(){
 const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
 const D=60n*(1n<<40n),xA=D/20n,xB=2n*D/15n;
 const f=m=>[m*(9n*D-60n*m)**2n,4n*D**3n],g=m=>[m*(6n*D-15n*m)**2n,64n*D**3n],K=m=>[D*D+12n*m*D-120n*m*m,2n*D*D],J=m=>[4n*D*D-4n*m*D+15n*m*m,16n*D*D];
 const cmp=([a,b],[c,d])=>a*d-c*b;
 const bracket=(fun,n,d,l,h,inc)=>{assert((inc?cmp(fun(l),[n,d])<=0n&&cmp(fun(h),[n,d])>=0n:cmp(fun(l),[n,d])>=0n&&cmp(fun(h),[n,d])<=0n),"bracket domain");if(cmp(fun(l),[n,d])===0n)return [l,l];if(cmp(fun(h),[n,d])===0n)return [h,h];while(h-l>1n){const m=(h+l)/2n,v=cmp(fun(m),[n,d]);if(v===0n)return [m,m];if(inc?v<0n:v>0n)l=m;else h=m}return [l,h]};
 function envelope(n,d){assert(d>0n&&n>=0n&&20n*n<=9n*d,"skew range");const [a,b]=bracket(f,n,d,0n,xA,true),[c,e]=30n*n<=d?bracket(g,n,d,0n,xB,true):bracket(f,n,d,xA,xB,false),lower=30n*n<=d?J:K;return{upper:[K(a),K(b)],lower:[lower(e),lower(c)]}}
 const moments=z=>[2n,3n,4n].map(k=>z.reduce((s,v)=>s+v**k,0n));
 let grid=0,nonzero=0,upperSharp=0,lowerSharp=0;
 for(let a=-8n;a<=8n;a++)for(let b=a;b<=8n;b++)for(let c=b;c<=8n;c++)for(let d=c;d<=8n;d++){const e=-a-b-c-d;if(e<d||e>8n)continue;const [A,B,C]=moments([a,b,c,d,e]);grid++;if(!A)continue;nonzero++;const r=envelope(B*B,A**3n),k=[C,A*A];assert(cmp(k,r.lower[0])>=0n&&cmp(k,r.upper[1])<=0n,"spectrum outside envelope");if(cmp(k,r.upper[0])>=0n)upperSharp++;if(cmp(k,r.lower[1])<=0n)lowerSharp++}
 const knownUpper=(n,d)=>[3n*d+2n*n,6n*d];
 const cases=[{name:"zero_skew_upper",s:[0n,1n],k:[3n,5n],side:"upper"},{name:"zero_skew_lower",s:[0n,1n],k:[6n,25n],side:"lower"},{name:"strictly_beyond_2015_bound",s:[1n,9n],k:[67n,125n],side:"upper"},{name:"small_skew_lower",s:[1n,100n],k:[6n,25n],side:"lower"}];
 const negatives=cases.map(({name,s,k,side})=>{let r=envelope(...s);let violated=side==="upper"?cmp(k,r.upper[1])>0n:cmp(k,r.lower[0])<0n;assert(violated,name);return{name,rejected:violated,passes2015Upper:cmp(k,knownUpper(...s))<=0n}});
 const round=(r,up)=>{let [n,d]=r;return String((n*1000000n+(up?d-1n:0n))/d)};
 const rows=[[0n,1n],[1n,100n],[1n,30n],[1n,9n],[1n,4n],[9n,20n]].map(s=>{let r=envelope(...s);return{squaredSkew:s.map(String).join("/"),lowerOutwardMillionths:round(r.lower[0],false),upperOutwardMillionths:round(r.upper[1],true)}});
 const r=envelope(1n,100n);assert(cmp(r.lower[0],[245n,1000n])>0n&&cmp(r.upper[1],[503n,1000n])<0n,"branch cut");
 let paramChecks=0;for(let i=0n;i<128n;i++){const a=xA*i/128n,b=xA*(i+1n)/128n;assert(cmp(f(a),f(b))<=0n&&cmp(K(a),K(b))<=0n,"upper parameter");const c=xB*i/128n,d=xB*(i+1n)/128n;assert(cmp(g(c),g(d))<=0n&&cmp(J(c),J(d))>=0n,"lower small parameter");const e=xA+(xB-xA)*i/128n,h=xA+(xB-xA)*(i+1n)/128n;assert(cmp(f(e),f(h))>=0n&&cmp(K(e),K(h))>=0n,"lower large parameter");paramChecks+=6}
 assert(cmp(f(xA),[9n,20n])===0n&&cmp(f(xB),[1n,30n])===0n&&cmp(g(xB),[1n,30n])===0n,"skew endpoints");assert(cmp(K(xA),[13n,20n])===0n&&cmp(K(xB),[7n,30n])===0n&&cmp(J(xB),[7n,30n])===0n,"kurtosis endpoints");
 return{grid,nonzero,upperSharpBrackets:upperSharp,lowerSharpBrackets:lowerSharp,negativeControls:negatives,rows,parameterChecks:paramChecks,exampleBranch:{q2Lower:"4",absQ3OverQ2Upper:"1/5",lower:"245/1000",upper:"503/1000"},denominator:String(D)};
}
console.log(JSON.stringify(spectralEnvelopeReplay(),null,2));
